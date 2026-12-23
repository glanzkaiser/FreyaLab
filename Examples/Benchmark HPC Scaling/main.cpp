// main.cpp — HPC Scalability Benchmark: Peak Memory (MB), OpenMP Thread Scaling,
// & IBM-Style 3D Power Grid / Multi-Chiplet Iteration Counts
#include "freyalab/SimulationWorkspace.h"
#include "freyalab/IterativeLinearSolvers.h"
#include "freyalab/ElectroThermal.h"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <sstream>
#include <string>
#include <vector>

// Helper for case-insensitive string comparison
static std::string toLower(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s;
}

// Reads Peak Resident Set Size (VmHWM) in Megabytes on Linux (/proc/self/status)
static double getPeakMemoryMb() {
    std::ifstream statusFile("/proc/self/status");
    std::string line;
    while (std::getline(statusFile, line)) {
        if (line.rfind("VmHWM:", 0) == 0) {
            std::istringstream iss(line.substr(6));
            double kb = 0.0;
            if (iss >> kb) return kb / 1024.0;
        }
    }
    return 0.0;
}

// Generates an IBM-style (ibmpg) 2-Layer 3D-IC Power Delivery Network (PDN) Grid
// with decoupling capacitors (C_decap), TSV vertical vias, and dynamic switching current sinks
static std::string generateIbmStyle3dPdnDeck(int gridX, int gridY) {
    std::ostringstream ss;
    int totalNodes = gridX * gridY * 2;
    ss << "* IBM-Style (ibmpg) 2-Tier 3D-IC Power Delivery Network (" << totalNodes << " Nodes)\n";
    ss << ".TEMP 27\n";
    ss << "VDD_C4 vdd_pkg 0 DC 0.85\n\n";

    // Package C4 bumps feeding Tier 0 in a realistic 2D flip-chip pitch (every 4 nodes)
    for (int y = 0; y < gridY; y += 4) {
        for (int x = 0; x < gridX; x += 4) {
            ss << "R_C4_" << x << "_" << y << " vdd_pkg n0_" << x << "_" << y << " 0.015\n";
        }
    }

    // Tier 0 & Tier 1 lateral power mesh + C_decap + Current Sinks
    for (int tier = 0; tier < 2; ++tier) {
        std::string pfx = "n" + std::to_string(tier) + "_";
        double rSeg = (tier == 0) ? 0.05 : 0.08;
        for (int y = 0; y < gridY; ++y) {
            for (int x = 0; x < gridX; ++x) {
                std::string cur = pfx + std::to_string(x) + "_" + std::to_string(y);
                if (x + 1 < gridX) {
                    std::string right = pfx + std::to_string(x + 1) + "_" + std::to_string(y);
                    ss << "RX_" << tier << "_" << x << "_" << y << " " << cur << " " << right << " " << rSeg << "\n";
                }
                if (y + 1 < gridY) {
                    std::string up = pfx + std::to_string(x) + "_" + std::to_string(y + 1);
                    ss << "RY_" << tier << "_" << x << "_" << y << " " << cur << " " << up << " " << rSeg << "\n";
                }
                // Decoupling cap (250f) & calibrated dynamic core current load (0.4mA) every 2nd node
                if ((x + y) % 2 == 0) {
                    ss << "CD_" << tier << "_" << x << "_" << y << " " << cur << " 0 250f\n";
                    ss << "IL_" << tier << "_" << x << "_" << y << " " << cur << " 0 PULSE(0.05m 0.4m 100p 20p 20p 400p 1n)\n";
                }
            }
        }
    }

    // Vertical Copper TSV Array connecting Tier 0 <-> Tier 1 PDN grids
    for (int y = 0; y < gridY; y += 2) {
        for (int x = 0; x < gridX; x += 2) {
            std::string n0 = "n0_" + std::to_string(x) + "_" + std::to_string(y);
            std::string n1 = "n1_" + std::to_string(x) + "_" + std::to_string(y);
            ss << "R_TSV_" << x << "_" << y << " " << n0 << " " << n1 << " 0.04\n";
        }
    }

    // Measure worst-case droop at center and far corner of Tier 1 (furthest from C4 bumps)
    int cx = gridX / 2;
    int cy = gridY / 2;
    int farX = gridX - 1;
    int farY = gridY - 1;

    ss << "\n.OP\n";
    ss << ".TRAN 25p 500p\n";
    ss << ".MEASURE TRAN vdd_center_droop MIN V(n1_" << cx << "_" << cy << ") FROM=100p TO=500p\n";
    ss << ".MEASURE TRAN vdd_worst_droop MIN V(n1_" << farX << "_" << farY << ") FROM=100p TO=500p\n";
    ss << ".END\n";
    return ss.str();
}

int main() {
    std::cout << "====================================================================================================\n";
    std::cout << "FreyaLab HPC Scalability Suite: Peak Memory (MB), OpenMP Scaling, & IBM 3D Power Grid Benchmarks\n";
    std::cout << "====================================================================================================\n";

    std::ofstream csv("hpc_scaling_benchmark.csv");
    csv << "Benchmark,Unknowns,Threads,SolveTimeMs,Speedup,Iterations,PeakRssMb,WorstVdd\n";

    // ========================================================================
    // PART 1: IBM-STYLE 3D POWER DELIVERY NETWORK (PDN) SIZE & MEMORY SCALING
    // ========================================================================
    std::cout << "\n=== 1. IBM-Style (ibmpg) 3D Power Grid Circuit Scaling & Memory Footprint ===\n";
    std::cout << std::left << std::setw(26) << "PDN Grid Size"
              << std::right << std::setw(12) << "MNA Nodes"
              << std::setw(14) << "Parse(ms)"
              << std::setw(14) << "Solve(ms)"
              << std::setw(14) << "Worst Droop"
              << std::setw(14) << "Peak RAM(MB)" << "\n";
    std::cout << std::string(94, '-') << "\n";

    const std::vector<std::pair<int, int>> pdnGrids = {
        {16, 16}, // 512 PDN nodes
        {24, 24}, // 1,152 PDN nodes
        {32, 32}  // 2,048 PDN nodes
    };

    for (const auto& [gx, gy] : pdnGrids) {
        const std::string deckPath = "temp_ibmpg_3d.cir";
        {
            std::ofstream f(deckPath);
            f << generateIbmStyle3dPdnDeck(gx, gy);
        }

        SimulationWorkspace ws;
        std::string err;

        // Silence per-timestep node printouts so Solve(ms) measures pure solver speed
        std::streambuf* origCout = std::cout.rdbuf(nullptr);
        auto t0 = std::chrono::high_resolution_clock::now();
        bool loaded = ws.loadNetlistFromFile(deckPath, err);
        auto t1 = std::chrono::high_resolution_clock::now();
        if (loaded) {
            ws.executeBatchDirectives();
        }
        auto t2 = std::chrono::high_resolution_clock::now();
        std::cout.rdbuf(origCout);

        if (!loaded) {
            std::cerr << "Error loading PDN deck: " << err << "\n";
            return 1;
        }

        double parseMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
        double solveMs = std::chrono::duration<double, std::milli>(t2 - t1).count();
        int mnaNodes = ws.getNetlist()->getTotalSystemSize();
        double peakMb = getPeakMemoryMb();

        // Case-insensitive search across all .MEASURE results to find the minimum Vdd
        double minVdd = 0.85;
        bool foundMeasure = false;
        const auto& measures = ws.getNetlist()->getMeasureResults();
        for (const auto& m : measures) {
            std::string nameLower = toLower(m.measureName);
            if (m.passed && (nameLower == "vdd_worst_droop" || nameLower == "vdd_center_droop")) {
                if (!foundMeasure || m.value < minVdd) {
                    minVdd = m.value;
                    foundMeasure = true;
                }
            }
        }

        // Fallback: if exact name didn't match, take the minimum of any passed voltage measurement
        if (!foundMeasure) {
            for (const auto& m : measures) {
                if (m.passed && m.value > 0.0 && m.value < minVdd) {
                    minVdd = m.value;
                    foundMeasure = true;
                }
            }
        }

        std::string label = std::to_string(gx) + "x" + std::to_string(gy) + "x2 3D-PDN";
        std::cout << std::fixed << std::setprecision(2)
                  << std::left << std::setw(26) << label
                  << std::right << std::setw(12) << mnaNodes
                  << std::setw(14) << parseMs
                  << std::setw(14) << solveMs
                  << std::setprecision(4) << std::setw(13) << minVdd << "V"
                  << std::setprecision(2) << std::setw(14) << peakMb << "\n";

        if (!foundMeasure) {
            std::cerr << "  [Debug] .MEASURE results count = " << measures.size() << "\n";
            for (const auto& m : measures) {
                std::cerr << "    -> name='" << m.measureName << "', passed=" << m.passed << ", val=" << m.value << "\n";
            }
        }

        csv << "\"" << label << "\"," << mnaNodes << "," << omp_get_max_threads() << ","
            << solveMs << ",1.00,0," << peakMb << "," << minVdd << "\n";
    }

    // ========================================================================
    // PART 2: OPENMP STRONG SCALING & ILU(0)-BiCGSTAB ITERATION COUNT (3D FVM)
    // ========================================================================
    std::cout << "\n=== 2. OpenMP Thread Scaling & BiCGSTAB Convergence (73,728-Cell 3D-IC FVM Mesh) ===\n";
    std::cout << std::left << std::setw(16) << "OpenMP Threads"
              << std::right << std::setw(14) << "3D Voxels"
              << std::setw(16) << "Solve Time(ms)"
              << std::setw(14) << "Speedup"
              << std::setw(14) << "BiCG Iters"
              << std::setw(16) << "Peak RAM(MB)" << "\n";
    std::cout << std::string(90, '-') << "\n";

    // Build a 128 x 96 x 6 = 73,728 voxel 3D-IC thermal system (>1500 threshold -> ILU(0)-BiCGSTAB)
    const int nx = 128, ny = 96, nz = 6;
    const int totalVoxels = nx * ny * nz;
    std::vector<std::pair<int, int>> sparsity;
    sparsity.reserve(totalVoxels * 7);

    auto idx3d = [&](int ix, int iy, int iz) {
        return (iz * ny + iy) * nx + ix;
    };

    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                int c = idx3d(ix, iy, iz);
                sparsity.push_back({c, c});
                if (ix > 0) sparsity.push_back({c, idx3d(ix - 1, iy, iz)});
                if (ix + 1 < nx) sparsity.push_back({c, idx3d(ix + 1, iy, iz)});
                if (iy > 0) sparsity.push_back({c, idx3d(ix, iy - 1, iz)});
                if (iy + 1 < ny) sparsity.push_back({c, idx3d(ix, iy + 1, iz)});
                if (iz > 0) sparsity.push_back({c, idx3d(ix, iy, iz - 1)});
                if (iz + 1 < nz) sparsity.push_back({c, idx3d(ix, iy, iz + 1)});
            }
        }
    }

    CsrMatrix A;
    A.initialize(totalVoxels, sparsity);
    std::vector<double> b(totalVoxels, 0.01);

    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                int c = idx3d(ix, iy, iz);
                double diag = 6.5;
                A.addValue(c, c, diag);
                if (ix > 0) A.addValue(c, idx3d(ix - 1, iy, iz), -1.0);
                if (ix + 1 < nx) A.addValue(c, idx3d(ix + 1, iy, iz), -1.0);
                if (iy > 0) A.addValue(c, idx3d(ix, iy - 1, iz), -1.0);
                if (iy + 1 < ny) A.addValue(c, idx3d(ix, iy + 1, iz), -1.0);
                if (iz > 0) A.addValue(c, idx3d(ix, iy, iz - 1), -1.0);
                if (iz + 1 < nz) A.addValue(c, idx3d(ix, iy, iz + 1), -1.0);
            }
        }
    }

    int maxHwThreads = omp_get_max_threads();
    std::vector<int> threadCounts = { 1, 2, 4, 8 };
    double singleThreadMs = 0.0;

    // 1. Warm-up OpenMP thread pool & CPU cache before measurement begins
    {
        omp_set_num_threads(std::min(4, maxHwThreads));
        std::vector<double> xWarm(totalVoxels, 0.0);
        IterativeLinearSolvers::solveBiCgStabIlu0(A, b, xWarm, 50, 1e-7);
    }

    for (int nThreads : threadCounts) {
        if (nThreads > maxHwThreads && nThreads != 1) continue;
        omp_set_num_threads(nThreads);

        // 2. Run 3 iterations and take best-of-3 to eliminate OS jitter
        double bestMs = 1e9;
        IterativeSolveStats lastStats{};
        for (int run = 0; run < 3; ++run) {
            std::vector<double> x(totalVoxels, 0.0);
            auto t0 = std::chrono::high_resolution_clock::now();
            lastStats = IterativeLinearSolvers::solveBiCgStabIlu0(A, b, x, 600, 1e-7);
            auto t1 = std::chrono::high_resolution_clock::now();
            double runMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
            if (runMs < bestMs) bestMs = runMs;
        }

        double ms = bestMs;
        if (nThreads == 1) singleThreadMs = ms;
        double speedup = (singleThreadMs > 0.0) ? (singleThreadMs / std::max(0.01, ms)) : 1.0;
        double peakMb = getPeakMemoryMb();

        std::cout << std::fixed << std::setprecision(2)
                  << std::left << std::setw(16) << nThreads
                  << std::right << std::setw(14) << totalVoxels
                  << std::setw(16) << ms
                  << std::setw(13) << speedup << "x"
                  << std::setw(14) << lastStats.iterations
                  << std::setw(16) << peakMb << "\n";

        csv << "\"3D-FVM-73k-BiCGSTAB\"," << totalVoxels << "," << nThreads << ","
            << ms << "," << speedup << "," << lastStats.iterations << "," << peakMb << ",0.0\n";
    }

    std::cout << std::string(90, '=') << "\n";
    std::cout << "Saved HPC memory & OpenMP scaling dataset to: hpc_scaling_benchmark.csv\n";
    return 0;
}

