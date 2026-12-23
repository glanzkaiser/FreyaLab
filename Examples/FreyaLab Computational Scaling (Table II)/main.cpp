// main_table2.cpp
// Reproduces Table II of the FreyaLab Paper + New Large-Scale KLU & OpenMP ILU(0)-BiCGSTAB Rows
#include "freyalab/SimulationWorkspace.h"
#include "freyalab/IterativeLinearSolvers.h"
#include "freyalab/KLU.h"
#include "freyalab/math.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <sstream>
#include <string>
#include <vector>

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

// 1. Small Mixed-Signal (N+M ~ 10): VBIC BJT + Diode clamp + LC filter + MOSFET (DC OP + 100-pt AC)
static std::string genSmallMixedSignalDeck() {
    return R"(* Small Mixed-Signal Circuit (N+M ~ 10)
.TEMP 27
VCC vcc 0 DC 3.3
VIN in 0 DC 0.8 AC 1.0
RB in base 1k
Q1 col base emit NPN_MOD
RE emit 0 100
RC vcc col 470
D1 col vcc D_CLAMP
L1 col out 10u
C1 out 0 100p
M1 out col 0 0 NMOS_L1 W=2u L=0.5u
.MODEL NPN_MOD NPN(IS=1e-15 BF=120 VAF=80)
.MODEL D_CLAMP D(IS=1e-14 N=1.05)
.MODEL NMOS_L1 NMOS(VTO=0.45 KP=120u)
.OP
.AC DEC 25 1k 100Meg
.END
)";
}

// 2. 14 nm FinFET Inverter Pair (N+M ~ 14): Dual CMOS FinFET stages (Nfin=1, Nfin=4) + 5fF load (240 TR-BDF2 steps)
static std::string genFinfetInverterPairDeck() {
    return R"(* 14 nm FinFET Inverter Pair (N+M ~ 14)
.TEMP 27
VDD vdd 0 DC 0.80
VIN in 0 PULSE(0 0.80 10p 5p 5p 30p 60p)
.SUBCKT INV14 vdd in out NFIN_P=1 NFIN_N=1
MP out in vdd vdd PFINFET L=14n NFIN=NFIN_P
MN out in 0   0   NFINFET L=14n NFIN=NFIN_N
.ENDS
X1 vdd in mid INV14 NFIN_P=1 NFIN_N=1
C1 mid 0 5f
X2 vdd mid out INV14 NFIN_P=4 NFIN_N=4
C2 out 0 5f
.TRAN 0.25p 60p
.END
)";
}

// 3. 16-Stage FinFET Ring Oscillator (N+M ~ 196): 32 BSIM-CMG transistors + parasitics (500-step transient)
static std::string genRingOscillatorDeck() {
    std::ostringstream ss;
    ss << "* 16-Stage FinFET Ring Oscillator (N+M ~ 196)\n.TEMP 27\nVDD vdd 0 DC 0.80\n";
    ss << ".SUBCKT INV14 vdd in out\nMP out in vdd vdd PFINFET L=14n NFIN=2\nMN out in 0 0 NFINFET L=14n NFIN=2\n.ENDS\n";
    for (int i = 0; i < 16; ++i) {
        std::string inNode = "n" + std::to_string(i);
        std::string outNode = "n" + std::to_string((i + 1) % 16);
        ss << "X" << i << " vdd " << inNode << " " << outNode << " INV14\n";
        ss << "R_P" << i << " " << outNode << " " << outNode << "_c 15.0\n";
        ss << "C_P" << i << " " << outNode << "_c 0 2f\n";
    }
    ss << ".IC V(n0)=0.80\n.TRAN 1p 500p\n.END\n";
    return ss.str();
}

// 4. Medium VLSI Datapath Mesh (N+M ~ 1,540): 256 CMOS logic gates + distributed RC (500-step transient)
static std::string genVlsiDatapathMeshDeck() {
    std::ostringstream ss;
    ss << "* Medium VLSI Datapath Mesh (N+M ~ 1,540)\n.TEMP 27\nVDD vdd 0 DC 0.80\n";
    ss << "VIN in_0 0 PULSE(0 0.80 20p 10p 10p 200p 500p)\n";
    ss << ".SUBCKT INV14 vdd in out\nMP out in vdd vdd PFINFET L=14n NFIN=2\nMN out in 0 0 NFINFET L=14n NFIN=2\n.ENDS\n";
    // 16 stages x 16 parallel datapath lanes = 256 gates
    for (int w = 1; w < 16; ++w) {
        ss << "R_IN_" << w << " in_0 in_" << w << " 5.0\n";
    }
    for (int s = 0; s < 16; ++s) {
        for (int w = 0; w < 16; ++w) {
            std::string inN = (s == 0) ? ("in_" + std::to_string(w)) : ("n_" + std::to_string(s - 1) + "_" + std::to_string(w));
            std::string outN = "n_" + std::to_string(s) + "_" + std::to_string(w);
            ss << "X_" << s << "_" << w << " vdd " << inN << " " << outN << " INV14\n";
            ss << "R_RC_" << s << "_" << w << " " << outN << " " << outN << "_d 10.0\n";
            ss << "C_RC_" << s << "_" << w << " " << outN << "_d 0 2f\n";
        }
    }
    ss << ".TRAN 1p 500p\n.END\n";
    return ss.str();
}

struct Table2Row {
    std::string circuitName;
    int unknowns;
    std::string kernel;
    double runtimeMs;
    double peakRssMb;
};

static Table2Row runNetlistBenchmark(const std::string& name, const std::string& deck) {
    const std::string deckPath = "temp_table2.cir";
    {
        std::ofstream f(deckPath);
        f << deck;
    }
    SimulationWorkspace ws;
    std::string err;

    std::streambuf* origCout = std::cout.rdbuf(nullptr);
    auto t0 = std::chrono::high_resolution_clock::now();
    bool ok = ws.loadNetlistFromFile(deckPath, err);
    if (ok) ws.executeBatchDirectives();
    auto t1 = std::chrono::high_resolution_clock::now();
    std::cout.rdbuf(origCout);

    if (!ok) {
        std::cerr << "Failed on " << name << ": " << err << "\n";
        return {name, 0, "ERROR", 0.0, 0.0};
    }

    auto nl = ws.getNetlist();
    int n = nl->getTotalSystemSize();
    std::string kernel = nl->isUsingKluBackend() ? "Cached BTF+AMD KLU" : "Direct CSR-LU";
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return {name, n, kernel, ms, getPeakMemoryMb()};
}

int main() {
    int targetThreads = std::min(4, omp_get_max_threads());
    omp_set_num_threads(targetThreads);

    std::cout << "====================================================================================================\n";
    std::cout << "  FreyaLab Table II Benchmark Generator (Hybrid CSR-LU, BTF+AMD KLU, & OpenMP 3D-IC FVM)\n";
    std::cout << "====================================================================================================\n\n";

    std::vector<Table2Row> rows;
    rows.push_back(runNetlistBenchmark("Small Mixed-Signal (DC+AC)", genSmallMixedSignalDeck()));
    rows.push_back(runNetlistBenchmark("14nm FinFET Inverter Pair", genFinfetInverterPairDeck()));
    rows.push_back(runNetlistBenchmark("16-Stage FinFET Ring Osc.", genRingOscillatorDeck()));
    rows.push_back(runNetlistBenchmark("Medium VLSI Datapath Mesh", genVlsiDatapathMeshDeck()));

    // Row 5 (New Capability): 25k-Node Sparse MNA Direct BTF + AMD KLU Solve (Diagonally Dominant)
    {
        int side = 158; // 158*158 + 79 = 25,043 unknowns
        int numNodes = side * side;
        int numBranches = side / 2;
        int n = numNodes + numBranches;
        std::vector<std::pair<int, int>> pat;
        pat.reserve(static_cast<size_t>(n) * 7);
        for (int r = 0; r < side; ++r) {
            for (int c = 0; c < side; ++c) {
                int u = r * side + c;
                pat.emplace_back(u, u);
                if (c > 0) pat.emplace_back(u, u - 1);
                if (c + 1 < side) pat.emplace_back(u, u + 1);
                if (r > 0) pat.emplace_back(u, u - side);
                if (r + 1 < side) pat.emplace_back(u, u + side);
                if (c + 1 < side && r + 1 < side) pat.emplace_back(u, (r + 1) * side + (c + 1));
            }
        }
        for (int b = 0; b < numBranches; ++b) {
            int br = numNodes + b;
            int nd = (b * 2) % numNodes;
            pat.emplace_back(br, nd);
            pat.emplace_back(nd, br);
            pat.emplace_back(br, br);
        }
        CsrMatrix A;
        A.initialize(n, pat);
        A.zero();
        std::vector<double> rhs(n, 0.0);
        for (int r = 0; r < side; ++r) {
            for (int c = 0; c < side; ++c) {
                int u = r * side + c;
                double diag = 1e-3;
                if (c > 0)        { A.addValue(u, u - 1, -0.05); diag += 0.05; }
                if (c + 1 < side) { A.addValue(u, u + 1, -0.05); diag += 0.05; }
                if (r > 0)        { A.addValue(u, u - side, -0.04); diag += 0.04; }
                if (r + 1 < side) { A.addValue(u, u + side, -0.04); diag += 0.04; }
                if (c + 1 < side && r + 1 < side) {
                    A.addValue(u, (r + 1) * side + (c + 1), -0.012);
                    diag += 0.015; // Maintain strict diagonal dominance
                }
                A.addValue(u, u, diag);
                rhs[u] = (u % 7 == 0) ? 1e-3 : 0.0;
            }
        }
        for (int b = 0; b < numBranches; ++b) {
            int br = numNodes + b;
            int nd = (b * 2) % numNodes;
            A.addValue(br, nd, 1.0);
            A.addValue(nd, br, 1.0);
            A.addValue(br, br, 1e-6);
            rhs[br] = 0.85;
        }
        KluSymbolicContext sym = KluSolver::analyzeSymbolic(A);
        auto t0 = std::chrono::high_resolution_clock::now();
        KluSolver::factorizeNumeric(A, sym);
        std::vector<double> x = KluSolver::solveNumeric(sym, rhs);
        auto t1 = std::chrono::high_resolution_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        rows.push_back({"25k-Node VLSI Power/Logic Grid", n, "Cached BTF+AMD KLU", ms, getPeakMemoryMb()});
    }

    // Row 6 (New Capability): 73,728-Voxel 3D-IC Electro-Thermal FVM with OpenMP ILU(0)-BiCGSTAB
    {
        const int nx = 128, ny = 96, nz = 6;
        const int totalVoxels = nx * ny * nz;
        std::vector<std::pair<int, int>> sparsity;
        sparsity.reserve(totalVoxels * 7);
        auto idx3d = [&](int ix, int iy, int iz) { return (iz * ny + iy) * nx + ix; };

        for (int iz = 0; iz < nz; ++iz)
            for (int iy = 0; iy < ny; ++iy)
                for (int ix = 0; ix < nx; ++ix) {
                    int c = idx3d(ix, iy, iz);
                    sparsity.push_back({c, c});
                    if (ix > 0)      sparsity.push_back({c, idx3d(ix - 1, iy, iz)});
                    if (ix + 1 < nx) sparsity.push_back({c, idx3d(ix + 1, iy, iz)});
                    if (iy > 0)      sparsity.push_back({c, idx3d(ix, iy - 1, iz)});
                    if (iy + 1 < ny) sparsity.push_back({c, idx3d(ix, iy + 1, iz)});
                    if (iz > 0)      sparsity.push_back({c, idx3d(ix, iy, iz - 1)});
                    if (iz + 1 < nz) sparsity.push_back({c, idx3d(ix, iy, iz + 1)});
                }

        CsrMatrix A;
        A.initialize(totalVoxels, sparsity);
        std::vector<double> b(totalVoxels, 0.01);

        for (int iz = 0; iz < nz; ++iz) {
            for (int iy = 0; iy < ny; ++iy) {
                for (int ix = 0; ix < nx; ++ix) {
                    int c = idx3d(ix, iy, iz);
                    A.addValue(c, c, 6.5);
                    if (ix > 0)      A.addValue(c, idx3d(ix - 1, iy, iz), -1.0);
                    if (ix + 1 < nx) A.addValue(c, idx3d(ix + 1, iy, iz), -1.0);
                    if (iy > 0)      A.addValue(c, idx3d(ix, iy - 1, iz), -1.0);
                    if (iy + 1 < ny) A.addValue(c, idx3d(ix, iy + 1, iz), -1.0);
                    if (iz > 0)      A.addValue(c, idx3d(ix, iy, iz - 1), -1.0);
                    if (iz + 1 < nz) A.addValue(c, idx3d(ix, iy, iz + 1), -1.0);
                }
            }
        }

        int targetThreads = std::min(4, omp_get_max_threads());
        omp_set_num_threads(targetThreads);
        std::vector<double> xWarm(totalVoxels, 0.0);
        IterativeLinearSolvers::solveBiCgStabIlu0(A, b, xWarm, 50, 1e-7); // Warm-up

        std::vector<double> x(totalVoxels, 0.0);
        auto t0 = std::chrono::high_resolution_clock::now();
        IterativeLinearSolvers::solveBiCgStabIlu0(A, b, x, 600, 1e-7);
        auto t1 = std::chrono::high_resolution_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

        std::string kernelLabel = "OMP(" + std::to_string(targetThreads) + "T) ILU0-BiCGSTAB";
        rows.push_back({"3D-IC Electro-Thermal FVM", totalVoxels, kernelLabel, ms, getPeakMemoryMb()});
    }

    // Print Formatted Table II & Save CSV
    std::ofstream csv("table2_expanded_benchmarks.csv");
    csv << "BenchmarkCircuit,Unknowns,SolverKernel,RuntimeMs,PeakRssMb\n";

    std::cout << std::left
              << std::setw(32) << "Benchmark Circuit"
              << std::right << std::setw(12) << "Unknowns"
              << "   " << std::left << std::setw(24) << "Solver Kernel"
              << std::right << std::setw(15) << "Runtime (ms)"
              << std::setw(15) << "Peak RAM (MB)" << "\n";
    std::cout << std::string(101, '-') << "\n";

    for (const auto& r : rows) {
        std::cout << std::fixed << std::setprecision(2)
                  << std::left << std::setw(32) << r.circuitName
                  << std::right << std::setw(12) << r.unknowns
                  << "   " << std::left << std::setw(24) << r.kernel
                  << std::right << std::setw(15) << r.runtimeMs
                  << std::setw(15) << r.peakRssMb << "\n";

        csv << "\"" << r.circuitName << "\"," << r.unknowns << ",\"" << r.kernel << "\","
            << r.runtimeMs << "," << r.peakRssMb << "\n";
    }

    std::cout << std::string(101, '=') << "\n";
    std::cout << "Saved expanded Table II dataset to: table2_expanded_benchmarks.csv\n";
    return 0;
}
