#include "freyalab/CircuitComponents.h"
#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include "freyalab/ACCircuit.h"
#include <iomanip>
#include <iostream>
#include <memory>
#include <utility>
#include <vector>

// Helper implementation of CsrMatrix to easily peek inside during initial debugging views
void printFullLinearSystem(Netlist& netlist) {
    int size = netlist.getTotalSystemSize();
    const CsrMatrix& G = netlist.getGMatrix();
    const std::vector<double>& B = netlist.getBVector();

    std::vector<std::vector<double>> denseG(size, std::vector<double>(size, 0.0));
    for (int r = 0; r < size; ++r) {
        int start = G.rowPointers[r];
        int end = G.rowPointers[r + 1];
        for (int p = start; p < end; ++p) {
            int c = G.colIndices[p];
            if (c >= 0 && c < size) {
                denseG[r][c] = G.values[p];
            }
        }
    }

    std::cout << "\n========================================================================================\n";
    std::cout << "                 MNA SYSTEM MATRIX LAYER STATE (INITIAL EXPERIMENTAL STAMP)               \n";
    std::cout << "========================================================================================\n\n";

    std::cout << "      ";
    for (int c = 0; c < size; ++c) {
        std::cout << "  Col " << std::left << std::setw(2) << c << "    ";
    }
    std::cout << "  |   RHS Vector B\n";
    std::cout << std::string(12, '-') << std::string(size * 11, '-') << "---|------------------\n";

    std::cout << std::scientific << std::setprecision(3);
    for (int r = 0; r < size; ++r) {
        std::cout << "Row " << std::left << std::setw(2) << r << ":";
        for (int c = 0; c < size; ++c) {
            std::cout << " " << (denseG[r][c] >= 0 ? " " : "") << denseG[r][c];
        }
        std::cout << "  |  " << (B[r] >= 0 ? " " : "") << B[r] << "\n";
    }
    std::cout << "========================================================================================\n";
}

int main() {
    try {
        std::cout << "[INFO]: Booting FreyaLab MNA Simulation Engine Script-Loader Layer...\n";

        // Instantiate the empty mesh network register cell
        Netlist circuitNetlist;
        FileParser netlistParser;

        std::string filename = "netlist.txt";
        std::cout << "[INFO]: Opening target blueprint descriptor file: " << filename << std::endl;

        netlistParser.parseNetlistFile(filename, circuitNetlist);

        std::cout << "[INFO]: File compilation successful. Components pooled safely.\n";

        // --- STEP 2: Topological Matrix Sizing & Sparsity Pattern Compilation ---
        circuitNetlist.buildSparsityPattern();

        // --- STEP 3: Execute Real Baseline Prototype Stamping Pass for Verification ---
        CsrMatrix& G = circuitNetlist.getGMatrix();
        std::vector<double>& B = circuitNetlist.getBVector();
        std::vector<double>& stateV = circuitNetlist.getStateV();

        G.zero();
        std::fill(B.begin(), B.end(), 0.0);
        std::fill(stateV.begin(), stateV.end(), 0.0); // Seed default 0V zero-state guess vector

        MnaMatrixContext initialPeekCtx{
            G, B, &stateV, &circuitNetlist.getHistoricV(), &circuitNetlist.getMidpointV(),
            0.0, 1e-6, 0, MnaIndex{}
        };

        circuitNetlist.inspectComponents([&](Component& comp, MnaIndex extraIdx) {
            initialPeekCtx.assignedExtraIdx = extraIdx;
            comp.stamp(initialPeekCtx);
        });

        // Output initial structural matrix snapshot
        printFullLinearSystem(circuitNetlist);

        // ====================================================================
        // STEP 4: INSTANTIATE CORE AC SIMULATION ENGINE PASS
        // ====================================================================
        ACCircuit acSolver(circuitNetlist);

        // Verify topological connectivity and active independent AC sources existence flags
        if (!acSolver.isAcCircuit()) {
            throw std::runtime_error("Topology Mismatch: Parsed circuit lacks active small-signal AC stimulus parameters.");
        }

        // Auto-discover Cause (V1=Node 1, V2=Node 2) and Effect (Nodes 3, 4, 5) monitor pairs
        std::vector<std::pair<NetNode, NetNode>> monitorPairs;
        acSolver.autoGenerateMonitorPairs(monitorPairs);

        // --- TRACK A: Run 2nd-Order L-Stable TR-BDF2 Adaptive Transient Waveform Sweep Analysis ---
        AcSimulationOptions transientOptions;
        transientOptions.startTime = 0.0;
        transientOptions.stopTime = 500e-6; // 500 microseconds simulation sweep window
        transientOptions.initialDt = 10e-9; // 10 nanoseconds starting step increments
        transientOptions.maxIterations = 50;
        transientOptions.relTol = 1e-3;
        transientOptions.absTol = 1e-6;

        acSolver.runTransientWaveformAnalysis(transientOptions, monitorPairs);

        // --- TRACK B: Run Logarithmic Small-Signal AC Frequency Response Bode Analysis ---
        double startFrequency = 10.0;     // 10 Hz
        double stopFrequency = 100e6;     // 100 MHz Spectrum ceiling
        int pointsPerDecadeCount = 100;   // 100 sampling coordinates vector entries

        acSolver.runFrequencySweepAnalysis(startFrequency, stopFrequency, pointsPerDecadeCount, monitorPairs);

    } catch (const std::exception& error) {
        std::cerr << "\n[FATAL SYSTEM RUNTIME CORRUPTION]: " << error.what() << "\n";
        return 1;
    }

    std::cout << "\n[SUCCESS]: All file-loaded mixed-signal simulation cycles completed cleanly.\n";
    return 0;
}
