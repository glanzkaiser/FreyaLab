#include "freyalab/CircuitComponents.h"
#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include "freyalab/PulseCircuit.h"
#include <iostream>
#include <vector>
#include <memory>
#include <utility>
#include <iomanip>
#include <stdexcept>

int main() {
    try {
        std::cout << "[INFO]: Booting FreyaLab Autonomous Paired Pulse Simulation Framework...\n";

        // --- STEP 1: INITIALIZE SCHEMATIC LAYERS & CONTAINERS ---
        Netlist circuitNetlist;
        FileParser netlistParser;
        std::string filename = "chained_pulse_circuit.txt";

        std::cout << "[INFO]: Opening target blueprint descriptor file: " << filename << std::endl;
        netlistParser.parseNetlistFile(filename, circuitNetlist);
        std::cout << "[INFO]: File parsing successful. Core components pooled safely.\n";

        // --- STEP 2: ANALYZE SYSTEM TOPOLOGY & MATRIX SPARSITY SIZING ---
        circuitNetlist.buildSparsityPattern();
        std::cout << "[INFO]: MNA System Grid sized successfully. System variables allocated: "
                  << circuitNetlist.getTotalSystemSize() << "\n";

        // --- STEP 3: INSTANTIATE PULSE ANALYSIS SOLVER ENGINE LAYER ---
        PulseCircuit pulseSim(circuitNetlist);

        // --- STEP 4: AUTONOMOUS TOPOLOGICAL AUDIT & PAIR INTERFACE MATRIX ---
        // Dynamically harvests Cause/Effect tracks and structures differential coordinate node pairs
        std::vector<std::pair<NetNode, NetNode>> dynamicMonitorPairs;
        pulseSim.autoGenerateMonitorPairs(dynamicMonitorPairs);

        if (dynamicMonitorPairs.empty()) {
            throw std::runtime_error("Topological Fault: Auto-compiler generated 0 monitor pairs. Verify netlist elements.");
        }

        // --- STEP 5: SETUP ADAPTIVE 2ND-ORDER TR-BDF2 STEPPER CONSTANTS ---
        PulseSimulationOptions options;
        options.startTime     = 0.0;
        options.stopTime      = 250e-6;   // 250 microseconds timeline window to monitor cascade steps
        options.initialDt     = 10e-9;    // 10 nanoseconds baseline starting time-slice increments
        options.minDt         = 1e-15;    // Structural convergence truncation floor cap limit
        options.maxDt         = 1e-6;     // 1 microsecond ceiling step resolution capping
        options.maxIterations = 50;       // Max Newton-Raphson non-linear boundary adjustments loops
        options.relTol        = 1e-3;
        options.absTol        = 1e-6;

        // --- STEP 6: EXECUTE THE COMPREHENSIVE TRANSIENT WAVEFORM LIFECYCLE ---
        std::cout << "[INFO]: Passing generated differential pairs matrix array down to solver block...\n";
        pulseSim.runPulseTransientAnalysis(options, dynamicMonitorPairs);

    } catch (const std::exception& error) {
        std::cerr << "\n[FATAL SYSTEM RUNTIME CORRUPTION]: " << error.what() << "\n";
        return 1;
    }

    std::cout << "\n[SUCCESS]: Paired multi-stage pulse transient execution cycle completed cleanly.\n";
    return 0;
}
