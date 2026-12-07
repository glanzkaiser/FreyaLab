#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/ACCircuit.h"
#include "freyalab/PulseCircuit.h"
#include "freyalab/CircuitComponents.h"
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

int main() {
    std::cout << "====================================================================\n";
    std::cout << " FREYALAB DIGITAL CMOS LOGIC ENGINE (2-INPUT NAND GATE)             \n";
    std::cout << "====================================================================\n\n";

    const std::string netlistFilename = "digital_nand2.sp";
    Netlist circuitWorkspace;
    FileParser circuitParser;

    std::cout << "[Parser] Opening external target file: " << netlistFilename << "\n";
    std::cout << "[Parser] Ingesting CMOS netlist stream and device model cards...\n";
    try {
        circuitParser.parseNetlistFile(netlistFilename, circuitWorkspace);
        std::cout << "[Parser] Successfully parsed CMOS primitives and model definitions.\n";
    } catch (const std::exception& e) {
        std::cerr << "\n[Fatal Error] Netlist Parsing Failure: " << e.what() << "\n";
        std::cerr << "Ensure that '" << netlistFilename << "' is located in the working directory.\n";
        return -1;
    }

    // Build sparse matrix topology and assign type-safe MnaIndex rows
    std::cout << "[Solver] Executing structural topology layout diagnostics...\n";
    circuitWorkspace.buildSparsityPattern();
    std::cout << "\nChecking structural component parameters allocation rules below:";
    circuitWorkspace.printComponentInputOutputNodes();
    std::cout << "--------------------------------------------------------------------\n";
    std::cout << "Total Active Solution Matrix Size: " << circuitWorkspace.getTotalSystemSize() << "\n";
    std::cout << "Total Resolved Isolated Nodes Count: " << circuitWorkspace.getNumNodes() << "\n";
    std::cout << "====================================================================\n\n";

    // =================================================================
    // 1. RUN DC OPERATING POINT & VTC SWEEP ANALYSIS (0.0V -> 1.8V)
    // =================================================================
    std::cout << "[DC ANALYSIS] Initializing CMOS steady-state operating point engine...\n";
    DCCircuit dcEngine(circuitWorkspace);
    dcEngine.runOperatingPointAnalysis();

    // Print bounds-checked NetNode potentials and MnaIndex extra branch values
    const std::vector<double>& dcState = circuitWorkspace.getCurrentState();
    std::cout << "[DC TELEMETRY] Resolved NetNode Voltages:\n";
    for (int n = 1; n <= circuitWorkspace.getNumNodes(); ++n) {
        NetNode node{n};
        std::cout << "  V(" << circuitWorkspace.getNodeName(node) << " / Node_" << node.id << ") = "
                  << std::fixed << std::setprecision(6) << getSafeVoltage(dcState, node) << " V\n";
    }
    circuitWorkspace.inspectComponents([&dcState](const Component& comp, MnaIndex extraIdx) {
        if (extraIdx.isValid()) {
            std::cout << "  Extra MNA Row [" << extraIdx.idx << "] (" << comp.getName() << ") = "
                      << std::scientific << std::setprecision(4) << getSafeExtraValue(dcState, extraIdx) << "\n";
        }
    });

    try {
        std::cout << "\n[DC SWEEP] Sweeping input VA from 0.0V to 1.8V (step 0.05V) for VTC extraction...\n";
        dcEngine.runDcSweepAnalysis("VA", 0.0, 1.8, 0.05);
    } catch (const std::exception& e) {
        std::cerr << "[DC Sweep Warning] " << e.what() << "\n";
    }

    // =================================================================
    // 2. RUN AC SMALL-SIGNAL FREQUENCY DOMAIN ANALYSIS (1kHz -> 1GHz)
    // =================================================================
    std::cout << "\n[AC ANALYSIS] Initializing small-signal transition gain sweep engine...\n";
    ACCircuit acEngine(circuitWorkspace);
    if (acEngine.isAcCircuit()) {
        std::cout << "[AC Engine] AC source detected on VA. Initiating logarithmic sweep (1kHz - 1GHz)...\n";
        acEngine.runFrequencySweepAnalysis(1.0e3, 1.0e9, 100);
    } else {
        std::cout << "[AC Engine] Skip: No dynamic AC magnitude flags found on circuit sources.\n";
    }

    // =================================================================
    // 3. RUN PULSE HIGH-SPEED TRANSIENT ANALYSIS (TR-BDF2, 40ns TRUTH TABLE)
    // =================================================================
    std::cout << "\n[PULSE TRANSIENT] Initializing TR-BDF2 digital switching engine...\n";

    // Build a clean Netlist instance so the 1.8V end-of-sweep state from Stage 1 does not corrupt t=0
    Netlist pulseWorkspace;
    FileParser pulseParser;
    pulseParser.parseNetlistFile(netlistFilename, pulseWorkspace);
    pulseWorkspace.buildSparsityPattern();

    PulseCircuit pulseEngine(pulseWorkspace);
    if (pulseEngine.isPulseCircuit()) {
        PulseSimulationOptions pulseOptions;
        pulseOptions.startTime = 0.0;
        pulseOptions.stopTime  = 40e-9;   // 40 nanoseconds (covers all 4 NAND2 truth-table states: 00, 10, 01, 11)
        pulseOptions.initialDt = 10e-12;  // 10 picoseconds initial step size
        pulseOptions.minDt     = 1e-12;   // 1 picosecond adaptive timestep floor for 200ps edges
        pulseOptions.maxDt     = 200e-12; // 200 picoseconds timestep ceiling to resolve sharp logic transitions

        // Automated scanning gathers Cause (IN_A, IN_B) and Effect (N_MID, Y_OUT) NetNodes
        std::vector<std::pair<NetNode, NetNode>> monitorPairs;
        pulseEngine.autoGenerateMonitorPairs(monitorPairs);
        pulseEngine.runPulseTransientAnalysis(pulseOptions, monitorPairs);
    } else {
        std::cout << "[Pulse Engine] Skip: No active non-linear switching devices discovered.\n";
    }

    std::cout << "====================================================================\n";
    std::cout << "SIMULATION SUCCESSFUL: All NAND2 DC/AC/Transient CSV streams saved.\n";
    std::cout << "====================================================================\n";
    return 0;
}
