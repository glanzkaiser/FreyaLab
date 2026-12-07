#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/PulseCircuit.h"
#include <iomanip>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

int main(int argc, char* argv[]) {
    const std::string netlistPath = (argc >= 2) ? argv[1] : "gaafet_sizing_test.sp";

    try {
        std::cout << "========================================================================================\n";
        std::cout << "      FREYALAB 3nm GAA NANOSHEET FET (GEOMOD=2) TWO-STAGE BUFFER CLI ANALYSIS           \n";
        std::cout << "========================================================================================\n";
        std::cout << "[INFO]: Parsing SPICE deck: " << netlistPath << "\n";

        Netlist netlist;
        FileParser parser;
        parser.parseNetlistFile(netlistPath, netlist);

        netlist.buildSparsityPattern();
        std::cout << "[INFO]: Netlist compiled successfully | Active Nodes: " << netlist.getNumNodes()
                  << " | Total MNA Size: " << netlist.getTotalSystemSize()
                  << " | Ambient Temp: " << netlist.getTemperatureCelsius() << " C\n";

        // ====================================================================
        // STAGE 1: HIGH-TEMPERATURE (85 C) DC OPERATING POINT (DCCircuit)
        // At t = 0: VIN = 0.00V -> Stage 1 outputs V(mid) = 0.70V -> Stage 2 outputs V(out) = 0.00V
        // ====================================================================
        std::cout << "\n[STAGE 1]: Executing 85 C Nonlinear DC Operating Point Analysis (DCCircuit)...\n";
        DCCircuit dcSolver(netlist);
        dcSolver.runOperatingPointAnalysis();

        // ====================================================================
        // STAGE 2: SUB-NANOSECOND TR-BDF2 BUFFER CHAIN TRANSIENT + .MEASURE
        // Simulates 0 -> 300ps switching & extracts tpd_stage1, tpd_total, vout_rms
        // ====================================================================
        std::cout << "\n[STAGE 2]: Executing Sub-Nanosecond TR-BDF2 Buffer Chain Transient (PulseCircuit)...\n";
        PulseCircuit pulseSolver(netlist);

        if (!pulseSolver.isPulseCircuit()) {
            throw std::runtime_error("Parsed netlist lacks active pulse or GAAFET switching primitives.");
        }

        // Auto-discover Cause (VDD, VIN) and Effect (MID, OUT) monitor pairs
        std::vector<std::pair<NetNode, NetNode>> monitorPairs;
        pulseSolver.autoGenerateMonitorPairs(monitorPairs);

        // Configure fast sub-picosecond timestep bounds matching `.TRAN 0.5p 300p`
        PulseSimulationOptions tranOpts;
        tranOpts.startTime = 0.0;
        tranOpts.stopTime = 300e-12;   // 300 ps (matches .TRAN 0.5p 300p and vout_rms)
        tranOpts.initialDt = 0.25e-12; // 0.25 ps initial step
        tranOpts.minDt = 1e-15;        // 1.0 fs minimum adaptive step
        tranOpts.maxDt = 0.5e-12;      // 0.5 ps max step (matches .TRAN 0.5p 300p)
        tranOpts.maxIterations = 100;
        tranOpts.relTol = 1e-3;
        tranOpts.absTol = 1e-6;

        // Clear any leftover state from Stage 1 before launching t = 0 transient
        netlist.inspectComponents([](Component& comp, MnaIndex) {
            comp.resetState();
        });

        // Run transient analysis once
        pulseSolver.runPulseTransientAnalysis(tranOpts, monitorPairs);

        // Display final .MEASURE propagation delay & RMS voltage summary
        const auto& measResults = netlist.getMeasureResults();
        if (!measResults.empty()) {
            std::cout << "\n========================================================================================\n";
            std::cout << "                    3nm GAA NANOSHEET .MEASURE TIMING & RMS SUMMARY                     \n";
            std::cout << "========================================================================================\n";
            for (const auto& m : measResults) {
                std::cout << "  * " << std::left << std::setw(14) << m.measureName
                          << " : " << (m.passed ? "PASS" : "FAIL")
                          << " | Value = " << std::scientific << std::setprecision(4) << m.value
                          << " " << m.unit << "\n";
            }
            std::cout << "========================================================================================\n";
        }

    } catch (const std::exception& ex) {
        std::cerr << "\n[FATAL ERROR]: " << ex.what() << "\n";
        return 1;
    }

    std::cout << "\n[SUCCESS]: 3nm GAAFET buffer sizing DC + Transient + .MEASURE analysis complete.\n";
    return 0;
}
