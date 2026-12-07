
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
    const std::string netlistPath = (argc >= 2) ? argv[1] : "finfet_sizing_test.sp";

    try {
        std::cout << "========================================================================================\n";
        std::cout << "          FREYALAB 14nm BSIM-CMG FINFET MIXED-SIGNAL CLI ANALYSIS SUITE                 \n";
        std::cout << "========================================================================================\n";
        std::cout << "[INFO]: Parsing SPICE deck: " << netlistPath << "\n";

        Netlist netlist;
        FileParser parser;
        parser.parseNetlistFile(netlistPath, netlist);

        netlist.buildSparsityPattern();
        std::cout << "[INFO]: Netlist compiled successfully | Nodes: " << netlist.getNumNodes()
                  << " | Total MNA Size: " << netlist.getTotalSystemSize()
                  << " | Temp: " << netlist.getTemperatureCelsius() << " C\n";

        // ====================================================================
        // STAGE 1: DC OPERATING POINT ANALYSIS (DCCircuit)
        // At t = 0: VIN = 0V -> Mp1 ON, Mn1 OFF -> V(out) = 0.750V
        // ====================================================================
        std::cout << "\n[STAGE 1]: Executing Nonlinear DC Operating Point Analysis (DCCircuit)...\n";
        DCCircuit dcSolver(netlist);
        dcSolver.runOperatingPointAnalysis();

        // ====================================================================
        // STAGE 2: SUB-NANOSECOND TR-BDF2 PULSE TRANSIENT + .MEASURE (PulseCircuit)
        // Simulates 0 -> 400ps switching & evaluates tphl, tplh, vout_max, vout_min
        // ====================================================================
        std::cout << "\n[STAGE 2]: Executing Sub-Nanosecond TR-BDF2 Pulse Transient Analysis (PulseCircuit)...\n";
        PulseCircuit pulseSolver(netlist);

        if (!pulseSolver.isPulseCircuit()) {
            throw std::runtime_error("Parsed netlist lacks active pulse/switching elements.");
        }

        // Auto-discover Cause (VDD, VIN) and Effect (OUT) monitor pairs
        std::vector<std::pair<NetNode, NetNode>> monitorPairs;
        pulseSolver.autoGenerateMonitorPairs(monitorPairs);

        // Configure sub-picosecond timestep bounds matching `.TRAN 0.5p 400p`
        PulseSimulationOptions tranOpts;
        tranOpts.startTime = 0.0;
        tranOpts.stopTime  = 400e-12;  // 400 ps
        tranOpts.initialDt = 2e-12;  // 2 ps initial step
        tranOpts.minDt     = 1e-16;    // 0.1 fs minimum adaptive step
        tranOpts.maxDt     = 20.0e-12;  // 20.0 ps maximum step (captures 5 ps edges cleanly)
        tranOpts.maxIterations = 80;
        tranOpts.relTol    = 1e-3;
        tranOpts.absTol    = 1e-6;

        // Reset stateful components cleanly before launching transient run from t = 0
        netlist.inspectComponents([](Component& comp, MnaIndex) {
            comp.resetState();
        });

        pulseSolver.runPulseTransientAnalysis(tranOpts, monitorPairs);

        // Print summary of all evaluated .MEASURE directives
        const auto& measResults = netlist.getMeasureResults();
        if (!measResults.empty()) {
            std::cout << "\n========================================================================================\n";
            std::cout << "                        FINAL .MEASURE METROLOGY SUMMARY                                \n";
            std::cout << "========================================================================================\n";
            for (const auto& m : measResults) {
                std::cout << "  * " << std::left << std::setw(12) << m.measureName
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

    std::cout << "\n[SUCCESS]: 14nm FinFET DC + Transient + .MEASURE analysis completed cleanly.\n";
    return 0;
}
