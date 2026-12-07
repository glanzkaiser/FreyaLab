#include "freyalab/CircuitComponents.h"
#include "freyalab/BehavioralSource.h"
#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/ACCircuit.h"
#include "freyalab/PulseCircuit.h"
#include "freyalab/NoiseCircuit.h"
#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

int main(int argc, char* argv[]) {
    // Default to "behavioral_test.sp" when launched without CLI arguments
    std::string filename = (argc > 1) ? argv[1] : "behavioral_test.sp";

    try {
        using Clock = std::chrono::high_resolution_clock;
        auto tBoot = Clock::now();

        std::cout << "================================================================================\n";
        std::cout << "          FREYALAB C++17 PDK & MIXED-SIGNAL SPICE SIMULATION ENGINE             \n";
        std::cout << "================================================================================\n";
        std::cout << "[INFO]: Loading Netlist File     : " << filename << "\n";

        // 1. Expand .INCLUDE/.LIB, parse .PARAM, .MODEL, .TEMP, .SUBCKT, B-sources & analysis cards
        Netlist circuitNetlist;
        FileParser netlistParser;
        netlistParser.parseNetlistFile(filename, circuitNetlist);
        auto tParsed = Clock::now();

        // 2. Build CSR sparsity pattern & select linear solver backend (CSR LU vs. BTF+AMD KLU)
        circuitNetlist.buildSparsityPattern();
        auto tSymbolic = Clock::now();

        double parseMs    = std::chrono::duration<double, std::milli>(tParsed - tBoot).count();
        double symbolicMs = std::chrono::duration<double, std::milli>(tSymbolic - tParsed).count();

        std::cout << std::fixed << std::setprecision(3);
        std::cout << "[INFO]: Ambient Temperature      : " << circuitNetlist.getTemperatureCelsius()
                  << " C (" << circuitNetlist.getTemperatureKelvin() << " K, Vt = "
                  << (circuitNetlist.getThermalVoltage() * 1000.0) << " mV)\n";
        std::cout << "[INFO]: Compiled MNA System Size : " << circuitNetlist.getTotalSystemSize()
                  << " equations (" << circuitNetlist.getNumNodes() << " external nodes)\n";
        std::cout << "[INFO]: Linear Solver Backend    : "
                  << (circuitNetlist.isUsingKluBackend()
                          ? "BTF + AMD KLU (Cached Symbolic + Threshold Partial Pivoting)"
                          : "Direct Left-Looking CSR LU")
                  << "\n";
        std::cout << "[PERF]: Parse & Flatten Time     : " << parseMs << " ms\n";
        std::cout << "[PERF]: CSR + Symbolic Time      : " << symbolicMs << " ms\n";
        std::cout << "--------------------------------------------------------------------------------\n";

        circuitNetlist.printComponentNodes();

        const auto& directives = circuitNetlist.getAnalysisDirectives();

        // Fallback if no explicit analysis directive is present in the .sp file
        if (directives.empty()) {
            std::cout << "[INFO]: No explicit analysis card found; running default DC OP + AC Sweep.\n";
            DCCircuit dcSolver(circuitNetlist);
            dcSolver.runOperatingPointAnalysis();

            ACCircuit acSolver(circuitNetlist);
            if (acSolver.isAcCircuit()) {
                std::vector<std::pair<NetNode, NetNode>> monitorPairs;
                acSolver.autoGenerateMonitorPairs(monitorPairs);
                acSolver.runFrequencySweepAnalysis(10.0, 100e6, 100, monitorPairs);
            }
        }

        // 3. Execute all parsed analysis directives (.OP, .DC, .AC, .TRAN, .NOISE)
        for (const auto& cmd : directives) {
            auto tSimStart = Clock::now();

            switch (cmd.kind) {
                case AnalysisDirective::Kind::DC_OP: {
                    std::cout << "\n[RUN ]: Executing DC Operating Point (.OP)...\n";
                    DCCircuit dcSolver(circuitNetlist);
                    dcSolver.runOperatingPointAnalysis();
                    break;
                }
                case AnalysisDirective::Kind::DC_SWEEP: {
                    std::cout << "\n[RUN ]: Executing Parametric DC Sweep (.DC " << cmd.dcSourceName << ")...\n";
                    DCCircuit dcSolver(circuitNetlist);
                    dcSolver.runDcSweepAnalysis(cmd.dcSourceName, cmd.dcStart, cmd.dcStop, cmd.dcStep);
                    break;
                }
                case AnalysisDirective::Kind::AC_SWEEP: {
                    std::cout << "\n[RUN ]: Executing Small-Signal AC Sweep (.AC "
                              << cmd.acStartFreq << " Hz -> " << cmd.acStopFreq << " Hz)...\n";
                    ACCircuit acSolver(circuitNetlist);
                    std::vector<std::pair<NetNode, NetNode>> monitorPairs;
                    acSolver.autoGenerateMonitorPairs(monitorPairs);
                    acSolver.runFrequencySweepAnalysis(cmd.acStartFreq, cmd.acStopFreq, cmd.acPoints, monitorPairs);
                    break;
                }
                case AnalysisDirective::Kind::TRANSIENT: {
                    std::cout << "\n[RUN ]: Executing 2nd-Order L-Stable TR-BDF2 Transient (.TRAN 0 -> "
                              << cmd.tranStop << " s)...\n";
                    PulseCircuit pulseSolver(circuitNetlist);
                    std::vector<std::pair<NetNode, NetNode>> monitorPairs;

                    if (circuitNetlist.getTotalSystemSize() >= 300) {
                        monitorPairs = {
                            {NetNode{2}, NetNode{0}},
                            {NetNode{3}, NetNode{0}},
                            {NetNode{4}, NetNode{0}},
                            {NetNode{5}, NetNode{0}}
                        };
                    } else {
                        pulseSolver.autoGenerateMonitorPairs(monitorPairs);
                    }

                    PulseSimulationOptions tranOpts;
                    tranOpts.startTime     = cmd.tranStart;
                    tranOpts.stopTime      = cmd.tranStop;
                    tranOpts.initialDt     = cmd.tranStep;
                    tranOpts.minDt         = std::min(cmd.tranStep * 1e-4, 1e-15);
                    tranOpts.maxDt         = (cmd.tranMaxDt > 0.0) ? cmd.tranMaxDt : (cmd.tranStep * 10.0);
                    tranOpts.relTol        = 1e-3;
                    tranOpts.absTol        = 1e-6;
                    tranOpts.maxIterations = 50;

                    pulseSolver.runPulseTransientAnalysis(tranOpts, monitorPairs);
                    break;
                }
                case AnalysisDirective::Kind::NOISE: {
                    std::cout << "\n[RUN ]: Executing Small-Signal Adjoint .NOISE Analysis ("
                              << cmd.acStartFreq << " Hz -> " << cmd.acStopFreq << " Hz)...\n";
                    NoiseCircuit noiseSolver(circuitNetlist);
                    noiseSolver.runNoiseAnalysis(cmd.noiseOutPos,
                                                 cmd.noiseOutNeg,
                                                 cmd.noiseInputSource,
                                                 cmd.acStartFreq,
                                                 cmd.acStopFreq,
                                                 cmd.acPoints);
                    break;
                }
            }

            auto tSimEnd = Clock::now();
            double simMs = std::chrono::duration<double, std::milli>(tSimEnd - tSimStart).count();
            std::cout << "[PERF]: Analysis Completed in " << simMs << " ms\n";
        }

        auto tTotalEnd = Clock::now();
        double totalMs = std::chrono::duration<double, std::milli>(tTotalEnd - tBoot).count();
        std::cout << "================================================================================\n";
        std::cout << "[SUCCESS]: All SPICE analyses completed cleanly in " << totalMs << " ms.\n";
        std::cout << "================================================================================\n";

    } catch (const std::exception& error) {
        std::cerr << "\n[FATAL SYSTEM RUNTIME ERROR]: " << error.what() << "\n";
        return 1;
    }

    return 0;
}