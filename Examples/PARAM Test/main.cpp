#include "freyalab/CircuitComponents.h"
#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/ACCircuit.h"
#include "freyalab/PulseCircuit.h"

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

int main(int argc, char* argv[]) {
    // Default ke pdk_test.sp jika tidak ada argumen file dari CLI
    std::string filename = (argc > 1) ? argv[1] : "pdk_test.sp";

    try {
        using Clock = std::chrono::high_resolution_clock;
        auto tBoot = Clock::now();

        std::cout << "\n====================================================================\n";
        std::cout << "         FREYALAB C++17 PDK & MIXED-SIGNAL SPICE SIMULATION ENGINE   \n";
        std::cout << "====================================================================\n";
        std::cout << "[INFO]: Loading PDK netlist file : " << filename << "\n";

        // 1. Parse .PARAM, .MODEL continuation, .SUBCKT dan direktif analisis
        Netlist circuitNetlist;
        FileParser netlistParser;
        netlistParser.parseNetlistFile(filename, circuitNetlist);
        auto tParsed = Clock::now();

        // 2. Bangun matriks sparsitas CSR & pilih backend solver (CSR LU vs BTF AMD KLU)
        circuitNetlist.buildSparsityPattern();
        auto tSymbolic = Clock::now();

        double parseMs = std::chrono::duration<double, std::milli>(tParsed - tBoot).count();
        double symbolicMs = std::chrono::duration<double, std::milli>(tSymbolic - tParsed).count();

        std::cout << std::fixed << std::setprecision(3);
        std::cout << "[INFO]: Compiled MNA System Size : " << circuitNetlist.getTotalSystemSize()
                  << " equations (" << circuitNetlist.getNumNodes() << " external nodes)\n";
        std::cout << "[INFO]: Linear Solver Backend    : "
                  << (circuitNetlist.isUsingKluBackend()
                          ? "BTF AMD KLU (Cached Symbolic Factorization)"
                          : "Direct Left-Looking CSR LU")
                  << "\n";
        std::cout << "[PERF]: Parse & Flatten Time     : " << parseMs << " ms\n";
        std::cout << "[PERF]: CSR + Symbolic Time      : " << symbolicMs << " ms\n\n";

        // Tampilkan pemetaan node rangkaian hasil kompilasi
        circuitNetlist.printComponentNodes();

        const auto& directives = circuitNetlist.getAnalysisDirectives();

        // Fallback jika file .sp tidak mencantumkan .OP / .DC / .AC / .TRAN
        if (directives.empty()) {
            std::cout << "[INFO]: No explicit .DC/.AC/.TRAN card found; running default DC OP + AC Sweep...\n";
            DCCircuit dcSolver(circuitNetlist);
            dcSolver.runOperatingPointAnalysis();

            ACCircuit acSolver(circuitNetlist);
            if (acSolver.isAcCircuit()) {
                std::vector<std::pair<NetNode, NetNode>> monitorPairs;
                acSolver.autoGenerateMonitorPairs(monitorPairs);
                acSolver.runFrequencySweepAnalysis(10.0, 100e6, 100, monitorPairs);
            }
        }

        // 3. Jalankan setiap analisis (.DC, .AC, .TRAN, .OP) sesuai urutan di dalam file .sp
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
                    std::cout << std::scientific << std::setprecision(3);
                    std::cout << "\n[RUN ]: Executing Small-Signal AC Sweep (.AC "
                              << cmd.acStartFreq << " Hz -> " << cmd.acStopFreq << " Hz)...\n";
                    std::cout << std::fixed << std::setprecision(3);

                    ACCircuit acSolver(circuitNetlist);
                    std::vector<std::pair<NetNode, NetNode>> monitorPairs;
                    acSolver.autoGenerateMonitorPairs(monitorPairs);
                    acSolver.runFrequencySweepAnalysis(cmd.acStartFreq, cmd.acStopFreq, cmd.acPoints, monitorPairs);
                    break;
                }
                case AnalysisDirective::Kind::TRANSIENT: {
                    std::cout << std::scientific << std::setprecision(3);
                    std::cout << "\n[RUN ]: Executing 2nd-Order L-Stable TR-BDF2 Transient (.TRAN "
                              << cmd.tranStart << " -> " << cmd.tranStop << " s)...\n";
                    std::cout << std::fixed << std::setprecision(3);

                    PulseCircuit pulseSolver(circuitNetlist);
                    std::vector<std::pair<NetNode, NetNode>> monitorPairs;

                    // Generic topological auto-detection (works for any netlist)
                    pulseSolver.autoGenerateMonitorPairs(monitorPairs);

                    // Generic fallback if no pairs were auto-detected
                    if (monitorPairs.empty()) {
                        int numNodes = circuitNetlist.getNumNodes();
                        for (int id = 1; id < numNodes; ++id) {
                            monitorPairs.emplace_back(NetNode{id}, NetNode{0});
                        }
                    }

                    PulseSimulationOptions tranOpts;
                    tranOpts.startTime = cmd.tranStart;
                    tranOpts.stopTime = cmd.tranStop;
                    tranOpts.initialDt = cmd.tranStep;
                    tranOpts.minDt = std::max(cmd.tranStep * 0.1, 0.5e-12); // 0.5 ps floor (~30 pts per 15 ps edge)
                    tranOpts.maxDt = (cmd.tranMaxDt > 0.0) ? cmd.tranMaxDt : 25e-12; // 25 ps ceiling (~10 pts per 250 ps plateau)
                    tranOpts.relTol = 2e-3;
                    tranOpts.absTol = 1e-5;
                    tranOpts.maxIterations = 50;

                    pulseSolver.runPulseTransientAnalysis(tranOpts, monitorPairs);

                    break;
                }
                default:
                    break;
            }

            auto tSimEnd = Clock::now();
            double simMs = std::chrono::duration<double, std::milli>(tSimEnd - tSimStart).count();
            std::cout << std::fixed << std::setprecision(3);
            std::cout << "[PERF]: Analysis Completed in " << simMs << " ms\n";
        }

        auto tTotalEnd = Clock::now();
        double totalMs = std::chrono::duration<double, std::milli>(tTotalEnd - tBoot).count();
        std::cout << "\n====================================================================\n";
        std::cout << "[SUCCESS]: All PDK analyses completed cleanly in " << totalMs << " ms.\n";
        std::cout << "====================================================================\n\n";

    } catch (const std::exception& error) {
        std::cerr << "\n[FATAL SYSTEM RUNTIME ERROR]: " << error.what() << "\n";
        return 1;
    }

    return 0;
}
