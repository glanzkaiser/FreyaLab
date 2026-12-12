// main.cpp
#include "freyalab/CircuitComponents.h"
#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/ACCircuit.h"
#include "freyalab/PulseCircuit.h"
#include <algorithm>
#include <cctype>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <regex>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

// Parse optional ".PROBE V(2) V(10) ..." or ".PRINT TRAN V(2) ..." directives directly from the .sp file
std::vector<std::pair<NetNode, NetNode>> extractProbePairsFromNetlistFile(const std::string& filepath, int maxNodeId) {
    std::vector<std::pair<NetNode, NetNode>> pairs;
    std::set<std::pair<int, int>> seenPairs;
    std::ifstream in(filepath);
    if (!in.is_open()) return pairs;

    std::regex vProbeRegex(R"([Vv]\(\s*(\d+)\s*(?:,\s*(\d+)\s*)?\))");
    std::string line;
    while (std::getline(in, line)) {
        // Trim leading whitespace
        size_t first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) continue;
        std::string trimmed = line.substr(first);

        // Convert prefix to uppercase to match .PROBE or .PRINT
        std::string upperPrefix = trimmed.substr(0, 6);
        std::transform(upperPrefix.begin(), upperPrefix.end(), upperPrefix.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

        if (upperPrefix.rfind(".PROBE", 0) == 0 || upperPrefix.rfind(".PRINT", 0) == 0) {
            auto begin = std::sregex_iterator(trimmed.begin(), trimmed.end(), vProbeRegex);
            auto end   = std::sregex_iterator();
            for (auto it = begin; it != end; ++it) {
                int nPos = std::stoi((*it)[1].str());
                int nNeg = (*it)[2].matched ? std::stoi((*it)[2].str()) : 0;
                if (nPos > 0 && nPos <= maxNodeId && nNeg >= 0 && nNeg <= maxNodeId) {
                    if (seenPairs.insert({nPos, nNeg}).second) {
                        pairs.emplace_back(NetNode{nPos}, NetNode{nNeg});
                    }
                }
            }
        }
    }
    return pairs;
}


// Dynamically build monitor pairs using .PROBE/.PRINT directives or topological Cause/Effect detection
std::vector<std::pair<NetNode, NetNode>> buildDynamicMonitorPairs(
    const std::string& filepath,
    const Netlist& circuitNetlist,
    PulseCircuit& pulseSolver,
    size_t maxAutoMonitors = 6) {

    // 1. Honor explicit .PROBE / .PRINT directives in the .sp file first
    auto probed = extractProbePairsFromNetlistFile(filepath, circuitNetlist.getNumNodes());
    if (!probed.empty()) {
        return probed;
    }

    // 2. Use topological Cause & Effect auto-selection (capped at maxAutoMonitors for large meshes)
    std::vector<std::pair<NetNode, NetNode>> pairs;
    size_t cap = (circuitNetlist.getTotalSystemSize() >= 300) ? maxAutoMonitors : 0;
    pulseSolver.autoGenerateMonitorPairs(pairs, cap);
    return pairs;
}
} // namespace

int main(int argc, char* argv[]) {
    std::string filename = (argc > 1) ? argv[1] : "vlsi_mesh_test.sp";
    size_t maxMonitors   = (argc > 2) ? static_cast<size_t>(std::stoul(argv[2])) : 6;

    try {
        if (!std::filesystem::exists(filename)) {
            throw std::runtime_error("Netlist file not found: " + filename);
        }

        using Clock = std::chrono::steady_clock;
        auto tBoot = Clock::now();

        std::cout << "================================================================================\n";
        std::cout << "            FREYALAB C++17 MIXED-SIGNAL SPICE & KLU BENCHMARK ENGINE            \n";
        std::cout << "================================================================================\n";
        std::cout << "[INFO]: Loading SPICE netlist blueprint: " << filename << "\n";

        Netlist circuitNetlist;
        FileParser netlistParser;
        netlistParser.parseNetlistFile(filename, circuitNetlist);
        auto tParsed = Clock::now();

        circuitNetlist.buildSparsityPattern();
        auto tSymbolic = Clock::now();

        double parseMs    = std::chrono::duration<double, std::milli>(tParsed - tBoot).count();
        double symbolicMs = std::chrono::duration<double, std::milli>(tSymbolic - tParsed).count();

        std::cout << std::fixed << std::setprecision(3);
        std::cout << "[INFO]: Compiled MNA System Size : " << circuitNetlist.getTotalSystemSize()
                  << " equations (" << circuitNetlist.getNumNodes() << " external nodes)\n";
        std::cout << "[INFO]: Active Linear Backend    : "
                  << (circuitNetlist.isUsingKluBackend()
                          ? "BTF + AMD KLU (Cached Symbolic Factorization)"
                          : "Direct Left-Looking CSR LU")
                  << "\n";
        std::cout << "[PERF]: Netlist Flatten & Parse  : " << parseMs << " ms\n";
        std::cout << "[PERF]: CSR + Symbolic Analysis  : " << symbolicMs << " ms\n";
        std::cout << "--------------------------------------------------------------------------------\n";

        const auto& directives = circuitNetlist.getAnalysisDirectives();

        if (directives.empty()) {
            std::cout << "[INFO]: No explicit .DC/.AC/.TRAN directive found; running default DC OP + AC Sweep.\n";
            DCCircuit dcSolver(circuitNetlist);
            dcSolver.runOperatingPointAnalysis();

            ACCircuit acSolver(circuitNetlist);
            if (acSolver.isAcCircuit()) {
                std::vector<std::pair<NetNode, NetNode>> monitorPairs;
                acSolver.autoGenerateMonitorPairs(monitorPairs);
                acSolver.runFrequencySweepAnalysis(10.0, 100e6, 100, monitorPairs);
            }
        }

            for (const auto& cmd : directives) {
            auto tSimStart = Clock::now();

            switch (cmd.kind) {
                case AnalysisDirective::Kind::DC_OP: {
                    DCCircuit dcSolver(circuitNetlist);
                    dcSolver.runOperatingPointAnalysis();
                    break;
                }
                case AnalysisDirective::Kind::DC_SWEEP: {
                    DCCircuit dcSolver(circuitNetlist);
                    dcSolver.runDcSweepAnalysis(cmd.dcSourceName, cmd.dcStart, cmd.dcStop, cmd.dcStep);
                    break;
                }
                case AnalysisDirective::Kind::AC_SWEEP: {
                    ACCircuit acSolver(circuitNetlist);
                    std::vector<std::pair<NetNode, NetNode>> monitorPairs;
                    acSolver.autoGenerateMonitorPairs(monitorPairs);
                    acSolver.runFrequencySweepAnalysis(cmd.acStartFreq, cmd.acStopFreq, cmd.acPoints, monitorPairs);
                    break;
                }
                case AnalysisDirective::Kind::TRANSIENT: {
                    PulseCircuit pulseSolver(circuitNetlist);
                    std::vector<std::pair<NetNode, NetNode>> monitorPairs =
                        buildDynamicMonitorPairs(filename, circuitNetlist, pulseSolver, maxMonitors);

                    const bool isLargeMesh = circuitNetlist.isUsingKluBackend(); // true only when totalSize >= 300

                PulseSimulationOptions tranOpts;
                tranOpts.startTime            = cmd.tranStart;
                tranOpts.stopTime             = cmd.tranStop;
                tranOpts.initialDt            = cmd.tranStep;
                tranOpts.minDt                = isLargeMesh ? std::max(cmd.tranStep * 1e-6, 1.0e-18) // Sub-femtosecond recovery floor for OSDI FinFETs
                                                            : std::max(cmd.tranStep * 1e-6, 1.0e-17);
                tranOpts.maxDt                = (cmd.tranMaxDt > 0.0) ? cmd.tranMaxDt : std::max(cmd.tranStep, 5.0e-12);
                tranOpts.relTol = isLargeMesh ? 1e-3 : 2e-3;
                tranOpts.absTol = isLargeMesh ? 1e-5 : 1e-5;
                tranOpts.maxIterations = isLargeMesh ? 45 : 120;

                tranOpts.useInitialConditions = cmd.useInitialConditions;


                    pulseSolver.runPulseTransientAnalysis(tranOpts, monitorPairs);
                    break;
                }
            }

            auto tSimEnd = Clock::now();
            double simMs = std::chrono::duration<double, std::milli>(tSimEnd - tSimStart).count();
            std::cout << "[PERF]: Simulation Execution Time: " << simMs << " ms\n";
        }

        auto tTotalEnd = Clock::now();
        double totalMs = std::chrono::duration<double, std::milli>(tTotalEnd - tBoot).count();
        std::cout << "================================================================================\n";
        std::cout << "[SUCCESS]: Total Wall-Clock Runtime = " << totalMs << " ms\n";
        std::cout << "================================================================================\n";

    } catch (const std::exception& error) {
        std::cerr << "\n[FATAL SYSTEM RUNTIME ERROR]: " << error.what() << "\n";
        return 1;
    }

    return 0;
}
