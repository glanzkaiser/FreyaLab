#include "freyalab/VisualizationElectroThermal.h"
#include "freyalab/SimulationWorkspace.h"
#include "freyalab/StatisticalSweep.h"
#include "freyalab/FileParser.h"
#include "freyalab/Netlist.h"
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

static void printNetlistMeasures(const Netlist& netlist) {
    const auto& results = netlist.getMeasureResults();
    if (results.empty()) return;

    std::cout << "\n--- .MEASURE SUMMARY ---\n";
    for (const auto& r : results) {
        std::cout << r.summary << (r.passed ? (" [" + r.unit + "]") : "") << "\n";
    }
}

static void executeSingleNetlistRun(Netlist& netlist) {
    netlist.buildSparsityPattern();
    netlist.simulate(NetlistSimulationOptions{});

    // Ensure .TRAN / .AC / .NOISE directives also run & populate .MEASURE results
    if (!netlist.getAnalysisDirectives().empty()) {
        SimulationWorkspace ws;
        ws.setNetlist(std::shared_ptr<Netlist>(&netlist, [](Netlist*) {}));
        ws.executeBatchDirectives();
    }
    printNetlistMeasures(netlist);
}

static void runBatchDeck(const std::string& netlistFile) {
    // 1. Check for .ALTER scenarios or .MC Monte Carlo directives first
    std::string baseDeck;
    std::vector<AlterScenario> alterScenarios;
    int mcTrials = 0;
    uint64_t mcSeed = 20261123ULL;

    if (StatisticalSweepRunner::extractStatisticalDirectives(
            netlistFile, baseDeck, alterScenarios, mcTrials, mcSeed))
    {
        if (mcTrials > 0) {
            StatisticalSweepRunner runner(mcSeed);
            auto report = runner.runMonteCarlo(netlistFile, mcTrials, [](Netlist& trialNet, const std::string&) {
                executeSingleNetlistRun(trialNet);
            });
            StatisticalSweepRunner::exportReportCsv("freyalab_mc_summary.csv", report);
            return;
        }
        if (!alterScenarios.empty()) {
            StatisticalSweepRunner runner(mcSeed);
            auto report = runner.runAlterScenarios(netlistFile, [](Netlist& trialNet, const std::string&) {
                executeSingleNetlistRun(trialNet);
            });
            StatisticalSweepRunner::exportReportCsv("freyalab_alter_summary.csv", report);
            return;
        }
    }

    // 2. Otherwise check for .STEP sweeps or run single-point batch simulation
    FileParser probeParser;
    Netlist probeNetlist;
    probeParser.parseNetlistFile(netlistFile, probeNetlist);

    const StepDirective& step = probeNetlist.getStepDirective();
    if (!step.active || step.stepVal <= 1e-18) {
        executeSingleNetlistRun(probeNetlist);
        return;
    }

    double dir = (step.stopVal >= step.startVal) ? 1.0 : -1.0;
    int numSteps = static_cast<int>(std::floor(std::abs(step.stopVal - step.startVal) / step.stepVal + 1e-9)) + 1;

    for (int s = 0; s < numSteps; ++s) {
        double curVal = step.startVal + dir * s * step.stepVal;
        std::cout << "\n=== .STEP " << step.paramName << " = " << curVal
                  << " (" << (s + 1) << "/" << numSteps << ") ===\n";

        FileParser stepParser;
        Netlist stepNetlist;
        if (step.isTempSweep) {
            stepNetlist.setTemperatureCelsius(curVal);
        } else {
            stepParser.setParameterOverride(step.paramName, curVal);
        }

        stepParser.parseNetlistFile(netlistFile, stepNetlist);
        if (step.isTempSweep) {
            stepNetlist.setTemperatureCelsius(curVal);
        }
        executeSingleNetlistRun(stepNetlist);
    }
}

int main(int argc, char* argv[]) {
    std::cout << "Initializing FreyaLab Simulator Engine..." << std::endl;

    // Supports both `./freyalab_dashboard --batch deck.sp` and `./freyalab_dashboard deck.sp`
    if (argc >= 2) {
        std::string arg1 = argv[1];
        std::string deckPath = (arg1 == "--batch" || arg1 == "-b")
                                   ? ((argc >= 3) ? argv[2] : "")
                                   : arg1;

        if (deckPath.empty()) {
            std::cerr << "Usage: " << argv[0] << " [--batch <netlist.sp>]" << std::endl;
            return 1;
        }

        runBatchDeck(deckPath);
        std::cout << "FreyaLab Batch Simulation Completed." << std::endl;
        return 0;
    }

    // Launch Interactive OpenGL 3.3 / ImGui CAD & 3D Multi-Physics Studio
    Netlist coreNetlist;
    FreyaLabVisualizer visualizer(&coreNetlist);
    std::cout << "Launching Native OpenGL Engineering Workspace Dashboard..." << std::endl;
    visualizer.runInterfaceWorkspace();
    std::cout << "FreyaLab Application Terminated Smoothly." << std::endl;
    return 0;
}

