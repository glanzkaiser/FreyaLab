// DCCircuit.cpp
#include "freyalab/DCCircuit.h"
#include "freyalab/CircuitComponents.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

DCCircuit::DCCircuit(Netlist& netlistInstance) : netlist(netlistInstance) {}

bool DCCircuit::solveMna() {
    int systemSize = netlist.getTotalSystemSize();
    if (systemSize == 0) {
        netlist.buildSparsityPattern();
        systemSize = netlist.getTotalSystemSize();
    }

    MnaMatrixContext ctx = netlist.makeMatrixContext(0.0, 0.0, 0);

    // 1. Direct Newton-Raphson attempt (fast path for linear & moderately nonlinear circuits)
    bool ok = netlist.runNewtonRaphson(ctx, 200, 1e-4, 1e-7);

    // 2. SPICE Source-Stepping Homotopy fallback for deep cascaded VLSI meshes & high-gain loops
    if (!ok) {
        std::vector<std::pair<Component*, double>> savedSources;
        netlist.inspectComponents([&savedSources](Component& comp, MnaIndex) {
            ComponentType cType = comp.getType();
            if (cType == ComponentType::VOLTAGE_SOURCE || cType == ComponentType::CURRENT_SOURCE) {
                savedSources.push_back({&comp, comp.getValue()});
            }
        });

        if (!savedSources.empty()) {
            // Reset state to trivial 0V solution (exact solution at scale = 0.0)
            std::fill(netlist.getStateV().begin(), netlist.getStateV().end(), 0.0);
            netlist.inspectComponents([](Component& comp, MnaIndex) {
                comp.resetState();
            });

            double scale = 0.0;
            double step  = 0.05; // 5% supply ramp increments
            bool homotopyFailed = false;

            while (scale < 1.0 - 1e-12) {
                double nextScale = std::min(1.0, scale + step);
                for (auto& entry : savedSources) {
                    entry.first->setValue(entry.second * nextScale);
                }

                std::vector<double> backupState = netlist.getStateV();
                bool stepOk = netlist.runNewtonRaphson(ctx, 120, 1e-4, 1e-7);

                if (stepOk) {
                    scale = nextScale;
                    step = std::min(0.10, step * 1.25);
                } else {
                    netlist.getStateV() = backupState;
                    step *= 0.5;
                    if (step < 1e-4) {
                        homotopyFailed = true;
                        break;
                    }
                }
            }

            // Always restore exact original source values
            for (auto& entry : savedSources) {
                entry.first->setValue(entry.second);
            }

            if (!homotopyFailed) {
                // Polish at 100% nominal bias from the homotopy-converged operating point
                ok = netlist.runNewtonRaphson(ctx, 200, 1e-4, 1e-7);
            }
        }
    }

    if (ok) {
        netlist.getHistoricV() = netlist.getStateV();
        netlist.getMidpointV() = netlist.getStateV();
        netlist.commitComponentHistories(ctx);
    }
    return ok;
}

void DCCircuit::printOperatingPointTable(const std::vector<double>& state) {
    std::cout << "\n=======================================================================================\n"
              << "                                DC OPERATING POINT TABLE                               \n"
              << "=======================================================================================\n"
              << std::left << std::setw(12) << "Name"
              << std::setw(15) << "Nodes"
              << std::setw(15) << "V-Drop(V)"
              << std::setw(15) << "Current(A)"
              << std::setw(15) << "Power(W)"
              << std::setw(15) << "Type" << "\n"
              << "---------------------------------------------------------------------------------------\n";

    SimulationContext simCtx = netlist.makeSimulationContext(state, 0.0, 0, 0.0);

    netlist.inspectComponents([&state, &simCtx](const Component& comp, MnaIndex extraIdx) {
        double vDrop = comp.calculateVoltageDrop(state);
        double current = comp.calculateCurrent(simCtx, extraIdx);

        // Generator convention sign correction for independent Voltage Sources
        if (comp.getType() == ComponentType::VOLTAGE_SOURCE) {
            current = -current;
        }

        double power = std::abs(vDrop * current);

        std::string typeStr;
        switch (comp.getType()) {
            case ComponentType::RESISTOR:       typeStr = "Resistor"; break;
            case ComponentType::VOLTAGE_SOURCE: typeStr = "V-Source"; break;
            case ComponentType::CAPACITOR:      typeStr = "Capacitor"; break;
            case ComponentType::INDUCTOR:       typeStr = "Inductor"; break;
            case ComponentType::DIODE:          typeStr = "Diode"; break;
            case ComponentType::MOSFET:         typeStr = "MOSFET"; break;
            case ComponentType::FINFET:         typeStr = "FinFET"; break;
            case ComponentType::RIBBONFET:      typeStr = "RibbonFET"; break;
            case ComponentType::GAA_FET:        typeStr = "GAA-FET"; break;
            case ComponentType::BJT:            typeStr = "BJT"; break;
            case ComponentType::DIGITAL_IC:     typeStr = "Logic Gate"; break;
            default:                            typeStr = "Behavioral"; break;
        }

        std::stringstream ss;
        const auto& nodes = comp.getNodes();
        for (size_t i = 0; i < nodes.size(); ++i) {
            ss << nodes[i].id;
            if (i + 1 < nodes.size()) ss << ",";
        }

        std::cout << std::left << std::setw(12) << comp.getName()
                  << std::setw(15) << ss.str()
                  << std::setw(15) << std::fixed << std::setprecision(5) << vDrop
                  << std::setw(15) << current
                  << std::setw(15) << power
                  << std::setw(15) << typeStr << "\n";
    });

    std::cout << "=======================================================================================\n";
    std::cout << "                       DETAILED MULTI-TERMINAL ACTIVE DEVICE TELEMETRY                 \n";
    std::cout << "=======================================================================================\n";
    std::cout << std::left << std::setw(12) << "Device"
              << std::setw(14) << "Model"
              << std::setw(20) << "Term 1 (C/D)"
              << std::setw(20) << "Term 2 (B/G)"
              << std::setw(20) << "Term 3 (E/S)" << "\n";
    std::cout << "---------------------------------------------------------------------------------------\n";

    netlist.inspectComponents([this, &state, &simCtx](const Component& comp, MnaIndex extraIdx) {
        const auto& nodes = comp.getNodes();
        if (nodes.size() < 3) return;

        ComponentType cType = comp.getType();

        if (cType == ComponentType::BJT) {
            double I_c = comp.calculateCurrent(simCtx, extraIdx);
            double I_b = 0.0;
            if (const auto* bjt = dynamic_cast<const VbicBjtAdvanced*>(&comp)) {
                I_b = bjt->calculateBaseCurrent(simCtx);
            }
            double I_e = -(I_c + I_b);        

            std::cout << std::left << std::setw(12) << comp.getName()
                      << std::setw(14) << "VBIC-BJT"
                      << "Ic: " << std::setw(16) << std::scientific << std::setprecision(4) << I_c
                      << "Ib: " << std::setw(16) << I_b
                      << "Ie: " << std::setw(16) << I_e << "\n";
        }
        else if (cType == ComponentType::MOSFET ||
                 cType == ComponentType::FINFET ||
                 cType == ComponentType::RIBBONFET ||
                 cType == ComponentType::GAA_FET) {
            std::string modelLabel = "MOSFET";
            if (cType == ComponentType::FINFET)         modelLabel = "FinFET";
            else if (cType == ComponentType::RIBBONFET) modelLabel = "RibbonFET";
            else if (cType == ComponentType::GAA_FET)   modelLabel = "GAA-FET";

            // Delegates directly to Mosfet::calculateCurrent or BsimCmgFet::calculateCurrent
            double I_d = comp.calculateCurrent(simCtx, extraIdx);
            double I_g = 0.0;
            double I_s = -I_d;

            std::cout << std::left << std::setw(12) << comp.getName()
                      << std::setw(14) << modelLabel
                      << "Id: " << std::setw(16) << std::scientific << std::setprecision(4) << I_d
                      << "Ig: " << std::setw(16) << I_g
                      << "Is: " << std::setw(16) << I_s << "\n";
        }
    });
    std::cout << "=======================================================================================\n\n";
}

void DCCircuit::runOperatingPointAnalysis() {
    std::cout << "Starting DC Operating Point Analysis..." << std::endl;
    if (solveMna()) {
        const auto& state = netlist.getCurrentState();
        printOperatingPointTable(state);
    } else {
        std::cerr << "Error: DC Operating Point failed to find a stable solution." << std::endl;
    }
}

void DCCircuit::runDcSweepAnalysis(const std::string& sourceName, double startVal, double stopVal, double stepVal) {
    std::cout << "Executing DC Parametric Sweep Analysis on source: " << sourceName << std::endl;

    std::ofstream csvV("dc_sweep_voltage.csv");
    std::ofstream csvI("dc_sweep_current.csv");
    std::ofstream csvP("dc_sweep_power.csv");

    if (!csvV.is_open() || !csvI.is_open() || !csvP.is_open()) {
        throw std::runtime_error("Fatal Error: Could not generate DC Sweep CSV file handles.");
    }

    csvV << "SweepValue";
    csvI << "SweepValue";
    csvP << "SweepValue";

    int systemSize = netlist.getTotalSystemSize();
    if (systemSize == 0) {
        netlist.buildSparsityPattern();
        systemSize = netlist.getTotalSystemSize();
    }

    netlist.inspectComponents([&csvV, &csvI, &csvP](const Component& comp, MnaIndex extraIdx) {
        (void)extraIdx;
        csvV << "," << comp.getName() << "_VDrop";
        csvI << "," << comp.getName() << "_Current";
        csvP << "," << comp.getName() << "_Power";
    });
    csvV << "\n";
    csvI << "\n";
    csvP << "\n";

    // Automatically align step magnitude and sign with sweep direction (startVal -> stopVal)
    double stepMag = (std::abs(stepVal) > 1e-15) ? std::abs(stepVal) : 0.1;
    double signedStep = (stopVal >= startVal) ? stepMag : -stepMag;
    double eps = stepMag * 0.01;

    double currentSweepVal = startVal;
    std::vector<double> initialStateBackup = netlist.getCurrentState();
    std::vector<double> lastValidState(netlist.getStateV().size(), 0.0);

    // 1. Save the original parameter/source value before mutating it during the sweep
    double originalSourceVal = 0.0;
    bool hasOriginalVal = false;
    netlist.inspectComponents([&](Component& comp, MnaIndex extraIdx) {
        (void)extraIdx;
        if (!hasOriginalVal && comp.getName() == sourceName) {
            originalSourceVal = comp.getValue();
            hasOriginalVal = true;
        }
    });

    auto hasMoreSteps = [&]() -> bool {
        if (std::abs(stopVal - startVal) <= 1e-15) {
            return std::abs(currentSweepVal - startVal) <= eps;
        }
        return (signedStep > 0.0)
            ? (currentSweepVal <= stopVal + eps)
            : (currentSweepVal >= stopVal - eps);
    };

    while (hasMoreSteps()) {
        // Mutate target DC source (or BSIM-CMG VTH0) sweep value
        netlist.inspectComponents([&sourceName, currentSweepVal](Component& comp, MnaIndex extraIdx) {
            (void)extraIdx;
            if (comp.getName() == sourceName) {
                comp.setValue(currentSweepVal);
            }
        });

        MnaMatrixContext ctx = netlist.makeMatrixContext(0.0, 0.0, 0);

        try {
            // Solver continuity: use the last converged solution as initial guess
            if (!lastValidState.empty() && lastValidState.size() == netlist.getStateV().size()) {
                netlist.getStateV() = lastValidState;
            }

            if (!netlist.runNewtonRaphson(ctx, 100, 1e-3, 1e-6)) {
                throw std::runtime_error("Newton-Raphson divergence on sweep element step.");
            }

            netlist.commitComponentHistories(ctx);

            const auto& state = netlist.getCurrentState();
            lastValidState = state;

            csvV << currentSweepVal;
            csvI << currentSweepVal;
            csvP << currentSweepVal;

            SimulationContext sweepSimCtx = netlist.makeSimulationContext(state, 0.0, 0, 0.0);        

            // Collect telemetry across all components (MOSFET, BJT, FinFET, RibbonFET, GAA-FET)
            netlist.inspectComponents([&state, &sweepSimCtx, &csvV, &csvI, &csvP](const Component& comp, MnaIndex extraIdx) {
                double vDrop = comp.calculateVoltageDrop(state);
                double current = comp.calculateCurrent(sweepSimCtx, extraIdx);

                if (comp.getType() == ComponentType::VOLTAGE_SOURCE) {
                    current = -current;
                }

                double power = std::abs(vDrop * current);

                csvV << "," << vDrop;
                csvI << "," << current;
                csvP << "," << power;
            });

            csvV << "\n";
            csvI << "\n";
            csvP << "\n";

        } catch (const std::exception& e) {
            std::cerr << "Warning: Sweep step failure at value " << currentSweepVal
                      << " due to convergence breakdown: " << e.what() << std::endl;
        }

        currentSweepVal += signedStep;
    }

    // 2. Restore original source value and state vector so subsequent analyses (.AC, .TRAN) start clean
    if (hasOriginalVal) {
        netlist.inspectComponents([&](Component& comp, MnaIndex extraIdx) {
            (void)extraIdx;
            if (comp.getName() == sourceName) {
                comp.setValue(originalSourceVal);
            }
        });
    }
    if (!initialStateBackup.empty() && initialStateBackup.size() == netlist.getStateV().size()) {
        netlist.getStateV() = initialStateBackup;
    }

    csvV.close();
    csvI.close();
    csvP.close();

    std::cout << "DC Sweep completed successfully. Matrix datasets committed to CSV." << std::endl;
   
}

