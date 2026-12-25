// PulseCircuit.cpp
#include "freyalab/PulseCircuit.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/MeasureEvaluator.h"
#include "freyalab/CircuitComponents.h"
#include "freyalab/math.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

PulseCircuit::PulseCircuit(Netlist& netlistInstance) : netlist(netlistInstance) {}

bool PulseCircuit::isPulseCircuit() {
    if (netlist.getTotalSystemSize() == 0) {
        netlist.buildSparsityPattern();
    }

    bool hasPulseFeatures = false;
    netlist.inspectComponents([&](const Component& comp, MnaIndex extraIdx) {
        (void)extraIdx;
        ComponentType cType = comp.getType();
        if (cType == ComponentType::VOLTAGE_SOURCE) {
            if (const auto* vSrc = dynamic_cast<const VoltageSource*>(&comp)) {
                const SourceType sType = vSrc->getSourceType();
                if (sType != SourceType::DC && sType != SourceType::AC) {
                    hasPulseFeatures = true;
                }
            }
        } else if (cType == ComponentType::DIGITAL_IC ||
                   cType == ComponentType::PWM_CONTROLLER ||
                   cType == ComponentType::MOSFET ||
                   cType == ComponentType::FINFET ||
                   cType == ComponentType::RIBBONFET ||
                   cType == ComponentType::GAA_FET ||
                   cType == ComponentType::MOS2_FET ||
                   cType == ComponentType::CNTFET ||
                   cType == ComponentType::NCFET ||
                   cType == ComponentType::MRAM_CELL ||
                   cType == ComponentType::RERAM_CELL ||
                   cType == ComponentType::FEFET_CELL ||
                   cType == ComponentType::MEMRISTOR_CELL ||
                   cType == ComponentType::BJT ||
                   cType == ComponentType::IGBT ||
                   cType == ComponentType::THYRISTOR_DEVICE ||
                   cType == ComponentType::CAPACITOR ||
                   cType == ComponentType::INDUCTOR) {
            hasPulseFeatures = true;
        }

    });

    return (netlist.getTotalSystemSize() > 0) && hasPulseFeatures;
}

void PulseCircuit::detectAndPrintCauseEffectNodes(std::vector<NetNode>& causevector,
                                                  std::vector<NetNode>& effectvector) {
    std::set<NetNode> causeNodes;
    std::set<NetNode> effectNodes;

    // 1. Inspect the topology and populate unique Cause and Effect NetNode sets
    netlist.inspectComponents([&](const Component& comp, MnaIndex extraIdx) {
        (void)extraIdx;
        ComponentType type = comp.getType();
        const auto& nodes = comp.getNodes();

        if (nodes.empty()) return;

        // Cause node discovery rule (active stimulus drivers & gate outputs)
        if (type == ComponentType::VOLTAGE_SOURCE || type == ComponentType::CURRENT_SOURCE) {
            if (!nodes[0].isGround()) causeNodes.insert(nodes[0]);
        }
        else if (type == ComponentType::DIGITAL_IC) {
            // BehaviorLogicGateComponent convention: [InA, (InB...), Out] -> output pin is nodes.back()
            if (nodes.size() >= 2 && !nodes.back().isGround()) {
                causeNodes.insert(nodes.back());
            }
        }
        else if (!comp.getName().empty() && (comp.getName()[0] == 'U' || comp.getName()[0] == 'X')) {
            if (nodes.size() >= 2 && !nodes.back().isGround()) {
                causeNodes.insert(nodes.back());
            }
        }
        // Effect node discovery rule (reactive energy tanks + active transistor/eNVM switching nodes)
        if (type == ComponentType::CAPACITOR || type == ComponentType::INDUCTOR ||
            type == ComponentType::MRAM_CELL || type == ComponentType::RERAM_CELL ||
            type == ComponentType::MEMRISTOR_CELL) {
            for (NetNode node : nodes) {
                if (!node.isGround()) effectNodes.insert(node);
            }
        }
        else if (type == ComponentType::MOSFET ||
                 type == ComponentType::FINFET ||
                 type == ComponentType::RIBBONFET ||
                 type == ComponentType::GAA_FET ||
                 type == ComponentType::MOS2_FET ||
                 type == ComponentType::CNTFET ||
                 type == ComponentType::NCFET ||
                 type == ComponentType::FEFET_CELL ||
                 type == ComponentType::BJT) {
            // Terminal 0 is Drain (FET/FeFET) or Collector (BJT)
            if (!nodes[0].isGround()) effectNodes.insert(nodes[0]);
        }
    });

    // 2. Clean up conflicts: a cause node overrides an effect node
    for (NetNode cause : causeNodes) {
        effectNodes.erase(cause);
    }

    // 3. Transfer discovered sets into output vectors
    causevector.clear();
    effectvector.clear();

    for (NetNode node : causeNodes) causevector.push_back(node);
    for (NetNode node : effectNodes) effectvector.push_back(node);

    // 4. Diagnostic display output
    std::cout << "\n========================================================================================\n";
    std::cout << "                 FREYALAB TOPOLOGICAL CAUSE & EFFECT CACHE DETECTOR                     \n";
    std::cout << "========================================================================================\n";

    std::cout << " [CAUSE NODES] (Active Forcing Elements / Instant Switch Drivers):\n";
    if (causevector.empty()) {
        std::cout << "   -> None Detected\n";
    } else {
        for (NetNode node : causevector) {
            std::cout << "   -> Node " << std::left << std::setw(3) << node.id
                      << " (" << netlist.getNodeName(node) << ") [Driven by active command stimulus]\n";
        }
    }

    std::cout << "\n [EFFECT NODES] (Dynamic Storage Networks / Active Switching Outputs):\n";
    if (effectvector.empty()) {
        std::cout << "   -> None Detected\n";
    } else {
        for (NetNode node : effectvector) {
            std::cout << "   -> Node " << std::left << std::setw(3) << node.id
                      << " (" << netlist.getNodeName(node) << ") [Dynamic energy tank / switching output]\n";
        }
    }
    std::cout << "========================================================================================\n\n";
}

void PulseCircuit::autoGenerateMonitorPairs(std::vector<std::pair<NetNode, NetNode>>& monitorPairs,
                                            size_t maxPairs) {
    std::vector<NetNode> causes;
    std::vector<NetNode> effects;
    detectAndPrintCauseEffectNodes(causes, effects);

    monitorPairs.clear();

    std::cout << "========================================================================================\n"
              << "                 FREYALAB AUTOMATED TOPOLOGICAL MONITOR PAIR COMPILER                    \n"
              << "========================================================================================\n";

    // Preserve 100% original behavior for all standard/small circuits (maxPairs == 0)
    if (maxPairs == 0) {
        std::cout << " [GENERATED CAUSE PAIRS]:\n";
        for (NetNode node : causes) {
            monitorPairs.push_back({node, NetNode{0}});
            std::cout << "   -> Paired: V(Node_" << node.id << ", GND)\n";
        }

        std::cout << "\n [GENERATED EFFECT PAIRS]:\n";
        for (NetNode node : effects) {
            monitorPairs.push_back({node, NetNode{0}});
            std::cout << "   -> Paired: V(Node_" << node.id << ", GND)\n";
        }
        std::cout << "========================================================================================\n\n";
        return;
    }

    // Large VLSI mesh mode (maxPairs > 0): prefer top-level pins and cap column count
    auto filterTopLevel = [&](const std::vector<NetNode>& src) {
        std::vector<NetNode> top;
        for (NetNode n : src) {
            if (n.isGround() || n.id == 1) continue;
            std::string name = netlist.getNodeName(n);
            if (name.find(':') == std::string::npos && name.find('.') == std::string::npos) {
                top.push_back(n);
            }
        }
        return top.empty() ? src : top;
    };

    auto topCauses  = filterTopLevel(causes);
    auto topEffects = filterTopLevel(effects);

    auto appendSampled = [&](const std::vector<NetNode>& pool, size_t quota, const char* label) {
        std::cout << " [" << label << "]:\n";
        if (pool.empty() || quota == 0) return;

        if (pool.size() <= quota) {
            for (NetNode node : pool) {
                if (monitorPairs.size() >= maxPairs) break;
                monitorPairs.push_back({node, NetNode{0}});
                std::cout << "   -> Paired: V(Node_" << node.id << " [" << netlist.getNodeName(node) << "], GND)\n";
            }
        } else {
            for (size_t i = 0; i < quota && monitorPairs.size() < maxPairs; ++i) {
                size_t idx = (quota == 1) ? 0 : (i * (pool.size() - 1)) / (quota - 1);
                NetNode node = pool[idx];
                monitorPairs.push_back({node, NetNode{0}});
                std::cout << "   -> Paired: V(Node_" << node.id << " [" << netlist.getNodeName(node) << "], GND)\n";
            }
        }
    };

    size_t causeQuota  = std::max<size_t>(1, maxPairs / 3);
    size_t effectQuota = maxPairs - causeQuota;
    appendSampled(topCauses, causeQuota, "GENERATED CAUSE PAIRS");
    std::cout << "\n";
    appendSampled(topEffects, effectQuota, "GENERATED EFFECT PAIRS");
    std::cout << "========================================================================================\n\n";
}


bool PulseCircuit::solveTransientStep(MnaMatrixContext& ctx, double targetTime, double currentDt, int stepPhase) {
    ctx.time = targetTime;
    ctx.dt = currentDt;
    ctx.orderStep = stepPhase; // 1 = Trapezoidal Midpoint Substep, 2 = BDF2 Final Step Boundary
    const int maxIter  = netlist.isUsingKluBackend() ? 45 : 150;
    const double absTol = netlist.isUsingKluBackend() ? 1e-4 : 1e-5;
    return netlist.runNewtonRaphson(ctx, maxIter, 2e-3, absTol);
}


void PulseCircuit::runPulseTransientAnalysis(const PulseSimulationOptions& options,
                                             const std::vector<std::pair<NetNode, NetNode>>& monitorPairs) {
    if (netlist.getTotalSystemSize() == 0) {
        netlist.buildSparsityPattern();
    }

    int columnsWidth = static_cast<int>(monitorPairs.size()) * 28 + 80;

    // Save caller stream formatting and enforce scientific precision for sub-ns telemetry
    std::ios_base::fmtflags savedFlags = std::cout.flags();
    std::streamsize savedPrec = std::cout.precision();
    std::cout << std::scientific << std::setprecision(4);

    std::cout << "\n=" << std::string(columnsWidth, '=') << "\n"
              << "                        PULSE TRANSIENT SIMULATION METRIC TABLE (TR-BDF2)                        \n"
              << "=" << std::string(columnsWidth, '=') << "\n";

    const bool isSubNsRun     = (options.stopTime < 1e-6);
    const double timeDispMult = isSubNsRun ? 1e12 : 1e6;
    const double slewDispMult = isSubNsRun ? 1e-9 : 1e-6;
    const std::string timeCol = isSubNsRun ? "Time(ps)" : "Time(us)";
    const std::string slewCol = isSubNsRun ? "Slew(V/ns)" : "Fill Vel.(V/us)";

    std::cout << std::left << std::setw(14) << timeCol;
    for (const auto& pair : monitorPairs) {
        std::string label = "V(" + std::to_string(pair.first.id) + ")[V]";
        std::cout << std::setw(28) << label;
    }
    std::cout << std::setw(16) << "I_Base(A)"
              << std::setw(16) << "I_Collector(A)"
              << std::setw(16) << "I_Emitter(A)"
              << std::setw(20) << slewCol << "\n"
              << std::string(columnsWidth + 1, '-') << "\n";

    std::vector<char> csvWriteBuffer(65536);
    std::ofstream pulseCsv;
    pulseCsv.rdbuf()->pubsetbuf(csvWriteBuffer.data(), static_cast<std::streamsize>(csvWriteBuffer.size()));
    pulseCsv.open("pulse_transient_comprehensive_data.csv");
    if (!pulseCsv.is_open()) {
        std::cout.flags(savedFlags);
        std::cout.precision(savedPrec);
        throw std::runtime_error("Fatal Error: Unable to instantiate comprehensive pulse data output file handle.");
    }
    pulseCsv << std::scientific << std::setprecision(8);

    pulseCsv << "Time(s)";
    for (const auto& pair : monitorPairs) {
        pulseCsv << ",V_" << std::to_string(pair.first.id) << "(V)";
    }
    pulseCsv << ",I_Base(A),I_Collector(A),I_Emitter(A),Fill_Velocity(V/us)\n";

    double t = options.startTime;
    double dt = options.initialDt;
    double stopT = options.stopTime;
    const double gamma = 2.0 - std::sqrt(2.0);

    const bool hasMeasureDirectives = !netlist.getMeasureDirectives().empty();
    std::vector<double> measTimePoints;
    std::vector<std::vector<double>> measStateHistory;
    if (hasMeasureDirectives) {
        measTimePoints.reserve(1024);
        measStateHistory.reserve(1024);
    }

    auto& G_mat = netlist.getGMatrix();
    auto& B_vec = netlist.getBVector();
    auto& state_V = netlist.getStateV();
    auto& hist_V = netlist.getHistoricV();
    auto& mid_V = netlist.getMidpointV();

    MnaMatrixContext ctx{ G_mat, B_vec, &state_V, &hist_V, &mid_V, t, dt, 0, MnaIndex{}, netlist.getTemperatureCelsius(), netlist.getThermalVoltage() };

    // Pre-cache komponen aktif satu kali di luar loop waktu
    struct CachedComp {
        Component* comp;
        MnaIndex extraIdx;
    };
    std::vector<CachedComp> allComps;
    std::vector<Component*> breakpointComps;
    std::vector<std::pair<const Component*, MnaIndex>> bjtComps;
    const size_t estComps = static_cast<size_t>(netlist.getTotalSystemSize());
    allComps.reserve(estComps);
    breakpointComps.reserve(estComps);

    netlist.inspectComponents([&](Component& comp, MnaIndex extraIdx) {
        allComps.push_back({&comp, extraIdx});
        ComponentType cType = comp.getType();
        if (cType == ComponentType::VOLTAGE_SOURCE ||
            cType == ComponentType::CURRENT_SOURCE ||
            cType == ComponentType::PWM_CONTROLLER ||
            cType == ComponentType::DIGITAL_IC ||
            cType == ComponentType::FINFET ||
            cType == ComponentType::RIBBONFET ||
            cType == ComponentType::GAA_FET) {
            breakpointComps.push_back(&comp);
        }
        if (cType == ComponentType::BJT && comp.getNodes().size() >= 3) {
            bjtComps.push_back({&comp, extraIdx});
        }
    });

    auto calculateVbicCurrents = [&](const std::vector<double>& targetedState, double simTime, double simDt, int stepOrder,
                                     double& ib, double& ic, double& ie) {
        ib = 0.0;
        ic = 0.0;
        ie = 0.0;
        if (bjtComps.empty()) return; // Langsung keluar jika tidak ada BJT

        SimulationContext simCtx = netlist.makeSimulationContext(targetedState, simDt, stepOrder, simTime);
        for (const auto& entry : bjtComps) {
            ic = entry.first->calculateCurrent(simCtx, entry.second);
            if (const auto* bjt = dynamic_cast<const VbicBjtAdvanced*>(entry.first)) {
                ib = bjt->calculateBaseCurrent(simCtx);
            }
            ie = -(ic + ib);
        }
    };

    std::vector<std::pair<VoltageSource*, double>> savedDcValues;
    size_t acceptedSteps = 0;
    size_t rejectedSteps = 0;
    try {
        // --- PHASE 0: INITIAL OPERATING POINT STATE ---
        // Clear any leftover node voltages or BSIM-CMG states from prior .DC / .AC analyses
        std::fill(state_V.begin(), state_V.end(), 0.0);
        std::fill(hist_V.begin(), hist_V.end(), 0.0);
        std::fill(mid_V.begin(), mid_V.end(), 0.0);
        netlist.inspectComponents([&options, &savedDcValues](Component& comp, MnaIndex) {
            comp.resetState();
            if (auto* vSrc = dynamic_cast<VoltageSource*>(&comp)) {
                const SourceType sType = vSrc->getSourceType();
                if (sType != SourceType::DC && sType != SourceType::AC) {
                    savedDcValues.push_back({vSrc, vSrc->getValue()});
                    vSrc->setValue(vSrc->evaluateVoltageAtTime(options.startTime, true));
                }
            }
        });

        ctx.historicStepV = &hist_V;
        ctx.midpointStepV = &mid_V;
        ctx.currentIterV  = &state_V;

        if (!options.useInitialConditions) {
            ctx.orderStep = 0;
            ctx.time = t;
            ctx.dt = 0.0;
            if (!netlist.runNewtonRaphson(ctx, 250, options.relTol, options.absTol)) {
                // Fallback: Delegate to DCCircuit's damped source-stepping / GMIN-stepping solver
                DCCircuit dcInitSolver(netlist);
                dcInitSolver.runOperatingPointAnalysis();

                ctx.orderStep = 0;
                ctx.time = t;
                ctx.dt = 0.0;
                if (!netlist.runNewtonRaphson(ctx, 250, std::max(options.relTol, 1e-2), std::max(options.absTol, 1e-4))) {
                    throw std::runtime_error("DC operating point convergence failed.");
                }
            }
        } else {
            // Skip static DC operating point solve for oscillatory/feedback digital meshes
            std::cout << "[INFO]: UIC active - bypassing static DC operating point; starting from zero initial state.\n";
            if (netlist.isUsingKluBackend()) {
                // Start at 50 fs so behavioral gates jumping 0V -> 1.8V at t=0+ don't shock BSIM-CMG OSDI
                dt = std::min(dt, 50.0e-15);
            }
        }

        hist_V = state_V;
        mid_V = state_V;
        netlist.inspectComponents([&](Component& comp, MnaIndex extraIdx) {
            ctx.assignedExtraIdx = extraIdx;
            comp.updateHistory(ctx);
        });

        if (hasMeasureDirectives) {
            measTimePoints.push_back(t);
            measStateHistory.push_back(state_V);
        }

        double i_b = 0.0, i_c = 0.0, i_e = 0.0;
        calculateVbicCurrents(state_V, t, 0.0, 0, i_b, i_c, i_e);
        double initialFillVelocity = 0.0;

        std::cout << std::left << std::setw(14) << (t * timeDispMult);
        pulseCsv << t;
        for (const auto& pair : monitorPairs) {
            double vDiff = getSafeVoltage(state_V, pair.first) - getSafeVoltage(state_V, pair.second);
            std::cout << std::setw(28) << vDiff;
            pulseCsv << "," << vDiff;
        }
        std::cout << std::setw(16) << i_b
                  << std::setw(16) << i_c
                  << std::setw(16) << i_e
                  << std::setw(20) << initialFillVelocity << "\n";
        pulseCsv << "," << i_b << "," << i_c << "," << i_e << "," << initialFillVelocity << "\n";

        // Cap maxDt to at least 20 samples per period for active SIN/SFFM/AM carriers
        double effectiveMaxDt = options.maxDt;
        netlist.inspectComponents([&](const Component& comp, MnaIndex) {
            if (const auto* vSrc = dynamic_cast<const VoltageSource*>(&comp)) {
                const SourceType sType = vSrc->getSourceType();
                double carrierFreq = 0.0;
                if (sType == SourceType::SIN)       carrierFreq = vSrc->getSinParameters().freq;
                else if (sType == SourceType::SFFM) carrierFreq = vSrc->getSffmParameters().fc;
                else if (sType == SourceType::AM)   carrierFreq = vSrc->getAmParameters().fc;

                if (carrierFreq > 0.0) {
                    effectiveMaxDt = std::min(effectiveMaxDt, 1.0 / (20.0 * carrierFreq));
                }
            }
        });
        effectiveMaxDt = std::max(effectiveMaxDt, options.minDt);
        dt = std::min(dt, effectiveMaxDt);

        // --- TIME INTEGRATION TRANSITION TIMELINE LOOP ---
        constexpr double TIME_SLACK = 1e-18;

        // Pre-alokasi buffer rollback SATU KALI di luar loop
        std::vector<double> backupState     = state_V;
        std::vector<double> backupMid       = mid_V;
        std::vector<double> backupHistoricV = hist_V;

        const bool isLargeMesh   = netlist.isUsingKluBackend();
        const double extrapRatio = (1.0 - gamma) / gamma;

        while (t < (stopT - TIME_SLACK)) {
            // 1. Cek breakpoint hanya pada sumber sinyal aktif
            double nextTarget = stopT;
            for (const Component* comp : breakpointComps) {
                double bp = comp->getNextBreakpoint(t + TIME_SLACK);
                if (bp > t + TIME_SLACK) {
                    nextTarget = std::min(nextTarget, bp);
                }
            }

            // Fix 2: Preserve pre-breakpoint dt so landing on a corner doesn't choke future steps
            double preBreakpointDt = dt;
            bool clippedToBreakpoint = false;

            if (t + dt >= nextTarget - TIME_SLACK) {
                double distToTarget = nextTarget - t;
                if (distToTarget > TIME_SLACK) {
                    dt = std::min(stopT - t, distToTarget);
                    clippedToBreakpoint = true;
                }
            }

            backupState     = state_V;
            backupMid       = mid_V;
            backupHistoricV = hist_V;

            double vOutOld = 0.0;
            if (!monitorPairs.empty()) {
                vOutOld = getSafeVoltage(state_V, monitorPairs.back().first) -
                          getSafeVoltage(state_V, monitorPairs.back().second);
            }

            for (auto& entry : allComps) {
                entry.comp->saveCheckpoint();
            }

            const bool isUicStartup = (isLargeMesh && options.useInitialConditions && acceptedSteps < 5);
            const double effectiveFloor = isUicStartup
                ? std::min(options.minDt, 1.0e-17)
                : options.minDt;
            // 3. Naikkan batas iterasi KLU menjadi 80 agar tidak gagal konvergen saat switching
            const int stepMaxIter = isUicStartup
                ? std::max(options.maxIterations, 120)
                : (isLargeMesh ? std::max(options.maxIterations, 80) : std::min(options.maxIterations, 45));
            const double stepRelTol = isUicStartup
                ? std::max(options.relTol, 5e-3)
                : options.relTol;
            const double stepAbsTol = isUicStartup
                ? std::max(options.absTol, 5e-4)
                : options.absTol;

            // Fix 1b: Clean rollback helper using startup-aware floor
            auto rejectAndShrinkStep = [&](const char* failureReason) {
                if (dt <= effectiveFloor * (1.0 + 1e-9)) {
                    throw std::runtime_error(failureReason);
                }
                ++rejectedSteps;
                dt = std::max(dt * (isUicStartup ? 0.25 : 0.5), effectiveFloor);
                state_V = backupState;
                hist_V  = backupHistoricV;
                mid_V   = backupHistoricV;
                for (auto& entry : allComps) {
                    entry.comp->restoreCheckpoint();
                }
            };

            // PHASE 1: TRAPEZOIDAL SUB-STEP (t -> t + gamma * dt)
            ctx.time = t + gamma * dt;
            ctx.dt = dt;
            ctx.orderStep = 1;
            ctx.historicStepV = &hist_V;
            ctx.midpointStepV = nullptr;
            ctx.currentIterV  = &state_V;

            if (!netlist.runNewtonRaphson(ctx, stepMaxIter, stepRelTol, stepAbsTol)) {
                rejectAndShrinkStep("Pulse transient hit minDt floor during TR substep.");
                continue;
            }

            mid_V = state_V;
            for (auto& entry : allComps) {
                ctx.assignedExtraIdx = entry.extraIdx;
                entry.comp->updateHistory(ctx);
            }

            // PHASE 2: BDF2 STEP BOUNDARY (t + gamma * dt -> t + dt)
            if (isUicStartup) {
                state_V = mid_V;
            } else {
                for (size_t i = 0; i < state_V.size(); ++i) {
                    state_V[i] = mid_V[i] + extrapRatio * (mid_V[i] - hist_V[i]);
                }
            }

            ctx.time = t + dt;
            ctx.dt = dt;
            ctx.orderStep = 2;
            ctx.midpointStepV = &mid_V;
            ctx.historicStepV = &hist_V;
            ctx.currentIterV  = &state_V;

            if (!netlist.runNewtonRaphson(ctx, stepMaxIter, stepRelTol, stepAbsTol)) {
                rejectAndShrinkStep("Pulse transient hit minDt floor during BDF2 step.");
                continue;
            }

            // LTE Validation Pass
            bool bypassInitialUicLte = isLargeMesh
                ? (options.useInitialConditions && acceptedSteps < 5)
                : (options.useInitialConditions && acceptedSteps == 0);

            double error = 0.0;
            if (!bypassInitialUicLte) {
                double lteRelTol = isLargeMesh ? std::max(options.relTol, 1e-2) : options.relTol;
                double lteAbsTol = isLargeMesh ? std::max(options.absTol, 5e-4) : options.absTol;
                error = netlist.estimateLocalTruncationError(dt, gamma, lteRelTol, lteAbsTol);
                if (error > 1.0) {
                    // Accept step with warning if dt has reached minDt after NR already converged
                    if (dt <= options.minDt * (1.0 + 1e-9)) {
                        // On large KLU meshes, set error = 0.45 so dt recovers upward (~1.17x) instead of pinning at minDt
                        error = isLargeMesh ? 0.45 : 1.0;
                    } else {
                        rejectAndShrinkStep("Pulse transient hit minDt floor due to LTE violation.");
                        continue;
                    }
                }
            }

            // Step Accepted: Commit history updates
            for (auto& entry : allComps) {
                ctx.assignedExtraIdx = entry.extraIdx;
                entry.comp->updateHistory(ctx);
            }
            hist_V = state_V;

            double vOutNew = 0.0;
            if (!monitorPairs.empty()) {
                vOutNew = getSafeVoltage(state_V, monitorPairs.back().first) -
                          getSafeVoltage(state_V, monitorPairs.back().second);
            }
            double fillVelocity = (dt > 0.0) ? (((vOutNew - vOutOld) / dt) * slewDispMult) : 0.0;

            t += dt;
            ctx.time = t;
            ++acceptedSteps;
            if (hasMeasureDirectives) {
                measTimePoints.push_back(t);
                measStateHistory.push_back(state_V);
            }
            calculateVbicCurrents(state_V, t, dt, 2, i_b, i_c, i_e);
            bool printToConsole = (acceptedSteps % 25 == 0) || (t >= (stopT - TIME_SLACK));
            if (printToConsole) {
                std::cout << std::left << std::setw(14) << (t * timeDispMult);
            }

            pulseCsv << t;
            for (const auto& pair : monitorPairs) {
                double vDiff = getSafeVoltage(state_V, pair.first) - getSafeVoltage(state_V, pair.second);
                if (printToConsole) {
                    std::cout << std::setw(28) << vDiff;
                }
                pulseCsv << "," << vDiff;
            }
            if (printToConsole) {
                std::cout << std::setw(16) << i_b
                          << std::setw(16) << i_c
                          << std::setw(16) << i_e
                          << std::setw(20) << fillVelocity << "\n";
            }
            pulseCsv << "," << i_b << "," << i_c << "," << i_e << "," << fillVelocity << "\n";

            // Fix 2 (continued): Restore pre-breakpoint dt scale after hitting a corner cleanly
            double baseNextDt = clippedToBreakpoint ? std::max(dt, 0.5 * preBreakpointDt) : dt;

            if (error > 0.0) {
                double safeFactor = 0.9 * std::pow(1.0 / error, 1.0 / 3.0);
                safeFactor = std::max(0.3, std::min(2.0, safeFactor));
                dt = std::min(effectiveMaxDt, std::max(options.minDt, baseNextDt * safeFactor));
            } else {
                dt = std::min(effectiveMaxDt, std::max(options.minDt, baseNextDt * 2.0));
            }
        }

    } catch (const std::exception& e) {
        std::cerr << "\n[FATAL] Pulse Transient Matrix Sweep Loop Aborted: " << e.what() << std::endl;
    }

    // Restore original DC values so subsequent .OP / .DC / .AC analyses remain intact
    for (auto& kv : savedDcValues) {
        kv.first->setValue(kv.second);
    }

    // Restore original cout stream formatting flags and precision
    std::cout.flags(savedFlags);
    std::cout.precision(savedPrec);

    if (!netlist.getMeasureDirectives().empty() && measTimePoints.size() >= 2) {
        auto tranMeas = MeasureEvaluator::evaluateTransientMeasures(netlist, measTimePoints, measStateHistory);
        if (!tranMeas.empty()) {
            std::cout << std::string(columnsWidth + 1, '-') << "\n"
                      << "                        .MEASURE TRAN RESULTS (PULSE)                             \n"
                      << std::string(columnsWidth + 1, '-') << "\n";
            for (const auto& r : tranMeas) {
                std::cout << "  " << r.summary << (r.passed ? (" [" + r.unit + "]") : "") << "\n";
            }
            netlist.setMeasureResults(std::move(tranMeas));
        }
    }
    std::cerr << "[TRAN Stats] N=" << netlist.getTotalSystemSize()
              << " | Accepted=" << acceptedSteps
              << " | Rejected=" << rejectedSteps << "\n";
    std::cout << "=" << std::string(columnsWidth, '=') << "\n" << std::endl;
}


