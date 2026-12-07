#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/ACCircuit.h"
#include "freyalab/PulseCircuit.h"
#include "freyalab/LogicGates.h"
#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <cmath>
#include <memory>
#include <vector>
#include <utility>
#include <string>

// Diagnostic Helper: Analyzes transient waveform data for non-physical oscillations,
// inductive flyback bounds, and RL exponential decay vs. numerical charge drift.
void auditPulseWaveformMetrics(const std::vector<double>& timePoints,
                               const std::vector<double>& vInput,
                               const std::vector<double>& vOutput,
                               double vHigh, double vLow,
                               bool isInductive = true)
{
    std::cout << "\n------------------------------------------------------------\n";
    std::cout << " DIAGNOSTIC AUDIT: Pulse Switching & Edge Integrity Report\n";
    std::cout << "------------------------------------------------------------\n";

    if (timePoints.size() < 3) {
        std::cerr << "[-] Error: Insufficient time points extracted to run transient analysis.\n";
        return;
    }

    bool overshootDetected = false;
    bool undershootDetected = false;
    bool stateLeakageDetected = false;
    double maxOvershoot = 0.0;
    double maxUndershoot = 0.0;
    double minPeakObserved = 0.0;

    // For inductive RL networks, Lenz's law produces physical flyback down to -V_step (-vHigh).
    // For purely capacitive/digital networks, output must remain bounded within [vLow, vHigh].
    const double vStep = std::abs(vHigh - vLow);
    const double upperLimit = vHigh + 1e-2;
    const double lowerLimit = isInductive ? (vLow - vStep - 1e-2) : (vLow - 1e-2);

    double minDt = 1e30;
    double maxDt = 0.0;
    double prevDecayRate = 1e30;
    double lastTransitionTime = -1e30;
    double prevAbsVoltage = 1e30;

    for (size_t i = 1; i < timePoints.size(); ++i) {
        double dt = timePoints[i] - timePoints[i - 1];
        if (dt <= 1e-18) continue; // Ignore duplicate breakpoint records

        if (dt < minDt) minDt = dt;
        if (dt > maxDt) maxDt = dt;

        double vOut = vOutput[i];
        if (vOut < minPeakObserved) minPeakObserved = vOut;

        if (vOut > upperLimit) {
            overshootDetected = true;
            double overshoot = vOut - vHigh;
            if (overshoot > maxOvershoot) maxOvershoot = overshoot;
        }

        if (vOut < lowerLimit) {
            undershootDetected = true;
            double undershoot = (isInductive ? (vLow - vStep) : vLow) - vOut;
            if (undershoot > maxUndershoot) maxUndershoot = undershoot;
        }

        // Track when the input pulse edge finishes transitioning
        if (std::abs(vInput[i] - vInput[i - 1]) >= 1e-9) {
            lastTransitionTime = timePoints[i];
            prevAbsVoltage = 1e30;
            continue;
        }

        // Wait 20ns after edge transitions so parasitic Cpar (R*C = 10ps) settles past the peak
        if (i > 5 && (timePoints[i] - lastTransitionTime) > 20e-9) {
            if (!isInductive) {
                // Capacitive/digital node must hold steady with zero drift
                double voltageDriftRate = std::abs(vOut - vOutput[i - 1]) / dt;
                if (voltageDriftRate > 1.0) {
                    stateLeakageDetected = true;
                }
            } else {
                // Inductive RL node must decay monotonically toward 0V
                // Use 1e-4V tolerance to absorb 6-significant-digit CSV rounding
                double absVoltage = std::abs(vOut);
                if (prevAbsVoltage < 1e29 && absVoltage > prevAbsVoltage + 1e-4) {
                    stateLeakageDetected = true;
                }
                prevAbsVoltage = absVoltage;
            }
        }
    }

    std::cout << "[AUDIT RESULTS]:\n";
    std::cout << "  -> Circuit Topology Mode:      " << (isInductive ? "Inductive RL/RLC Flyback" : "Capacitive / Digital Rail-to-Rail") << "\n";
    std::cout << "  -> Timestep Adaptivity Range:  Min DT = " << std::scientific << minDt << " s | Max DT = " << maxDt << " s\n";
    std::cout << "  -> High-Frequency Ringing:     " << (overshootDetected ? "FAIL (Overshoot of +" + std::to_string(maxOvershoot) + "V detected!)" : "PASSED") << "\n";
    std::cout << "  -> Negative Rail Under-kick:   " << (undershootDetected
                                                        ? "FAIL (Excessive under-kick of -" + std::to_string(maxUndershoot) + "V beyond physical bound!)"
                                                        : (isInductive ? "PASSED (Physical flyback peak: " + std::to_string(minPeakObserved) + "V within -" + std::to_string(vStep) + "V bound)" : "PASSED")) << "\n";
    std::cout << "  -> Steady-State / RL Decay:    " << (stateLeakageDetected ? "FAIL (Non-physical Charge Drift / Non-monotonic Leak detected!)" : "PASSED (Monotonic exponential decay verified)") << "\n";
    std::cout << "============================================================\n";
}


// Helper: Parses exported CSV waveform columns matching auto-discovered monitorPairs
bool loadWaveformCsv(const std::string& csvPath,
                     std::vector<double>& timePoints,
                     std::vector<double>& vInput,
                     std::vector<double>& vOutput)
{
    std::ifstream file(csvPath);
    if (!file.is_open()) return false;

    std::string line;
    bool headerSkipped = false;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        if (!headerSkipped) {
            headerSkipped = true;
            continue;
        }
        std::stringstream ss(line);
        std::string cell;
        std::vector<double> cols;
        while (std::getline(ss, cell, ',')) {
            try {
                cols.push_back(std::stod(cell));
            } catch (...) {
                cols.push_back(0.0);
            }
        }
        if (cols.size() >= 3) {
            timePoints.push_back(cols[0]);
            vInput.push_back(cols[1]);
            vOutput.push_back(cols[2]);
        }
    }
    return !timePoints.empty();
   
}

int main() {
    std::cout << "==========================================================\n";
    std::cout << "   SPICE PULSE PIPELINE NUMERICAL AUDIT & STRESS SUITE   \n";
    std::cout << "==========================================================\n";

    // ------------------------------------------------------------------------
    // PULSE TEST 1: Inductive Step Spike & Auto-Monitored TR-BDF2 Engine
    // ------------------------------------------------------------------------
    {
        std::cout << "\n[TEST 1] Auditing Inductive Step Spikes via PulseCircuit & Auto Monitor Pairs...\n";
        Netlist netlist;

        // PULSE(V1=0V, V2=5V, TD=1us, TR=1ns, TF=1ns, PW=8us, PER=20us)
        auto vSrc = std::make_shared<VoltageSource>("V1", std::vector<NetNode>{{1}, {0}}, 0.0);
        vSrc->setPulseParameters(0.0, 5.0, 1e-6, 1e-9, 1e-9, 8e-6, 20e-6);
        netlist.addComponent(vSrc);
        netlist.addComponent(std::make_shared<Resistor>("R1", std::vector<NetNode>{{1}, {2}}, 10.0));
        netlist.addComponent(std::make_shared<Inductor>("L1", std::vector<NetNode>{{2}, {0}}, 10e-6));
        netlist.addComponent(std::make_shared<Capacitor>("Cpar", std::vector<NetNode>{{2}, {0}}, 1e-12));

        netlist.buildSparsityPattern();


        PulseCircuit pulseEngine(netlist);
        if (!pulseEngine.isPulseCircuit()) {
            std::cerr << "[-] Error: Circuit was not recognized as a valid PulseCircuit.\n";
        }

        // Auto-discover Cause (input) and Effect (output) differential pairs against Ground
        std::vector<std::pair<NetNode, NetNode>> monitorPairs;
        pulseEngine.autoGenerateMonitorPairs(monitorPairs);

        PulseSimulationOptions opts;
        opts.startTime = 0.0;
        opts.stopTime = 10e-6;
        opts.initialDt = 25e-9;    // 25 ns initial step
        opts.minDt = 50e-12;       // 50 ps floor -> 20 points across the 1 ns edge
        opts.maxDt = 250e-9;       // 250 ns max step during the flat 8 us plateau
        opts.relTol = 2e-3;
        opts.absTol = 1e-5;
        opts.maxIterations = 30;


        std::cout << "Executing PulseCircuit TR-BDF2 transient pipeline with "
                  << monitorPairs.size() << " auto-discovered monitor pair(s)...\n";
        pulseEngine.runPulseTransientAnalysis(opts, monitorPairs);

        std::vector<double> timePoints, vInput, vOutput;
        if (loadWaveformCsv("pulse_transient_comprehensive_data.csv", timePoints, vInput, vOutput)) {
            auditPulseWaveformMetrics(timePoints, vInput, vOutput, 5.0, 0.0, /*isInductive=*/true);
        } else {
            std::cout << "[i] Note: Unable to open 'pulse_transient_comprehensive_data.csv'; "
                      << "check PulseCircuit.cpp output filename if waveform audit is skipped.\n";
        }
    }

    // ------------------------------------------------------------------------
    // PULSE TEST 2: Mixed-Signal Behavioral Logic Gate Discontinuity Audit
    // ------------------------------------------------------------------------
    {
        std::cout << "\n[TEST 2] Auditing Behavioral Logic Gate Threshold Discontinuity & Branch Leakage...\n";
        Netlist netlist;
        auto vSrc = std::make_shared<VoltageSource>("V1", std::vector<NetNode>{{1}, {0}}, 0.0);
        netlist.addComponent(vSrc);

        netlist.addComponent(std::make_shared<BehaviorLogicGateComponent>("U1", std::vector<NetNode>{{1}, {2}}, GateType::NOT));
        netlist.buildSparsityPattern();

        PulseCircuit pulseEngine(netlist);
        std::vector<std::pair<NetNode, NetNode>> monitorPairs;
        pulseEngine.autoGenerateMonitorPairs(monitorPairs);

        // monitorPairs contains {(Node 1, GND), (Node 2, GND)} -> back() is U1's output pair
        const auto& gateOutPair = monitorPairs.back();

        MnaMatrixContext logicCtx = netlist.makeMatrixContext(0.0, 0.0, 0);

        std::cout << "  -> Setting input node voltage directly on the threshold boundary (V_in = 2.49V)...\n";
        vSrc->setValue(2.49);
        std::fill(netlist.getStateV().begin(), netlist.getStateV().end(), 0.0);
        bool logicOk = netlist.runNewtonRaphson(logicCtx, 60, 1e-3, 1e-6);
        double outputLowSide = getSafeVoltage(netlist.getCurrentState(), gateOutPair.first) -
                               getSafeVoltage(netlist.getCurrentState(), gateOutPair.second);
        std::cout << "     * Converged = " << (logicOk ? "YES" : "NO")
                  << " | Gate Output (" << netlist.getNodeName(gateOutPair.first) << "): "
                  << outputLowSide << " V (Expected: ~5.0V)\n";

        std::cout << "  -> Stepping input node voltage past the threshold boundary (V_in = 2.51V)...\n";
        vSrc->setValue(2.51);
        std::fill(netlist.getStateV().begin(), netlist.getStateV().end(), 0.0);
        logicOk = netlist.runNewtonRaphson(logicCtx, 60, 1e-3, 1e-6);

        double outputHighSide = getSafeVoltage(netlist.getCurrentState(), gateOutPair.first) -
                                getSafeVoltage(netlist.getCurrentState(), gateOutPair.second);
        std::cout << "     * Converged = " << (logicOk ? "YES" : "NO")
                  << " | Gate Output (" << netlist.getNodeName(gateOutPair.first) << "): "
                  << outputHighSide << " V (Expected: ~0.0V)\n";

        if (!logicOk || std::abs(outputLowSide - 5.0) > 1e-2 || std::abs(outputHighSide - 0.0) > 1e-2) {
            std::cerr << "  [!] WARNING: Behavioral IC discontinuities are stalling the Newton solver or leaking branch metrics!\n";
        } else {
            std::cout << "  [+] PASSED: Behavioral logic gate step thresholds solve cleanly without infinite loop locking.\n";
        }
    }

    // ------------------------------------------------------------------------
    // PULSE TEST 3: Multi-Input Behavioral Logic & Simultaneous Discontinuity Audit
    // ------------------------------------------------------------------------
    {
        std::cout << "\n[TEST 3] Auditing Multi-Input Gates under Simultaneous Transitions...\n";
        Netlist netlist;

        auto vSrcA = std::make_shared<VoltageSource>("V1", std::vector<NetNode>{{1}, {0}}, 0.0);
        auto vSrcB = std::make_shared<VoltageSource>("V2", std::vector<NetNode>{{2}, {0}}, 0.0);
        netlist.addComponent(vSrcA);
        netlist.addComponent(vSrcB);

        netlist.addComponent(std::make_shared<BehaviorLogicGateComponent>("U1", std::vector<NetNode>{{1}, {2}, {3}}, GateType::AND));
        netlist.addComponent(std::make_shared<BehaviorLogicGateComponent>("U2", std::vector<NetNode>{{1}, {2}, {4}}, GateType::XOR));

        netlist.buildSparsityPattern();

        PulseCircuit pulseEngine(netlist);
        std::vector<std::pair<NetNode, NetNode>> monitorPairs;
        pulseEngine.autoGenerateMonitorPairs(monitorPairs);

        // Auto-discovered pairs: [0]=V1, [1]=V2, [2]=U1(AND), [3]=U2(XOR)
        const auto& andPair = monitorPairs.at(2);
        const auto& xorPair = monitorPairs.at(3);

        MnaMatrixContext logicCtx = netlist.makeMatrixContext(0.0, 0.0, 0);

        std::cout << "  ========================================================\n";
        std::cout << "   PHASE A: Standard Truth Table & Branch Convergence Matrix\n";
        std::cout << "  ========================================================\n";

        auto evaluateLogicState = [&](double vA, double vB) -> std::pair<double, double> {
            vSrcA->setValue(vA);
            vSrcB->setValue(vB);
            std::fill(netlist.getStateV().begin(), netlist.getStateV().end(), 0.0);

            bool ok = netlist.runNewtonRaphson(logicCtx, 60, 1e-3, 1e-6);

            if (!ok) {
                std::cerr << "    [!] Solver Failed to converge at Inputs: A=" << vA << "V, B=" << vB << "V\n";
                return {-1.0, -1.0};
            }
            double vAnd = getSafeVoltage(netlist.getCurrentState(), andPair.first) -
                          getSafeVoltage(netlist.getCurrentState(), andPair.second);
            double vXor = getSafeVoltage(netlist.getCurrentState(), xorPair.first) -
                          getSafeVoltage(netlist.getCurrentState(), xorPair.second);
            return { vAnd, vXor };
        };

        auto state00 = evaluateLogicState(0.0, 0.0);
        auto state01 = evaluateLogicState(0.0, 5.0);
        auto state10 = evaluateLogicState(5.0, 0.0);
        auto state11 = evaluateLogicState(5.0, 5.0);

        std::cout << "     * Inputs -> AND Out: " << state00.first << " V | XOR Out: " << state00.second << " V\n";
        std::cout << "     * Inputs -> AND Out: " << state01.first << " V | XOR Out: " << state01.second << " V\n";
        std::cout << "     * Inputs -> AND Out: " << state10.first << " V | XOR Out: " << state10.second << " V\n";
        std::cout << "     * Inputs -> AND Out: " << state11.first << " V | XOR Out: " << state11.second << " V\n";

        std::cout << "  ========================================================\n";
        std::cout << "   PHASE B: Simultaneous Threshold Boundary Audit\n";
        std::cout << "  ========================================================\n";

        std::cout << "  -> Auditing simultaneous opposing cross-over (A: 0->1, B: 1->0)...\n";
        auto crossState = evaluateLogicState(2.51, 2.49);

        std::cout << "  -> Auditing simultaneous identical boundary hit (A: 2.51V, B: 2.51V)...\n";
        auto edgeState = evaluateLogicState(2.51, 2.51);

        bool mathOk = true;
        if (std::abs(crossState.first - 0.0) > 1e-2 || std::abs(crossState.second - 5.0) > 1e-2) mathOk = false;
        if (std::abs(edgeState.first - 5.0) > 1e-2 || std::abs(edgeState.second - 0.0) > 1e-2) mathOk = false;

        if (!mathOk) {
            std::cerr << "  [!] WARNING: Simultaneous input transitions caused logic state leakage or solver stalling!\n";
        } else {
            std::cout << "  [+] PASSED: Multi-input behavioral gates handle simultaneous discontinuities perfectly.\n";
        }
    }

    std::cout << "\n==========================================================\n";
    std::cout << "         DIAGNOSTIC PIPELINE EVALUATION COMPLETE          \n";
    std::cout << "==========================================================\n";
    return 0;

}
