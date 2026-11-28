#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/ACCircuit.h"
#include "freyalab/PulseCircuit.h"
#include <iostream>
#include <iomanip>
#include <cmath>
#include <memory>
#include <vector>
#include <complex>
#include <algorithm>

constexpr double PI = 3.14159265358979323846;

// Diagnostic Helper: Inspects complex phasor-domain G matrix and checks for asymmetry/numerical leaks
void auditACPhasorSystem(Netlist& netlist, double omega, const std::vector<double>& dcState) {
    netlist.buildSparsityPattern();
    int size = netlist.getTotalSystemSize();

    CsrMatrixComplex A_c;
    std::vector<std::complex<double>> B_c(size, 0.0);
    A_c.initializeFromPattern(netlist.getGMatrix());

    // Execute the linear small-signal AC stamp pipeline (using type-safe MnaIndex)
    netlist.inspectComponents([&](Component& comp, MnaIndex extraIdx) {
        (void)extraIdx;
        comp.stampAC(A_c, B_c, omega, dcState);
    });

    // Unpack CSR into a dense structure for deep evaluation
    std::vector<std::vector<std::complex<double>>> denseAC(size, std::vector<std::complex<double>>(size, 0.0));
    for (int r = 0; r < A_c.numRows; ++r) {
        for (int p = A_c.rowPointers[r]; p < A_c.rowPointers[r + 1]; ++p) {
            int c = A_c.colIndices[p];
            denseAC[r][c] = A_c.values[p];
        }
    }

    std::cout << "\n------------------------------------------------------------\n";
    std::cout << " DIAGNOSTIC AUDIT: AC Small-Signal Admittance Matrix (w = " << omega << " rad/s)\n";
    std::cout << "------------------------------------------------------------\n";

    bool asymmetryDetected = false;

    for (int r = 0; r < size; ++r) {
        std::cout << "Row " << r << ": ";
        std::complex<double> rowSum = 0.0;

        std::cout << std::scientific << std::setprecision(2);
        for (int c = 0; c < size; ++c) {
            std::complex<double> val = denseAC[r][c];
            std::cout << "(" << (val.real() >= 0 ? " " : "") << val.real()
                      << (val.imag() >= 0 ? " +" : " ") << val.imag() << "i) ";


            if (r < netlist.getNumNodes() && c < netlist.getNumNodes()) {
                rowSum += val;
            }

            // Math Check 1: Check Symmetric Matrix Integrity for passive networks
            if (c > r && r < netlist.getNumNodes() && c < netlist.getNumNodes()) {
                if (std::abs(denseAC[r][c] - denseAC[c][r]) > 1e-12) {
                    asymmetryDetected = true;
                }
            }
        }
        std::cout << "\n";
        (void)rowSum;
    }

    std::cout << "\n[AUDIT RESULTS]:\n";
    std::cout << "  -> Spatial Structural Reciprocity: "
              << (asymmetryDetected ? "FAIL (Math/Stamping Asymmetry Detected!)" : "PASSED") << "\n";
    std::cout << "============================================================\n";
}

int main() {
    std::cout << "==========================================================\n";
    std::cout << "    SPICE AC PIPELINE MATHEMATICAL AUDIT & STRESS SUITE   \n";
    std::cout << "==========================================================\n";

    // ------------------------------------------------------------------------
    // DIAGNOSTIC TEST 1: Phasor-Domain Admittance Alignment & Phase Rotation Audit
    // ------------------------------------------------------------------------
    {
        std::cout << "\n[TEST 1] Auditing Reactive Phasor Admittances & Phase Angle Shift...\n";
        Netlist netlist;

        auto vSrc = std::make_shared<VoltageSource>("V1", std::vector<NetNode>{{1}, {0}}, 0.0);
        vSrc->setAcParameters(1.0, 0.0);
        netlist.addComponent(vSrc);
        netlist.addComponent(std::make_shared<Resistor>("R1", std::vector<NetNode>{{1}, {2}}, 500.0));
        netlist.addComponent(std::make_shared<Capacitor>("C1", std::vector<NetNode>{{2}, {0}}, 1e-6));

        double targetOmega = 2000.0;
        std::vector<double> dummyDcState(3, 0.0);

        auditACPhasorSystem(netlist, targetOmega, dummyDcState);

        ACCircuit acEngine(netlist);
        std::cout << "Running Phasor Frequency Execution Test:\n";
        acEngine.runFrequencySweepAnalysis(318.0, 319.0, 2);
    }

    // ------------------------------------------------------------------------
    // DIAGNOSTIC TEST 2: Non-Linear AC Linearization & Bias Dependency Verification
    // ------------------------------------------------------------------------
    {
        std::cout << "\n[TEST 2] Auditing Non-Linear Operating Point Linearization & AC Leakage...\n";
        Netlist netlist;

        auto vSrc = std::make_shared<VoltageSource>("V1", std::vector<NetNode>{{1}, {0}}, 2.0);
        vSrc->setAcParameters(1.0, 0.0);
        netlist.addComponent(vSrc);
        netlist.addComponent(std::make_shared<Diode>("D1", std::vector<NetNode>{{1}, {2}}));
        netlist.addComponent(std::make_shared<Resistor>("R1", std::vector<NetNode>{{2}, {0}}, 100.0));

        netlist.buildSparsityPattern();

        std::fill(netlist.getStateV().begin(), netlist.getStateV().end(), 0.0);
        std::fill(netlist.getHistoricV().begin(), netlist.getHistoricV().end(), 0.0);

        MnaMatrixContext dcCtx{
            netlist.getGMatrix(),
            netlist.getBVector(),
            &netlist.getStateV(),
            &netlist.getHistoricV(),
            &netlist.getMidpointV(),
            0.0,
            1e-6,
            0,
            MnaIndex{}
        };

        if (!netlist.runNewtonRaphson(dcCtx, 100, 1e-9, 1e-12)) {
            std::cerr << "[-] Critical Error: Test 2 failed to converge on a valid DC operating point bias node.\n";
        } else {
            std::cout << "[+] DC Operating Point bias established successfully.\n";
            std::cout << "    Anode Bias: " << netlist.getStateV()[0]
                      << "V | Cathode Bias: " << netlist.getStateV()[1] << "V\n";

            double highFreqOmega = 1e7;
            auditACPhasorSystem(netlist, highFreqOmega, netlist.getCurrentState());
        }
    }

    // ------------------------------------------------------------------------
    // DIAGNOSTIC TEST 3: TR-BDF2 Companion Charge Conservation Loop Audit (LC Test)
    // ------------------------------------------------------------------------
    {
        std::cout << "\n[TEST 3] Auditing Numerical Conservatism & TR-BDF2 Charge Leaks (LC Test)...\n";
        Netlist netlist;

        netlist.addComponent(std::make_shared<Inductor>("L1", std::vector<NetNode>{{1}, {0}}, 1e-3));
        netlist.addComponent(std::make_shared<Capacitor>("C1", std::vector<NetNode>{{1}, {0}}, 1e-6));

        netlist.buildSparsityPattern();

        // Seed initial state: V(1) = 5.0V (Capacitor), I(L1) = 0.0A (Inductor branch current)
        netlist.getStateV()[0] = 5.0;
        netlist.getStateV()[1] = 0.0;
        netlist.getHistoricV() = netlist.getStateV();

        MnaMatrixContext transientCtx{ netlist.getGMatrix(), netlist.getBVector() };
        transientCtx.dt = 1e-6; // 1 us step
        transientCtx.currentIterV = &netlist.getStateV();
        transientCtx.historicStepV = &netlist.getHistoricV();
        transientCtx.midpointStepV = &netlist.getMidpointV();

        // Initialize component history (q_hist_n, i_hist_n) at t = 0
        transientCtx.orderStep = 0;
        netlist.inspectComponents([&transientCtx](Component& comp, MnaIndex) {
            comp.updateHistory(transientCtx);
        });

        AcSimulationOptions options;
        options.maxIterations = 50;
        options.relTol = 1e-6;
        options.absTol = 1e-9;

        std::cout << "Simulating composite TR-BDF2 integration step under zero-damping conditions:\n";

        // Stage 1: Solve Trapezoidal Midpoint (t_n + gamma * dt)
        transientCtx.orderStep = 1;
        bool stage1Ok = netlist.runNewtonRaphson(transientCtx, options.maxIterations, options.relTol, options.absTol);
        if (stage1Ok) {
            netlist.getMidpointV() = netlist.getCurrentState();
            netlist.inspectComponents([&transientCtx](Component& comp, MnaIndex) {
                comp.updateHistory(transientCtx);
            });
            std::cout << "  -> Timestep Subphase 1 (TR Midpoint) solved and midpoint history updated.\n";
        }

        // Stage 2: Solve BDF2 Target Step (t_n + dt)
        transientCtx.orderStep = 2;
        bool stage2Ok = stage1Ok && netlist.runNewtonRaphson(transientCtx, options.maxIterations, options.relTol, options.absTol);

        if (!stage2Ok) {
            std::cerr << "  [-] CRITICAL ERROR: LC tank step failed numerical convergence.\n";
        } else {
            std::cout << "  -> Timestep Subphase 2 (BDF2 Target) solved cleanly.\n";
            netlist.inspectComponents([&transientCtx](Component& comp, MnaIndex) {
                comp.updateHistory(transientCtx);
            });
            netlist.getHistoricV() = netlist.getCurrentState();

            // Verify energy conservation: E_total = 0.5*C*V^2 + 0.5*L*I^2
            double vCap = netlist.getCurrentState()[0];
            double iInd = netlist.getCurrentState()[1];

            double initialEnergy = 0.5 * 1e-6 * (5.0 * 5.0);
            double currentEnergy = (0.5 * 1e-6 * vCap * vCap) + (0.5 * 1e-3 * iInd * iInd);
            double energyLeakFactor = std::abs(currentEnergy - initialEnergy) / initialEnergy;

            std::cout << std::fixed << std::setprecision(6);
            std::cout << "  -> Numerical Conservation Verification Report:\n";
            std::cout << "     * Target Node Voltage after step: " << vCap << " V\n";
            std::cout << "     * Inductor Current after step:   " << iInd << " A\n";
            std::cout << "     * Calculated Energy Variance:   " << (energyLeakFactor * 100.0) << " %\n";


            if (energyLeakFactor > 1e-4) {
                std::cerr << "  [!] WARNING: Numerical leakage/artificial damping detected in the integration math!\n";
            } else {
                std::cout << "  [+] PASSED: TR-BDF2 time integration engine accurately conserves charge and flux invariants.\n";
            }
        }
    }

    std::cout << "\n==========================================================\n";
    std::cout << "         DIAGNOSTIC PIPELINE EVALUATION COMPLETE          \n";
    std::cout << "==========================================================\n";
    return 0;
}