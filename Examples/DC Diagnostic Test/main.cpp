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
#include <algorithm>

// Helper to inspect and print the full shape of Matrix G and Vector B
void dumpMnaSystem(Netlist& netlist, const std::string& testName) {
    int size = netlist.getTotalSystemSize();
    std::cout << "\n========================================\n";
    std::cout << " MNA SYSTEM DUMP: " << testName << "\n";
    std::cout << "========================================\n";
    std::cout << "Matrix Size: " << size << "x" << size << "\n\n";

    std::vector<std::vector<double>> denseG(size, std::vector<double>(size, 0.0));

    auto& G = netlist.getGMatrix();
    auto& B = netlist.getBVector();

    for (int r = 0; r < G.numRows; ++r) {
        for (int p = G.rowPointers[r]; p < G.rowPointers[r + 1]; ++p) {
            int c = G.colIndices[p];
            denseG[r][c] = G.values[p];
        }
    }

    std::cout << "--- Conductance Matrix G ---\n";
    for (int r = 0; r < size; ++r) {
        std::cout << "[ ";
        for (int c = 0; c < size; ++c) {
            std::cout << std::setw(9) << std::fixed << std::setprecision(4) << denseG[r][c] << " ";
        }
        std::cout << "]\n";
    }

    std::cout << "\n--- Source Vector B ---\n";
    for (int r = 0; r < size; ++r) {
        std::cout << "[ " << std::setw(9) << std::fixed << std::setprecision(4) << B[r] << " ]\n";
    }
    std::cout << "========================================\n";
}

int main() {
    std::cout << "==================================================\n";
    std::cout << "       SPICE ENGINE MNA PIPELINE VALIDATION SUITE \n";
    std::cout << "==================================================\n";

    // ------------------------------------------------------------------------
    // VERIFICATION 1 & 2: LINEAR MNA AND VECTOR B ALIGNMENT
    // Circuit Topology: V1 (10V) Node 1 to 0; R1 (2 Ohms) Node 1 to 2; R2 (4 Ohms) Node 2 to 0.
    // Expected Node 2 Math: 10V * (4 / (2+4)) = 6.6667V
    // ------------------------------------------------------------------------
    {
        std::cout << "\n[TEST 1 & 2] Verifying Structural Stamps and Vector B Scaling...\n";
        Netlist netlist;

        netlist.addComponent(std::make_shared<VoltageSource>("V1", std::vector<NetNode>{{1}, {0}}, 10.0));
        netlist.addComponent(std::make_shared<Resistor>("R1", std::vector<NetNode>{{1}, {2}}, 2.0));
        netlist.addComponent(std::make_shared<Resistor>("R2", std::vector<NetNode>{{2}, {0}}, 4.0));

        netlist.buildSparsityPattern();

        MnaMatrixContext ctx{ netlist.getGMatrix(), netlist.getBVector() };
        ctx.orderStep = 0;
        ctx.time = 0.0;
        ctx.dt = 0.0;
        ctx.currentIterV = &netlist.getStateV();

        netlist.inspectComponents([&ctx](Component& comp, MnaIndex extraIdx) {
            (void)extraIdx;
            comp.stamp(ctx);
        });

        dumpMnaSystem(netlist, "Linear DC Netlist (V1=10V, R1=2, R2=4)");
    }

    // ------------------------------------------------------------------------
    // VERIFICATION 3: NON-LINEAR DC OPERATING POINT CONVERGENCE
    // Circuit Topology: V1 (5V) Node 1 to 0; Diode D1 Node 1 to 2; R1 (100 Ohms) Node 2 to 0.
    // ------------------------------------------------------------------------
    {
        std::cout << "\n[TEST 3] Running Non-linear DC Convergence Test (Jacobian derivative math)...\n";
        Netlist netlist;

        netlist.addComponent(std::make_shared<VoltageSource>("V1", std::vector<NetNode>{{1}, {0}}, 5.0));
        netlist.addComponent(std::make_shared<Diode>("D1", std::vector<NetNode>{{1}, {2}}));
        netlist.addComponent(std::make_shared<Resistor>("R1", std::vector<NetNode>{{2}, {0}}, 100.0));

        DCCircuit dcSolver(netlist);
        std::cout << "Executing Newton-Raphson loop over non-linear Shockley parameters:\n";
        dcSolver.runOperatingPointAnalysis();
    }

    // ------------------------------------------------------------------------
    // VERIFICATION 4: TRANSIENT STEPS & COMPANION HISTORY PRESERVATION
    // Circuit Topology: V1 (10V -> 0V Step) Node 1 to 0; R1 (1k) Node 1 to 2; C1 (1uF) Node 2 to 0.
    // ------------------------------------------------------------------------
    {
        std::cout << "\n[TEST 4] Simulating RC Energy Decay/Growth Step (TR/BDF2 Companion Integration)...\n";
        Netlist netlist;

        netlist.addComponent(std::make_shared<VoltageSource>("V1", std::vector<NetNode>{{1}, {0}}, 10.0));
        netlist.addComponent(std::make_shared<Resistor>("R1", std::vector<NetNode>{{1}, {2}}, 1000.0));
        netlist.addComponent(std::make_shared<Capacitor>("C1", std::vector<NetNode>{{2}, {0}}, 1e-6));

        // 1. Solve initial DC operating point properly (Capacitor is open circuit -> V(2) = 10.0V)
        DCCircuit dcSolver(netlist);
        dcSolver.solveMna();

        // 2. Copy converged DC state into historicV and bind BOTH pointers BEFORE updateHistory()
        netlist.getHistoricV() = netlist.getStateV();

        MnaMatrixContext ctx{ netlist.getGMatrix(), netlist.getBVector() };
        ctx.orderStep = 0;
        ctx.currentIterV = &netlist.getStateV();
        ctx.historicStepV = &netlist.getHistoricV();

        netlist.inspectComponents([&ctx](Component& comp, MnaIndex) {
            comp.updateHistory(ctx);
        });

        std::cout << "\nInitial Operating Point complete. node 2 = "
                  << netlist.getStateV()[1] << " V (Expected: 10V full charge if constant DC)\n";

        // 3. Step input V1 from 10V to 0V to observe RC discharge companion stamp
        netlist.inspectComponents([](Component& comp, MnaIndex extraIdx) {
            (void)extraIdx;
            if (comp.getName() == "V1") comp.setValue(0.0);
        });

        // 4. Trigger Trapezoidal midpoint substep (orderStep = 1, dt = 1 ms)
        ctx.orderStep = 1;
        ctx.dt = 1e-3;

        netlist.getGMatrix().zero();
        std::fill(netlist.getBVector().begin(), netlist.getBVector().end(), 0.0);
        netlist.inspectComponents([&ctx](Component& comp, MnaIndex extraIdx) {
            (void)extraIdx;
            comp.stamp(ctx);
        });

        dumpMnaSystem(netlist, "RC Network TR Substep 1 (Discharge Decay Companion Setup)");
    }


    return 0;
}
