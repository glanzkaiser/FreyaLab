// main_iscas_klu_scaling.cpp
// Benchmark 1: ISCAS'85 / Large-Scale VLSI Inverter-Mesh KLU Sparse Solver Scaling
// Approach 1: End-to-End 14nm FinFET VLSI Mesh SPICE Scaling (CSR-LU -> KLU Crossover)
#include "freyalab/SimulationWorkspace.h"
#include "freyalab/KLU.h"
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

static std::string generateVlsiMeshDeck(int numStages, int widthPerStage) {
    std::ostringstream ss;
    ss << "* ISCAS-Style Multi-Stage 14nm FinFET VLSI Logic Mesh ("
       << (numStages * widthPerStage) << " Gates)\n";
    ss << ".TEMP 27\n";
    ss << "VDD vdd 0 DC 0.80\n";
    ss << "VIN in_0_0 0 PULSE(0 0.80 50p 10p 10p 400p 800p)\n\n";
    ss << ".SUBCKT INV14 vdd in out\n";
    ss << "MP out in vdd vdd PFINFET L=14n NFIN=3\n";
    ss << "MN out in 0   0   NFINFET L=14n NFIN=2\n";
    ss << "CL out 0 2f\n";
    ss << ".ENDS\n\n";

    for (int w = 1; w < widthPerStage; ++w) {
        ss << "R_IN_" << w << " in_0_0 in_0_" << w << " 5.0\n";
    }

    for (int s = 0; s < numStages; ++s) {
        for (int w = 0; w < widthPerStage; ++w) {
            std::string inNode  = "in_" + std::to_string(s) + "_" + std::to_string(w);
            std::string outNode = (s + 1 == numStages && w == 0)
                                    ? "out_final"
                                    : "in_" + std::to_string(s + 1) + "_" + std::to_string(w);
            ss << "X_" << s << "_" << w << " vdd " << inNode << " " << outNode << " INV14\n";
        }
    }

    // Odd stages invert input (FALL=1); even stages preserve input polarity (RISE=1)
    std::string targetEdge = (numStages % 2 == 1) ? "FALL=1" : "RISE=1";
    ss << "\n.TRAN 10p 600p\n";
    ss << ".MEASURE TRAN tpd_mesh TRIG V(in_0_0) VAL=0.40 RISE=1 TARG V(out_final) VAL=0.40 "
       << targetEdge << "\n";
    ss << ".END\n";
    return ss.str();
}

int main() {
    std::cout << "================================================================================\n";
    std::cout << "  Approach 1: End-to-End 14nm FinFET SPICE VLSI Mesh Scaling (CSR-LU vs. KLU)\n";
    std::cout << "================================================================================\n";

    std::ofstream csv("approach1_spice_klu_scaling.csv");
    csv << "Gates,MnaNodes,Backend,ParseMs,TransientMs,TotalMs,DelayPs\n";

    std::cout << std::left
              << std::setw(10) << "Gates"
              << std::setw(12) << "MNA Size"
              << std::setw(26) << "Active Solver Backend"
              << std::right
              << std::setw(12) << "Parse(ms)"
              << std::setw(14) << "Solve(ms)"
              << std::setw(14) << "Delay(ps)" << "\n";
    std::cout << std::string(88, '-') << "\n";

    // Sweep from 16 gates (~150 MNA rows -> CSR-LU) to 600 gates (~5,442 MNA rows -> KLU)
    const std::vector<std::pair<int, int>> sweepConfigs = {
        {4, 4},    // 16 gates  (~150 MNA rows   -> Gilbert-Peierls CSR-LU)
        {6, 5},    // 30 gates  (~276 MNA rows   -> Gilbert-Peierls CSR-LU)
        {8, 10},   // 80 gates  (~733 MNA rows   -> BTF + AMD KLU)
        {16, 15},  // 240 gates (~2,182 MNA rows -> BTF + AMD KLU)
        {24, 25}   // 600 gates (~5,442 MNA rows -> BTF + AMD KLU)
    };

    for (const auto& [stages, width] : sweepConfigs) {
        std::string deckPath = "temp_iscas_mesh.cir";
        {
            std::ofstream f(deckPath);
            f << generateVlsiMeshDeck(stages, width);
        }

        SimulationWorkspace ws;
        std::string err;

        // Silence verbose per-timestep console output so Solve(ms) measures pure solver speed
        std::streambuf* origCout = std::cout.rdbuf(nullptr);

        auto t0 = std::chrono::high_resolution_clock::now();
        bool loaded = ws.loadNetlistFromFile(deckPath, err);
        auto t1 = std::chrono::high_resolution_clock::now();
        if (loaded) {
            ws.executeBatchDirectives();
        }
        auto t2 = std::chrono::high_resolution_clock::now();

        std::cout.rdbuf(origCout);

        if (!loaded) {
            std::cerr << "Error: " << err << "\n";
            return 1;
        }

        double parseMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
        double solveMs = std::chrono::duration<double, std::milli>(t2 - t1).count();
        auto nl = ws.getNetlist();
        int mnaSize = nl->getTotalSystemSize();
        std::string backend = nl->isUsingKluBackend() ? "BTF + AMD KLU" : "Gilbert-Peierls CSR-LU";

        double delayPs = 0.0;
        for (const auto& m : nl->getMeasureResults()) {
            if (m.measureName == "tpd_mesh" && m.passed) delayPs = m.value * 1e12;
        }

        std::cout << std::fixed << std::setprecision(2)
                  << std::left  << std::setw(10) << (stages * width)
                  << std::setw(12) << mnaSize
                  << std::setw(26) << backend
                  << std::right << std::setw(12) << parseMs
                  << std::setw(14) << solveMs
                  << std::setw(14) << delayPs << "\n";

        csv << (stages * width) << "," << mnaSize << ",\"" << backend << "\","
            << parseMs << "," << solveMs << "," << (parseMs + solveMs) << "," << delayPs << "\n";
    }

    std::cout << std::string(88, '=') << "\n";
    std::cout << "Saved Approach 1 scaling dataset to: approach1_spice_klu_scaling.csv\n";
    return 0;
}
