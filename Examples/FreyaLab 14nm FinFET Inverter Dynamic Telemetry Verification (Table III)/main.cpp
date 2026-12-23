// main_table3.cpp
// Reproduces Table III of the FreyaLab Paper: 14 nm FinFET Inverter Dynamic Telemetry Verification
#include "freyalab/SimulationWorkspace.h"
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

static std::string generateFinfetTelemetryDeck(int nfin) {
    std::ostringstream ss;
    ss << "* 14 nm FinFET Inverter Telemetry (VDD=0.8V, L=14nm, Nfin=" << nfin << ", Cload=5fF)\n";
    ss << ".TEMP 27\n";
    ss << "VDD vdd 0 DC 0.80\n";
    ss << "VIN in  0 PULSE(0 0.80 20p 2p 2p 60p 120p)\n\n";

    // 1-Ohm sense shunts convert current directly to node voltage (1 V = 1 A, < 0.5 mV drop)
    ss << "RVDD   vdd vdd_int 1\n";
    ss << "RSENSE src_n 0     1\n";

    // P-FinFET and N-FinFET devices (L=14n, Nfin = 1 or 4)
    ss << "MP out in vdd_int vdd_int PFINFET L=14n NFIN=" << nfin << "\n";
    ss << "MN out in src_n   0       NFINFET L=14n NFIN=" << nfin << "\n";
    ss << "CL out 0 5f\n\n";

    // 1. Operating Point (.OP) & initial steady state (Vin=0V -> MN is OFF) captures I_off leakage
    ss << ".OP\n";
    // 2. High-resolution transient sweep to capture peak drive current I_on and 50% propagation delay t_pHL
    ss << ".TRAN 0.1p 100p\n";
    ss << ".MEASURE TRAN v_off_shunt AVG V(src_n) FROM=2p TO=15p\n";
    ss << ".MEASURE TRAN i_on_peak   MAX  V(src_n) FROM=15p TO=50p\n";
    ss << ".MEASURE TRAN t_phl       TRIG V(in) VAL=0.40 RISE=1 TARG V(out) VAL=0.40 FALL=1\n";

    ss << ".END\n";
    return ss.str();
}

struct Table3Row {
    std::string label;
    int nfin;
    double ioffNa;
    double ionUa;
    double tphlPs;
    double speedup;
};

int main() {
    std::cout << "====================================================================================\n";
    std::cout << "  FreyaLab Table III Generator: 14 nm FinFET Inverter Dynamic Telemetry Verification\n";
    std::cout << "====================================================================================\n\n";

    const std::vector<std::pair<std::string, int>> configs = {
        {"FreyaLab (Nfin1, Low-Power)",  1},
        {"FreyaLab (Nfin4, High-Speed)", 4}
    };

    std::vector<Table3Row> results;
    double baseTphlPs = 0.0;

    for (const auto& [label, nfin] : configs) {
        const std::string deckPath = "temp_table3.cir";
        {
            std::ofstream f(deckPath);
            f << generateFinfetTelemetryDeck(nfin);
        }

        SimulationWorkspace ws;
        std::string err;

        std::streambuf* origCout = std::cout.rdbuf(nullptr);
        bool ok = ws.loadNetlistFromFile(deckPath, err);
        if (ok) {
            ws.executeBatchDirectives();
        }
        std::cout.rdbuf(origCout);

        if (!ok) {
            std::cerr << "Error running FinFET telemetry deck: " << err << "\n";
            return 1;
        }

        double ioffNa = 0.0;
        double ionUa  = 0.0;
        double tphlPs = 0.0;

        for (const auto& m : ws.getNetlist()->getMeasureResults()) {
            if (!m.passed) {
		std::cerr << "Warning: Measure failed -> " << m.measureName << "\n";
		continue;
	    }
            if (m.measureName == "v_off_shunt") ioffNa = std::abs(m.value) * 1e9; // V(src_n)/1ohm -> nA
            if (m.measureName == "i_on_peak")   ionUa  = std::abs(m.value) * 1e6; // V(src_n)/1ohm -> uA
            if (m.measureName == "t_phl")       tphlPs = m.value * 1e12;          // s -> ps
        }

        if (nfin == 1) baseTphlPs = tphlPs;
        double speedup = (tphlPs > 1e-6) ? (baseTphlPs / tphlPs) : 1.0;

        results.push_back({label, nfin, ioffNa, ionUa, tphlPs, speedup});
    }

    // Print Formatted Table III & Save CSV
    std::ofstream csv("table3_finfet_telemetry.csv");
    csv << "StageSimulator,Nfin,Ioff_nA,Ion_uA,tpHL_ps,Speedup\n";

    std::cout << std::left
              << std::setw(32) << "Stage / Simulator"
              << std::right
              << std::setw(8)  << "Nfin"
              << std::setw(14) << "I_off (nA)"
              << std::setw(14) << "I_on (uA)"
              << std::setw(14) << "t_pHL (ps)"
              << std::setw(12) << "Speedup" << "\n";
    std::cout << std::string(94, '-') << "\n";

    for (const auto& r : results) {
        std::cout << std::fixed
                  << std::left  << std::setw(32) << r.label
                  << std::right << std::setw(8)  << r.nfin
                  << std::setprecision(1) << std::setw(14) << r.ioffNa
                  << std::setprecision(1) << std::setw(14) << r.ionUa
                  << std::setprecision(1) << std::setw(14) << r.tphlPs
                  << std::setprecision(2) << std::setw(11) << r.speedup << "x\n";

        csv << "\"" << r.label << "\"," << r.nfin << "," << r.ioffNa << ","
            << r.ionUa << "," << r.tphlPs << "," << r.speedup << "\n";
    }

    std::cout << std::string(94, '=') << "\n";
    std::cout << "Saved Table III dataset to: table3_finfet_telemetry.csv\n";
    return 0;
}
