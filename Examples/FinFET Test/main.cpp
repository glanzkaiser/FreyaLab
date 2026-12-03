#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/PulseCircuit.h"
#include "freyalab/BSIM.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

struct StageMetrics {
    std::string deviceName;     // Pull-down NMOS instance name (e.g. Mn1, Mn2, ...)
    std::string pullUpName;     // Paired PMOS instance name (e.g. Mp1, Mp2, ...)
    std::string outputNodeName; // Output net name (e.g. out_lp, out_hs, ...)
    std::string architecture;   // FinFET / GAAFET / RibbonFET
    int nfin = 1;
    double weffNm = 0.0;        // Effective multi-fin channel width: NFIN * (2*Hfin + Tfin)
    double loadCapF = 5.0e-15;  // Load capacitance on output node (default 5 fF if not found)
    double dcVout = 0.0;
    double dcCurrent = 0.0;     // Static subthreshold leakage current from DC operating point
    double peakTransientCurrent = 0.0; // Max(|I_charge|, |I_discharge|) during switching
    double tphlPs = 0.0;        // 50% High-to-Low propagation delay (ps)
    double tplhPs = 0.0;        // 50% Low-to-High propagation delay (ps)
    double delay50Ps = 0.0;     // Average 50% propagation delay (t_pHL + t_pLH)/2 (ps)
    double peakPowerUw = 0.0;   // Instantaneous peak switching power VDD * Id_peak (uW)
    double avgTransientPowerUw = 0.0; // Average cycle dynamic switching power (uW)
    double cycleEnergyFj = 0.0; // Total energy drawn from VDD across switching cycle (fJ)
};

// Helper: Extract 50% threshold crossing time via linear interpolation
static double findCrossingTime(const std::vector<double>& times,
                               const std::vector<double>& vals,
                               double threshold,
                               double tStart,
                               bool rising) {
    for (size_t i = 1; i < times.size(); ++i) {
        if (times[i] < tStart) continue;
        double v0 = vals[i - 1];
        double v1 = vals[i];
        if (rising && v0 < threshold && v1 >= threshold) {
            double frac = (threshold - v0) / std::max(v1 - v0, 1e-30);
            return times[i - 1] + frac * (times[i] - times[i - 1]);
        }
        if (!rising && v0 > threshold && v1 <= threshold) {
            double frac = (v0 - threshold) / std::max(v0 - v1, 1e-30);
            return times[i - 1] + frac * (times[i] - times[i - 1]);
        }
    }
    return 0.0;
}

int main(int argc, char* argv[]) {
    const std::string netlistPath = (argc >= 2) ? argv[1] : "netlist.txt";

    try {
        std::cout << "========================================================================================================================\n";
        std::cout << "             FREYALAB MULTI-FIN FET ARCHITECTURAL SPEED-VS.-POWER SCALING BENCHMARK SUITE                               \n";
        std::cout << "========================================================================================================================\n";
        std::cout << "[INFO]: Loading base netlist: " << netlistPath << "\n";

        // ====================================================================
        // STAGE 1: STATIC DC OPERATING POINT ANALYSIS (DCCircuit)
        // Evaluates netlist.txt directly at its static DC bias (e.g. Vdd=0.8V, Vin=0.8V)
        // ====================================================================
        Netlist dcNetlist;
        FileParser dcParser;
        dcParser.parseNetlistFile(netlistPath, dcNetlist);
        dcNetlist.buildSparsityPattern();

        std::cout << "\n[STAGE 1]: Executing Static DC Operating Point Analysis (DCCircuit)...\n";
        DCCircuit dcSolver(dcNetlist);
        dcSolver.runOperatingPointAnalysis();

        // Discover supply voltage Vdd (defaults to 0.8V if not explicitly named Vdd)
        double vddVolts = 0.8;
        dcNetlist.inspectComponents([&](const Component& comp, MnaIndex) {
            if (comp.getType() == ComponentType::VOLTAGE_SOURCE) {
                std::string lname = comp.getName();
                for (char& ch : lname) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
                if (lname.find("vdd") != std::string::npos && comp.getValue() > 0.0) {
                    vddVolts = comp.getValue();
                }
            }
        });

        // Map each output node -> its load capacitance C_load
        std::map<int, double> nodeLoadCapMap;
        dcNetlist.inspectComponents([&](const Component& comp, MnaIndex) {
            if (comp.getType() == ComponentType::CAPACITOR && comp.getNodes().size() >= 2) {
                NetNode n0 = comp.getNodes()[0];
                NetNode n1 = comp.getNodes()[1];
                if (!n0.isGround() && n1.isGround()) nodeLoadCapMap[n0.id] += comp.getValue();
                else if (n0.isGround() && !n1.isGround()) nodeLoadCapMap[n1.id] += comp.getValue();
            }
        });

        // Auto-discover all N-channel & P-channel FinFET/GAAFET/RibbonFET inverter stages
        std::map<int, StageMetrics> stageByOutNode;
        SimulationContext dcSimCtx{ dcNetlist.getCurrentState(), 0.0, 0, 0.0 };

        dcNetlist.inspectComponents([&](const Component& comp, MnaIndex extraIdx) {
            ComponentType cType = comp.getType();
            if (cType != ComponentType::FINFET &&
                cType != ComponentType::GAA_FET &&
                cType != ComponentType::RIBBONFET) {
                return;
            }
            if (comp.getNodes().size() < 3 || comp.getNodes()[0].isGround()) return;

            int outNodeId = comp.getNodes()[0].id;
            std::string outName = dcNetlist.getNodeName(comp.getNodes()[0]);
            if (outName.rfind("Node_", 0) == 0) outName = outName.substr(5);
            for (char& ch : outName) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));

            auto& st = stageByOutNode[outNodeId];
            st.outputNodeName = outName;
            if (nodeLoadCapMap.count(outNodeId)) {
                st.loadCapF = nodeLoadCapMap[outNodeId];
            }

            // Detect NFIN, Weff, and channel polarity
            int nfin = 1;
            double weffMeters = 0.0;
            bool isNChan = true;

            if (const auto* bsim = dynamic_cast<const BsimCmgFet*>(&comp)) {
                nfin       = std::max(1, bsim->getParameters().NFIN);
                weffMeters = bsim->getEffectiveWidth();
                isNChan    = bsim->getParameters().isNChannel;
                st.architecture = (cType == ComponentType::GAA_FET)   ? "GAAFET" :
                                  (cType == ComponentType::RIBBONFET) ? "RibbonFET" : "FinFET";
            }

        double compDcCurrent = std::abs(comp.calculateCurrent(dcSimCtx, extraIdx));
        st.dcCurrent = std::max(st.dcCurrent, compDcCurrent);

        if (isNChan) {
            st.deviceName = comp.getName();
            st.nfin = nfin;
            st.weffNm = (weffMeters > 0.0) ? (weffMeters * 1e9) : (nfin * 67.0);
            if (outNodeId - 1 < static_cast<int>(dcNetlist.getCurrentState().size())) {
                st.dcVout = dcNetlist.getCurrentState()[outNodeId - 1];
            }
        } else {
            st.pullUpName = comp.getName();
            if (st.deviceName.empty()) {
                st.deviceName = comp.getName();
                st.nfin = nfin;
                st.weffNm = (weffMeters > 0.0) ? (weffMeters * 1e9) : (nfin * 67.0);
            }
        }
            
        });

        std::vector<StageMetrics> stages;
        stages.reserve(stageByOutNode.size());
        for (auto& kv : stageByOutNode) {
            stages.push_back(std::move(kv.second));
        }
        // Sort stages in ascending NFIN order so NFIN=1 acts as the 1.00x baseline
        std::sort(stages.begin(), stages.end(), [](const StageMetrics& a, const StageMetrics& b) {
            return a.nfin < b.nfin;
        });

        // ====================================================================
        // STAGE 2: TRANSIENT SWITCHING BENCHMARK (PulseCircuit)
        // Replaces static `Vin in 0 <val>` with a sub-nanosecond PULSE stimulus
        // so all discovered stages experience full Low->High and High->Low edges.
        // ====================================================================
        std::cout << "\n[STAGE 2]: Executing Sub-Nanosecond Multi-Stage Switching Benchmark (PulseCircuit)...\n";

        std::ifstream inFile(netlistPath);
        if (!inFile.is_open()) {
            throw std::runtime_error("Unable to open " + netlistPath);
        }

        const std::string pulseDeckPath = "tmp_finfet_scaling_pulse.sp";
        {
            std::ofstream outFile(pulseDeckPath);
	    std::string line;
	    while (std::getline(inFile, line)) {
		    std::stringstream lss(line);
		    std::string firstTok;
		    if (lss >> firstTok) {
		        for (char& ch : firstTok) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
		        if (firstTok == "vin") {
		            outFile << "Vin in 0 PULSE(0 " << vddVolts << " 20p 15p 15p 150p 400p)\n";
		            continue;
		        }
		    }
	   	    outFile << line << "\n";
	    }

        }

        Netlist tranNetlist;
        FileParser tranParser;
        tranParser.parseNetlistFile(pulseDeckPath, tranNetlist);
        tranNetlist.buildSparsityPattern();

        PulseCircuit pulseSolver(tranNetlist);
        if (!pulseSolver.isPulseCircuit()) {
            throw std::runtime_error("Transient deck lacks active pulse or multi-fin FET switching primitives.");
        }
        std::vector<std::pair<NetNode, NetNode>> monitorPairs;
        pulseSolver.autoGenerateMonitorPairs(monitorPairs);

        PulseSimulationOptions tranOpts;
        tranOpts.startTime     = 0.0;
        tranOpts.stopTime      = 350e-12;      // Covers full Low->High (20p) and High->Low (190p) transitions
        tranOpts.initialDt     = 0.15e-12; // 0.1 ps initial step
        tranOpts.minDt         = 1e-16;   // Allow sub-fs step through the pulse corner
        tranOpts.maxDt         = 0.5e-12; // 0.5 ps max step for crisp 50% crossing interpolation
        tranOpts.maxIterations = 250; // Give BSIM-CMG extra Newton iterations per step
        tranOpts.relTol        = 5e-3;  // Prevent Newton oscillation on sharp C-V curves
        tranOpts.absTol        = 1e-6;

        tranNetlist.inspectComponents([](Component& comp, MnaIndex) {
            comp.resetState();
        });

        pulseSolver.runPulseTransientAnalysis(tranOpts, monitorPairs);

        // ====================================================================
        // STAGE 3: PARSE WAVEFORM CSV & EXTRACT METRICS FOR ALL STAGES
        // ====================================================================
        std::ifstream csvFile("pulse_transient_comprehensive_data.csv");
        if (!csvFile.is_open()) {
            throw std::runtime_error("Missing pulse_transient_comprehensive_data.csv output.");
        }

        std::string headerLine;
        std::getline(csvFile, headerLine);
        std::vector<std::string> headers;
        {
            std::stringstream hss(headerLine);
            std::string tok;
            while (std::getline(hss, tok, ',')) headers.push_back(tok);
        }

        auto findNodeByName = [&](const std::string& targetName) -> NetNode {
            std::string targetLower = targetName;
            for (char& ch : targetLower) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
            if (targetLower == "0" || targetLower == "gnd") return NetNode{0};

            for (int nid = 1; nid <= tranNetlist.getNumNodes(); ++nid) {
                std::string nName = tranNetlist.getNodeName(NetNode{nid});
                if (nName.rfind("Node_", 0) == 0) nName = nName.substr(5);
                for (char& ch : nName) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
                if (nName == targetLower) return NetNode{nid};
            }
            return NetNode{0};
        };

    auto findVoltageCol = [&](int nodeId) -> int {
        std::string fmtBracket = "V(" + std::to_string(nodeId) + ")[V]";
        std::string fmtParen   = "V_" + std::to_string(nodeId) + "(V)";
        for (int i = 0; i < static_cast<int>(headers.size()); ++i) {
            if (headers[i] == fmtBracket || headers[i] == fmtParen) return i;
        }
        return -1;
    };

    NetNode nIn = findNodeByName("in");
    int idxIn = findVoltageCol(nIn.id);

    std::vector<int> stageCsvCol(stages.size(), -1);
    for (size_t s = 0; s < stages.size(); ++s) {
        NetNode nOut = findNodeByName(stages[s].outputNodeName);
        stageCsvCol[s] = findVoltageCol(nOut.id);
    }

    const double timeUnitScale = (!headers.empty() && headers[0].find("(us)") != std::string::npos) ? 1e-6 : 1.0;

    std::vector<double> timeVec;
    std::vector<double> vinVec;
    std::vector<std::vector<double>> stageVoutVecs(stages.size());

    std::string rowLine;
    while (std::getline(csvFile, rowLine)) {
        if (rowLine.empty()) continue;
        std::stringstream rss(rowLine);
        std::string cell;
        std::vector<double> vals;
        while (std::getline(rss, cell, ',')) {
            try { vals.push_back(std::stod(cell)); }
            catch (...) { vals.push_back(0.0); }
        }
        if (idxIn >= 0 && static_cast<int>(vals.size()) > idxIn) {
            timeVec.push_back(vals[0] * timeUnitScale);
            vinVec.push_back(vals[idxIn]);        
                for (size_t s = 0; s < stages.size(); ++s) {
                    int col = stageCsvCol[s];
                    double v = (col >= 0 && col < static_cast<int>(vals.size())) ? vals[col] : 0.0;
                    stageVoutVecs[s].push_back(v);
                }
            }
        }

        const double vHalf = 0.5 * vddVolts;
        const double totalSimWindow = (!timeVec.empty()) ? (timeVec.back() - timeVec.front()) : 200e-12;
        double tInRise = findCrossingTime(timeVec, vinVec, vHalf, 0.0, true);
        double tInFall = findCrossingTime(timeVec, vinVec, vHalf, tInRise + 10e-12, false);

        for (size_t s = 0; s < stages.size(); ++s) {
            auto& st = stages[s];
            const auto& vOut = stageVoutVecs[s];
            double energyJ = 0.0;

            for (size_t i = 1; i < timeVec.size(); ++i) {
                double dt = timeVec[i] - timeVec[i - 1];
                if (dt <= 1e-20) continue;

                // Capacitive current I_cap = C_load * dV/dt (= active transistor Id during switching)
                double iCap = st.loadCapF * (vOut[i] - vOut[i - 1]) / dt;
                st.peakTransientCurrent = std::max(st.peakTransientCurrent, std::abs(iCap));

                if (iCap > 0.0) {
                    double pInst = vddVolts * iCap;
                    st.peakPowerUw = std::max(st.peakPowerUw, pInst * 1e6);
                    energyJ += pInst * dt;
                }
            }

            st.cycleEnergyFj       = energyJ * 1e15;
            st.avgTransientPowerUw = (energyJ / std::max(totalSimWindow, 1e-20)) * 1e6;

            double tOutFall = findCrossingTime(timeVec, vOut, vHalf, tInRise, false);
            double tOutRise = findCrossingTime(timeVec, vOut, vHalf, tInFall, true);

            st.tphlPs    = std::max(0.0, (tOutFall - tInRise) * 1e12);
            st.tplhPs    = std::max(0.0, (tOutRise - tInFall) * 1e12);
            st.delay50Ps = 0.5 * (st.tphlPs + st.tplhPs);
        }

        // ====================================================================
        // STAGE 4: PRINT UNIFIED DYNAMIC SPEED-VS.-POWER TRADE-OFF TABLE
        // ====================================================================
        std::cout << "\n========================================================================================================================\n"
                  << "                     DYNAMIC SPEED-VS.-POWER TRADE-OFF TABLE (DC + PULSE TELEMETRY)                                     \n"
                  << "========================================================================================================================\n"
                  << std::left
                  << std::setw(9)  << "Device"
                  << std::setw(11) << "Out Node"
                  << std::setw(10) << "Arch"
                  << std::setw(6)  << "NFIN"
                  << std::setw(11) << "Weff(nm)"
                  << std::setw(13) << "Id_peak(uA)"
                  << std::setw(11) << "t_pHL(ps)"
                  << std::setw(11) << "t_pLH(ps)"
                  << std::setw(12) << "Delay50(ps)"
                  << std::setw(12) << "Id_DC(nA)"
                  << std::setw(12) << "P_peak(uW)"
                  << std::setw(11) << "P_avg(uW)"
                  << "Speedup\n"
                  << "------------------------------------------------------------------------------------------------------------------------\n";

        double baselineDelay = (!stages.empty() && stages[0].delay50Ps > 0.0) ? stages[0].delay50Ps : 0.0;

        for (const auto& st : stages) {
            double speedup = (baselineDelay > 0.0 && st.delay50Ps > 0.0) ? (baselineDelay / st.delay50Ps) : 1.0;

            std::cout << std::left
                      << std::setw(9)  << st.deviceName
                      << std::setw(11) << st.outputNodeName
                      << std::setw(10) << st.architecture
                      << std::setw(6)  << st.nfin
                      << std::setw(11) << std::fixed << std::setprecision(1) << st.weffNm
                      << std::setw(13) << std::setprecision(2) << (st.peakTransientCurrent * 1e6)
                      << std::setw(11) << std::setprecision(3) << st.tphlPs
                      << std::setw(11) << std::setprecision(3) << st.tplhPs
                      << std::setw(12) << std::setprecision(3) << st.delay50Ps
                      << std::setw(12) << std::setprecision(3) << (st.dcCurrent * 1e9)
                      << std::setw(12) << std::setprecision(2) << st.peakPowerUw
                      << std::setw(11) << std::setprecision(3) << st.avgTransientPowerUw
                      << std::setprecision(2) << speedup << "x\n";
        }
        std::cout << "========================================================================================================================\n";

    if (stages.size() >= 2) {
        const auto& base = stages.front();
        const auto& fast = stages.back();
        double idRatio    = (base.peakTransientCurrent > 0.0) ? (fast.peakTransientCurrent / base.peakTransientCurrent) : 0.0;
        double speedRatio = (fast.delay50Ps > 0.0)            ? (base.delay50Ps / fast.delay50Ps)                       : 0.0;
        double pPeakRatio = (base.peakPowerUw > 0.0)          ? (fast.peakPowerUw / base.peakPowerUw)                   : 0.0;
        double leakRatio  = (base.dcCurrent > 0.0)            ? (fast.dcCurrent / base.dcCurrent)                       : 0.0;


            std::cout << "  SCALING SUMMARY (" << base.deviceName << " [NFIN=" << base.nfin << "] -> "
                      << fast.deviceName << " [NFIN=" << fast.nfin << "]):\n"
                      << "    * Drive Current Scaling (Id_peak) : " << std::fixed << std::setprecision(2) << idRatio << "x\n"
                      << "    * Switching Speed-Up (Delay50)    : " << speedRatio << "x faster\n"
                      << "    * Peak Power Rail Draw (P_peak)   : " << pPeakRatio << "x\n"
                      << "    * Static Subthreshold Leakage     : " << leakRatio << "x\n"
                      << "========================================================================================================================\n\n";
        }

        std::remove(pulseDeckPath.c_str());

    } catch (const std::exception& ex) {
        std::cerr << "\n[FATAL SIMULATION ERROR]: " << ex.what() << "\n";
        return 1;
    }

    return 0;
}

