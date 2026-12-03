
#include "freyalab/Netlist.h"
#include "freyalab/FileParser.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/PulseCircuit.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

int main(int argc, char* argv[]) {
    const std::string netlistPath = (argc >= 2) ? argv[1] : "gaa_inverter.sp";

    try {
        std::cout << "========================================================================================\n";
        std::cout << "          FREYALAB 2nm GAA NANOSHEET FET (RibbonFET) CMOS INVERTER ANALYSIS             \n";
        std::cout << "========================================================================================\n";
        std::cout << "[INFO]: Parsing SPICE netlist: " << netlistPath << "\n";

        Netlist netlist;
        FileParser parser;
        parser.parseNetlistFile(netlistPath, netlist);
        netlist.buildSparsityPattern();

        // Effective 4-sided nanosheet channel width: Weff = NFIN * 2 * (WSHEET + TFIN)
        constexpr int nfin = 3;
        constexpr double wSheetNm = 25.0;
        constexpr double tFinNm   = 6.0;
        const double weffNm = nfin * 2.0 * (wSheetNm + tFinNm);

        std::cout << "[INFO]: Compiled MNA Size: " << netlist.getTotalSystemSize()
                  << " | Active Nodes: " << netlist.getNumNodes()
                  << " | 4-Sided GAA Weff = " << std::fixed << std::setprecision(1) << weffNm << " nm\n";

        // ====================================================================
        // STAGE 1: INITIAL DC OPERATING POINT (DCCircuit)
        // ====================================================================
        std::cout << "\n[STAGE 1]: Solving Initial DC Operating Point (VIN = 0.0V -> VOUT = 0.8V)...\n";
        DCCircuit dcSolver(netlist);
        dcSolver.runOperatingPointAnalysis();

        // ====================================================================
        // STAGE 2: DC VOLTAGE TRANSFER CHARACTERISTIC SWEEP (.DC VIN 0.0 0.8 0.05)
        // Verifies sharp V_OUT inversion (0.800V -> 0.000V) & crowbar I_DD peak at ~0.40V
        // ====================================================================
        std::cout << "\n[STAGE 2]: Executing DC Sweep (.DC VIN 0.0 0.8 0.05) & Crowbar Current Audit...\n";

        Component* vinComp = nullptr;
        Component* vddComp = nullptr;
        netlist.inspectComponents([&](Component& comp, MnaIndex) {
            if (comp.getName() == "VIN") vinComp = &comp;
            if (comp.getName() == "VDD") vddComp = &comp;
        });

        if (!vinComp || !vddComp) {
            throw std::runtime_error("Missing VIN or VDD voltage source in gaa_inverter.sp.");
        }

        // Temporarily disable PULSE mode on VIN so setValue() controls pure DC sweep steps
        auto* vinSrc = dynamic_cast<VoltageSource*>(vinComp);
        bool savedPulseFlag = vinSrc ? vinSrc->isPulse : false;
        if (vinSrc) vinSrc->isPulse = false;

        double vStart = 0.0;
        double vStop  = 0.8;
        double vStep  = 0.05;
        for (const auto& an : netlist.getAnalysisDirectives()) {
            if (an.kind == AnalysisDirective::Kind::DC_SWEEP && an.dcStep > 1e-12) {
                vStart = an.dcStart;
                vStop  = an.dcStop;
                vStep  = an.dcStep;
                break;
            }
        }

        std::cout << "========================================================================================\n";
        std::cout << std::left
                  << std::setw(14) << "V_IN (V)"
                  << std::setw(16) << "V_OUT (V)"
                  << std::setw(18) << "Crowbar I_DD (uA)"
                  << std::setw(18) << "Power P_DC (uW)"
                  << "Operating Region\n";
        std::cout << "----------------------------------------------------------------------------------------\n";

        double peakCrowbarUa = 0.0;
        double peakCrowbarVin = 0.0;
        int numDcPts = static_cast<int>(std::floor((vStop - vStart) / vStep + 1e-9)) + 1;

        for (int k = 0; k < numDcPts; ++k) {
            double vinVal = vStart + k * vStep;
            vinComp->setValue(vinVal);

            netlist.inspectComponents([](Component& comp, MnaIndex) {
                comp.resetState();
            });

            if (!dcSolver.solveMna()) {
                throw std::runtime_error("DC sweep failed to converge at VIN = " + std::to_string(vinVal));
            }

            const auto& state = netlist.getCurrentState();
            // Node 3 = OUT (index 2); VDD is first extra branch row (index numNodes)
            double vOut = (state.size() >= 3) ? state[2] : 0.0;
            double iVdd = (state.size() > static_cast<size_t>(netlist.getNumNodes()))
                          ? std::abs(state[netlist.getNumNodes()]) : 0.0;
            double iDdUa = iVdd * 1e6;
            double pDcUw = 0.8 * iDdUa;

            if (iDdUa > peakCrowbarUa) {
                peakCrowbarUa  = iDdUa;
                peakCrowbarVin = vinVal;
            }

            std::string region = (vinVal < 0.30) ? "MP1 Linear / MN1 Cutoff"
                               : (vinVal > 0.50) ? "MP1 Cutoff / MN1 Linear"
                                                 : "Transition (Both Saturated)";

            std::cout << std::left << std::fixed
                      << std::setw(14) << std::setprecision(3) << vinVal
                      << std::setw(16) << std::setprecision(4) << vOut
                      << std::setw(18) << std::setprecision(3) << iDdUa
                      << std::setw(18) << std::setprecision(3) << pDcUw
                      << region << "\n";
        }
        std::cout << "========================================================================================\n";
        std::cout << "  * Peak Crowbar Current I_DD = " << std::fixed << std::setprecision(3) << peakCrowbarUa
                  << " uA occurring at V_IN = " << std::setprecision(2) << peakCrowbarVin << " V\n";
        std::cout << "========================================================================================\n";

        // ====================================================================
        // STAGE 3: L-STABLE TR-BDF2 TRANSIENT SWITCHING (.TRAN 1p 120p)
        // Verifies clean 10ps->15ps discharge through MN1 with zero ringing
        // ====================================================================
        std::cout << "\n[STAGE 3]: Executing L-Stable TR-BDF2 Transient Simulation (.TRAN 1p 120p)...\n";

        Netlist tranNetlist;
        FileParser tranParser;
        tranParser.parseNetlistFile(netlistPath, tranNetlist);
        tranNetlist.buildSparsityPattern();

        PulseCircuit pulseSolver(tranNetlist);

        if (!pulseSolver.isPulseCircuit()) {
            throw std::runtime_error("Parsed netlist lacks active PULSE stimulus.");
        }

        std::vector<std::pair<NetNode, NetNode>> monitorPairs;
        pulseSolver.autoGenerateMonitorPairs(monitorPairs);

        PulseSimulationOptions tranOpts;
        tranOpts.startTime     = 0.0;
        tranOpts.stopTime      = 120e-12; // 120 ps window
        tranOpts.initialDt     = 0.2e-12; // 0.2 ps initial step for smooth 5 ps edge
        tranOpts.minDt         = 1e-15;   // 1 fs adaptive floor
        tranOpts.maxDt         = 1.0e-12; // 1.0 ps max step
        tranOpts.maxIterations = 100;
        tranOpts.relTol        = 1e-3;
        tranOpts.absTol        = 1e-7;

        pulseSolver.runPulseTransientAnalysis(tranOpts, monitorPairs);        

    } catch (const std::exception& ex) {
        std::cerr << "\n[FATAL SIMULATION ERROR]: " << ex.what() << "\n";
        return 1;
    }

    std::cout << "\n[SUCCESS]: 2nm GAA-FET CMOS Inverter DC VTC + TR-BDF2 Transient analysis complete.\n";
    return 0;
}
