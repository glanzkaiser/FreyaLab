// main.cpp
#include "freyalab/SimulationWorkspace.h"
#include "freyalab/BSIM.h"
#include "freyalab/LayoutGeometry.h"
#include "freyalab/ReinforcementLearning.h"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int main() {
    try {
        SimulationWorkspace workspace;
        std::string statusMsg;

        // ====================================================================
        // 1. PARSE & FLATTEN SUB-2nm CFET (nGAA-on-pGAA) NETLIST
        // ====================================================================
        const std::string netlistPath = "cfet.sp";
        if (!workspace.loadNetlistFromFile(netlistPath, statusMsg)) {
            std::cerr << "[Error] Failed to load '" << netlistPath << "': " << statusMsg << std::endl;
            return 1;
        }

        auto netlist = workspace.getNetlist();
        std::cout << "====================================================================\n";
        std::cout << "  FreyaLab Sub-2nm CFET (nGAA-on-pGAA) + BSPDN DTCO Pipeline\n";
        std::cout << "====================================================================\n";
        std::cout << "Loaded Netlist: " << netlistPath
                  << " | Stacked Tiers: " << (netlist->getMaxDieTier() + 1)
                  << " | MNA System Size: " << netlist->getTotalSystemSize() << "\n\n";

        netlist->printComponentNodes();
        netlist->printComponentInputOutputNodes();

        // ====================================================================
        // 2. RUN DC OP, .TRAN (5p -> 4n), & .MEASURE DTCO METRICS
        // ====================================================================
        workspace.executeBatchDirectives();

        std::cout << "\n=== 1. CFET Transient & .MEASURE DTCO Results ===\n";
        const auto& measures = netlist->getMeasureResults();
        if (measures.empty()) {
            std::cout << "  (No .MEASURE results recorded)\n";
        } else {
            for (const auto& res : measures) {
                std::cout << "  " << std::left << std::setw(20) << res.measureName
                          << " [" << (res.passed ? "PASS" : "FAIL") << "] = "
                          << std::scientific << std::setprecision(4) << res.value
                          << " " << res.unit
                          << "  (" << res.summary << ")\n";
            }
        }

        // Verify BSIM-CMG GEOMOD=2 Nanosheet Dimensions
        std::cout << "\n=== 2. BSIM-CMG Sub-2nm GAA Nanosheet Verification ===\n";
        netlist->inspectComponents([](const Component& comp, MnaIndex) {
            if (const auto* gaa = dynamic_cast<const BsimCmgFet*>(&comp)) {
                const auto& p = gaa->getParameters();
                std::cout << "  " << std::left << std::setw(24) << comp.getName()
                          << " | Type: " << (p.isNChannel ? "nGAA" : "pGAA")
                          << " | L = " << (p.L * 1e9) << " nm"
                          << " | NFIN/Sheets = " << p.NFIN
                          << " | Weff = " << (gaa->getEffectiveWidth() * 1e9) << " nm"
                          << " | Backend: " << (gaa->isUsingOsdi() ? "BSIM-CMG OSDI" : "Analytical") << "\n";
            }
        });

        // ====================================================================
        // 3. DEFINE 2D FLOORPLAN PLACEMENT HINTS (mm) FOR 3D PHYSICS SOLVERS
        // ====================================================================
        // In a CFET cell, nGAA (Tier 1) sits directly above pGAA (Tier 0) at the same X/Y
        std::map<std::string, ComponentLayoutHint> layoutHints;
        // Stage 1 CFET Inverter (Stacked vertically at X=8.0 mm, Y=8.0 mm)
        layoutHints["X_CFET1_P:M_P_BOT"] = { "GAA_FET",   8.0f, 8.0f, 0.0f, {"TIER0_N1", "TIER0_IN", "TIER0_VDD"} };
        layoutHints["X_CFET1_N:M_N_TOP"] = { "GAA_FET",   8.0f, 8.0f, 0.0f, {"TIER1_N1", "TIER1_IN", "GND"} };
        // Stage 2 CFET Buffer (Stacked vertically at X=9.2 mm, Y=8.0 mm)
        layoutHints["X_CFET2_P:M_P_BOT"] = { "GAA_FET",   9.2f, 8.0f, 0.0f, {"TIER0_OUT", "TIER1_N1", "TIER1_VDD"} };
        layoutHints["X_CFET2_N:M_N_TOP"] = { "GAA_FET",   9.2f, 8.0f, 0.0f, {"OUT", "TIER1_G2", "GND"} };
        layoutHints["C_FANOUT"]          = { "CAPACITOR", 10.2f, 8.0f, 0.0f, {"OUT", "GND"} };

        // ====================================================================
        // 4. 3D ELECTRO-THERMAL FVM (BSPDN + CoWoS + SoIC HYBRID BOND STACKUP)
        // ====================================================================
        workspace.thermalSettings.gridPresetIdx        = 1;     // 48x32x6 FVM grid
        workspace.thermalSettings.packagingModeIdx     = 1;     // 1 = BSPDN + CoWoS + SoIC (matches Backside PDN)
        workspace.thermalSettings.powerScaleMultiplier = 20.0f; // High-density sub-2nm logic power scaling
        workspace.updateElectroThermal(layoutHints, 0.70, false);

        double peakThermalC = workspace.thermalSolver.getMaxTempK() - 273.15;
        double minThermalC  = workspace.thermalSolver.getMinTempK() - 273.15;
        double botPgaaTempC = workspace.thermalSolver.sampleTemperatureAtK(0.40, 0.50, 3) - 273.15;
        double topNgaaTempC = workspace.thermalSolver.sampleTemperatureAtK(0.40, 0.50, 6) - 273.15;

        std::cout << "\n=== 3. 3D Electro-Thermal Summary (BSPDN + SoIC Stackup) ===\n";
        std::cout << std::fixed << std::setprecision(2)
                  << "  Total CFET Power:       " << (workspace.totalDiePowerW * 1e3) << " mW\n"
                  << "  Peak 3D Junction Temp:  " << peakThermalC << " C\n"
                  << "  Min Heatsink Temp:      " << minThermalC  << " C\n"
                  << "  Bottom pGAA (Tier 0) T: " << botPgaaTempC << " C\n"
                  << "  Top nGAA (Tier 1) T:    " << topNgaaTempC << " C\n";

        // ====================================================================
        // 5. 3D ELECTRO-THERMO-MECHANICAL STRESS & RELIABILITY LIFETIME
        // ====================================================================
        workspace.electroMechSettings.couplingModeIdx    = 1;
        workspace.electroMechSettings.structurePresetIdx = 2; // 3D-IC / Package CTE Warpage
        workspace.updateElectroMechanical(layoutHints);

        workspace.reliabilitySettings.envProfileIdx = 3; // Data Center Profile
        workspace.reliabilitySettings.targetYears   = 10.0f;
        workspace.updateReliabilityPrediction(layoutHints);

        if (workspace.hasReliabilityReport) {
            const auto& rep = workspace.latestReliabilityReport;
            std::cout << "\n=== 4. Physics-of-Failure Lifetime Prediction ===\n";
            std::cout << std::fixed << std::setprecision(2)
                      << "  Overall Predicted Life: " << rep.overallBoardLifeYears << " years\n"
                      << "  Reliability @ 10 Years: " << rep.boardReliabilityAtTargetPct << " %\n"
                      << "  Weakest Component:      " << rep.weakestComponent << "\n"
                      << "  Governing Failure Mode: " << rep.governingFailureMechanism << "\n";
        }

        // ====================================================================
        // 6. AI AUTONOMOUS DTCO SIZING (TUNE NFIN_D0 & NFIN_D1 VIA RL)
        // ====================================================================
        std::cout << "\n=== 5. AI-Assisted DTCO Nanosheet Optimization (RL) ===\n";
        std::vector<freyalab::DesignParamSpec> dtcoSpace = {
            { "NFIN_D0", 1.0, 8.0, true }, // Bottom pGAA nanosheet count [1..8]
            { "NFIN_D1", 1.0, 8.0, true }  // Top nGAA nanosheet count [1..8]
        };

        auto rlOpt = freyalab::ParallelCircuitSizerRL::optimizeNetlistDeck(
            netlistPath,
            dtcoSpace,
            [](const ::Netlist& nl) -> double {
                double tFall = 1e-6, tRise = 1e-6, vddMin = 0.0;
                for (const auto& m : nl.getMeasureResults()) {
                    if (m.measureName == "tpd_cfet_fall" && m.passed) tFall  = m.value;
                    if (m.measureName == "tpd_cfet_rise" && m.passed) tRise  = m.value;
                    if (m.measureName == "vdd_bspdn_min" && m.passed) vddMin = m.value;
                }
                double avgDelayPs = 0.5 * (tFall + tRise) * 1e12;
                double skewPs     = std::abs(tFall - tRise) * 1e12;
                // Minimize average propagation delay & rise/fall skew while preserving VDD
                return -avgDelayPs - 0.5 * skewPs + 50.0 * vddMin;
            },
            8,  // generations
            12, // populationPerGen
            3   // eliteCount
        );

        if (rlOpt.bestParams.size() == 2) {
            std::cout << std::fixed << std::setprecision(0)
                      << "  Optimal Bottom pGAA Sheets (NFIN_D0): " << rlOpt.bestParams[0] << "\n"
                      << "  Optimal Top nGAA Sheets    (NFIN_D1): " << rlOpt.bestParams[1] << "\n"
                      << std::setprecision(3)
                      << "  Best DTCO Figure-of-Merit Reward:     " << rlOpt.bestReward
                      << " (" << rlOpt.totalSimulations << " OpenMP trials)\n";
        }

        // ====================================================================
        // 7. EXPORT VERTICAL CFET STANDARD-CELL GEOMETRY TO BINARY GDSII (.gds)
        // ====================================================================
        LayoutDesign gdsDesign;
        gdsDesign.designName  = "SUB2NM_CFET_NGAA_ON_PGAA";
        gdsDesign.boardMinXMm = 0.0;
        gdsDesign.boardMinYMm = 0.0;
        gdsDesign.boardMaxXMm = 16.0;
        gdsDesign.boardMaxYMm = 16.0;

        // CFET Stage 1: Overlapping Bottom pGAA (Layer 0) & Top nGAA (Layer 1)
        LayoutPadOrPolygon cfet1Bot;
        cfet1Bot.netName      = "TIER0_N1";
        cfet1Bot.componentRef = "X_CFET1_P";
        cfet1Bot.layerId      = 0;
        cfet1Bot.vertices     = { {7.7, 7.6}, {8.3, 7.6}, {8.3, 8.4}, {7.7, 8.4} };
        gdsDesign.polygons.push_back(cfet1Bot);

        LayoutPadOrPolygon cfet1Top;
        cfet1Top.netName      = "TIER1_N1";
        cfet1Top.componentRef = "X_CFET1_N";
        cfet1Top.layerId      = 1;
        cfet1Top.vertices     = { {7.7, 7.6}, {8.3, 7.6}, {8.3, 8.4}, {7.7, 8.4} };
        gdsDesign.polygons.push_back(cfet1Top);

        // CFET Stage 2: Overlapping Bottom pGAA (Layer 0) & Top nGAA (Layer 1)
        LayoutPadOrPolygon cfet2Bot;
        cfet2Bot.netName      = "TIER0_OUT";
        cfet2Bot.componentRef = "X_CFET2_P";
        cfet2Bot.layerId      = 0;
        cfet2Bot.vertices     = { {8.9, 7.6}, {9.5, 7.6}, {9.5, 8.4}, {8.9, 8.4} };
        gdsDesign.polygons.push_back(cfet2Bot);

        LayoutPadOrPolygon cfet2Top;
        cfet2Top.netName      = "OUT";
        cfet2Top.componentRef = "X_CFET2_N";
        cfet2Top.layerId      = 1;
        cfet2Top.vertices     = { {8.9, 7.6}, {9.5, 7.6}, {9.5, 8.4}, {8.9, 8.4} };
        gdsDesign.polygons.push_back(cfet2Top);

        // Vertical Local Interconnect Vias (TSV_GATE1, TSV_DRAIN1, TSV_DRAIN2)
        const std::vector<std::pair<std::string, double>> viaX = {
            {"TSV_GATE1", 7.8}, {"TSV_DRAIN1", 8.2}, {"TSV_DRAIN2", 9.4}
        };
        for (const auto& [vName, xPos] : viaX) {
            LayoutPadOrPolygon via;
            via.netName         = vName;
            via.componentRef    = vName;
            via.layerId         = 0;
            via.isVia           = true;
            via.drillDiameterMm = 0.015;
            via.vertices        = { {xPos - 0.05, 7.95}, {xPos + 0.05, 7.95}, {xPos + 0.05, 8.05}, {xPos - 0.05, 8.05} };
            gdsDesign.polygons.push_back(via);
        }

        // Inter-Stage Local Routing Trace (Stage 1 Output -> Stage 2 Gate)
        gdsDesign.traces.push_back({ "TIER1_N1", 1, 0.04, {8.3, 8.0}, {8.9, 8.0} });

        const std::string gdsOutPath = "cfet_sub2nm.gds";
        if (LayoutGeometryEngine::exportGdsii(gdsOutPath, gdsDesign)) {
            std::cout << "\n=== 6. GDSII Layout Export ===\n";
            std::cout << "  Successfully exported binary GDSII layout to: " << gdsOutPath << "\n";
        }

    } catch (const std::exception& ex) {
        std::cerr << "Fatal Error: " << ex.what() << std::endl;
        return 1;
    }

    return 0;
}

