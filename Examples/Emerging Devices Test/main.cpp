// main.cpp
#include "freyalab/SimulationWorkspace.h"
#include "freyalab/EmergingDevices.h"
#include "freyalab/LayoutGeometry.h"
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
        // 1. PARSE & FLATTEN 3D COMPUTE-IN-MEMORY (CiM) NETLIST
        // ====================================================================
        const std::string netlistPath = "emergingdevices.sp";
        if (!workspace.loadNetlistFromFile(netlistPath, statusMsg)) {
            std::cerr << "[Error] Failed to load '" << netlistPath << "': " << statusMsg << std::endl;
            return 1;
        }

        auto netlist = workspace.getNetlist();
        std::cout << "====================================================================\n";
        std::cout << "  FreyaLab 3D Compute-in-Memory (CiM) Heterogeneous Stack Pipeline\n";
        std::cout << "====================================================================\n";
        std::cout << "Loaded Netlist: " << netlistPath
                  << " | Active Die Tiers: " << (netlist->getMaxDieTier() + 1)
                  << " | MNA System Size: " << netlist->getTotalSystemSize() << "\n\n";

        netlist->printComponentNodes();
        netlist->printComponentInputOutputNodes();

        // ====================================================================
        // 2. RUN DC OP, .TRAN (10p -> 5n), & .MEASURE EVALUATION
        // ====================================================================
        workspace.executeBatchDirectives();

        std::cout << "\n=== 1. CiM MAC Readout & Transient .MEASURE Results ===\n";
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

        // ====================================================================
        // 3. INSPECT POST-TRANSIENT NON-VOLATILE MEMORY STATES (TIER 1)
        // ====================================================================
        std::cout << "\n=== 2. Post-Simulation Non-Volatile Memory States (Tier 1) ===\n";
        std::cout << std::fixed << std::setprecision(4);
        netlist->inspectComponents([](const Component& comp, MnaIndex) {
            if (const auto* fefet = dynamic_cast<const FeFetCell*>(&comp)) {
                std::cout << "  [FeFET]     " << comp.getName()
                          << " -> Polarization P = " << fefet->getPolarization()
                          << " | Effective Vth = " << fefet->getEffectiveVth() << " V\n";
            } else if (const auto* mram = dynamic_cast<const MramCell*>(&comp)) {
                std::cout << "  [STT-MRAM]  " << comp.getName()
                          << " -> Magnetization m = " << mram->getMagnetization() << "\n";
            } else if (const auto* reram = dynamic_cast<const ReRamCell*>(&comp)) {
                std::cout << "  [ReRAM]     " << comp.getName()
                          << " -> Tunnel Gap = " << (reram->getGapMeters() * 1e9) << " nm\n";
            }
        });

        // ====================================================================
        // 4. DEFINE 2D FLOORPLAN PLACEMENT HINTS (mm) FOR 3D PHYSICS SOLVERS
        // ====================================================================
        std::map<std::string, ComponentLayoutHint> layoutHints;
        // Tier 0: Post-Silicon Logic & Sense Amp Plane
        layoutHints["X_T0_LOGIC:M_WL1"]      = { "NCFET",    6.0f, 6.0f, 0.0f, {"WL_A_T0", "WL_IN", "TIER0_VDD"} };
        layoutHints["X_T0_LOGIC:M_WL1_PD"]   = { "NCFET",    6.3f, 6.0f, 0.0f, {"WL_A_T0", "WL_IN", "GND"} };
        layoutHints["X_T0_LOGIC:R_WL2_PU"]   = { "RESISTOR", 6.3f, 8.0f, 0.0f, {"TIER0_VDD", "WL_B_T0"} };
        layoutHints["X_T0_LOGIC:M_WL2"]      = { "CNTFET",   6.0f, 8.0f, 0.0f, {"WL_B_T0", "WL_IN", "GND"} };
        layoutHints["X_T0_LOGIC:M_SA"]       = { "MOS2",     7.5f, 7.0f, 0.0f, {"OUT", "SUM_T0", "GND"} };
        layoutHints["X_T0_LOGIC:R_SA_LOAD"]  = { "RESISTOR", 7.8f, 7.0f, 0.0f, {"TIER0_VDD", "OUT"} };

        // Tier 1: Non-Volatile CiM Crossbar Array Plane
        layoutHints["X_T1_ENVM:M_CIM_FE"]    = { "FEFET",     10.5f, 6.0f, 0.0f, {"SUM_T1", "WL_A_T1", "BL_T1"} };
        layoutHints["X_T1_ENVM:R_CIM_MEM"]   = { "MEMRISTOR", 10.5f, 7.0f, 0.0f, {"BL_T1", "SUM_T1"} };
        layoutHints["X_T1_ENVM:R_CIM_RERAM"] = { "RERAM",     10.5f, 8.0f, 0.0f, {"WL_B_T1", "SUM_T1"} };
        layoutHints["X_T1_ENVM:R_CIM_MRAM"]  = { "MRAM",      11.2f, 7.5f, 0.0f, {"SUM_T1", "GND"} };

        // ====================================================================
        // 5. 3D ELECTRO-THERMAL FVM (BSPDN + CoWoS + SoIC HYBRID BOND STACKUP)
        // ====================================================================
        workspace.thermalSettings.gridPresetIdx        = 1;     // 48x32x6 FVM grid
        workspace.thermalSettings.packagingModeIdx     = 1;     // 1 = BSPDN + CoWoS + SoIC Cu-Cu Hybrid Bond
        workspace.thermalSettings.powerScaleMultiplier = 15.0f; // Scale array power density for hotspot check
        workspace.updateElectroThermal(layoutHints, 0.95, false);

        double peakThermalC = workspace.thermalSolver.getMaxTempK() - 273.15;
        double minThermalC  = workspace.thermalSolver.getMinTempK() - 273.15;

        std::cout << "\n=== 3. 3D Electro-Thermal Summary (BSPDN + SoIC Stackup) ===\n";
        std::cout << std::fixed << std::setprecision(2)
                  << "  Total 3D CiM Power:     " << (workspace.totalDiePowerW * 1e3) << " mW\n"
                  << "  Peak 3D Junction Temp:  " << peakThermalC << " C\n"
                  << "  Min Heatsink Temp:      " << minThermalC  << " C\n";

        // ====================================================================
        // 6. 3D ELECTRO-THERMO-MECHANICAL WARPAGE & RELIABILITY LIFETIME
        // ====================================================================
        workspace.electroMechSettings.couplingModeIdx    = 1; // System Circuit Coupling
        workspace.electroMechSettings.structurePresetIdx = 2; // 3D-IC / BGA CTE Warpage
        workspace.updateElectroMechanical(layoutHints);

        workspace.reliabilitySettings.envProfileIdx = 3;     // Data Center AI Accelerator Profile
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
        // 7. EXPORT HETEROGENEOUS 3D CiM FLOORPLAN TO BINARY GDSII (.gds)
        // ====================================================================
        LayoutDesign gdsDesign;
        gdsDesign.designName  = "3D_CIM_HETEROGENEOUS_STACK";
        gdsDesign.boardMinXMm = 0.0;
        gdsDesign.boardMinYMm = 0.0;
        gdsDesign.boardMaxXMm = 18.0;
        gdsDesign.boardMaxYMm = 14.0;

        // Tier 0 Post-Silicon Logic Macro (Layer 0)
        LayoutPadOrPolygon tier0Macro;
        tier0Macro.netName      = "TIER0_VDD";
        tier0Macro.componentRef = "X_T0_LOGIC";
        tier0Macro.layerId      = 0;
        tier0Macro.vertices     = { {5.5, 5.5}, {8.2, 5.5}, {8.2, 8.8}, {5.5, 8.8} };
        gdsDesign.polygons.push_back(tier0Macro);

        // Tier 1 Non-Volatile CiM Crossbar Macro (Layer 1)
        LayoutPadOrPolygon tier1Macro;
        tier1Macro.netName      = "SUM_T1";
        tier1Macro.componentRef = "X_T1_ENVM";
        tier1Macro.layerId      = 1;
        tier1Macro.vertices     = { {10.0, 5.5}, {12.0, 5.5}, {12.0, 8.8}, {10.0, 8.8} };
        gdsDesign.polygons.push_back(tier1Macro);

        // 4 Vertical Cu-Cu Hybrid Bond / Nano-TSV Pads
        const std::vector<std::pair<std::string, double>> tsvPositions = {
            {"TSV_WLA", 6.0}, {"TSV_BL", 6.8}, {"TSV_SUM", 7.6}, {"TSV_WLB", 8.4}
        };
        for (const auto& [tsvName, yPos] : tsvPositions) {
            LayoutPadOrPolygon pad;
            pad.netName         = tsvName;
            pad.componentRef    = tsvName;
            pad.layerId         = 0;
            pad.isVia           = true;
            pad.drillDiameterMm = 0.02;
            pad.vertices        = { {9.0, yPos - 0.1}, {9.2, yPos - 0.1}, {9.2, yPos + 0.1}, {9.0, yPos + 0.1} };
            gdsDesign.polygons.push_back(pad);
        }

        const std::string gdsOutPath = "emergingdevices_cim.gds";
        if (LayoutGeometryEngine::exportGdsii(gdsOutPath, gdsDesign)) {
            std::cout << "\n=== 5. GDSII Layout Export ===\n";
            std::cout << "  Successfully exported binary GDSII layout to: " << gdsOutPath << "\n";
        }

    } catch (const std::exception& ex) {
        std::cerr << "Fatal Error: " << ex.what() << std::endl;
        return 1;
    }

    return 0;
}
