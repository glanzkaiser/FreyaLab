// main.cpp
#include "freyalab/SimulationWorkspace.h"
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
        // 1. PARSE & FLATTEN 3D-IC CHIPLET NETLIST
        // ====================================================================
        const std::string netlistPath = "3d_chiplet_tsv_demo.cir";
        if (!workspace.loadNetlistFromFile(netlistPath, statusMsg)) {
            std::cerr << "[Error] Failed to load '" << netlistPath << "': " << statusMsg << std::endl;
            return 1;
        }

        auto netlist = workspace.getNetlist();
        std::cout << "====================================================================\n";
        std::cout << "  FreyaLab 3D-IC Chiplet & TSV Multi-Physics Simulation Pipeline\n";
        std::cout << "====================================================================\n";
        std::cout << "Loaded Netlist: " << netlistPath
                  << " | Active Die Tiers: " << (netlist->getMaxDieTier() + 1)
                  << " | MNA System Size: " << netlist->getTotalSystemSize() << "\n\n";

        netlist->printComponentNodes();
        netlist->printComponentInputOutputNodes();

        // ====================================================================
        // 2. RUN DC OP, .TRAN (20p -> 10n), & .MEASURE EVALUATION
        // ====================================================================
        workspace.executeBatchDirectives();

        std::cout << "\n=== 1. Transient & .MEASURE Results ===\n";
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
        // 3. DEFINE 2D FLOORPLAN PLACEMENT HINTS (mm) FOR 3D PHYSICS SOLVERS
        // ====================================================================
        std::map<std::string, ComponentLayoutHint> layoutHints;
        // Tier 0 (Bottom Logic Driver)
        layoutHints["X_DIE0:M_P1"]  = { "FINFET",   8.0f, 8.0f, 0.0f, {"TIER0_OUT", "TIER0_IN", "TIER0_VDD"} };
        layoutHints["X_DIE0:M_N1"]  = { "FINFET",   8.4f, 8.0f, 0.0f, {"TIER0_OUT", "TIER0_IN", "GND"} };
        // Tier 1 (Top Cache Receiver)
        layoutHints["X_DIE1:M_P2"]  = { "FINFET",  11.5f, 8.0f, 0.0f, {"TIER1_OUT", "TIER1_IN", "TIER1_VDD"} };
        layoutHints["X_DIE1:M_N2"]  = { "FINFET",  11.9f, 8.0f, 0.0f, {"TIER1_OUT", "TIER1_IN", "GND"} };
        layoutHints["X_DIE1:C_LOAD"]= { "CAPACITOR",12.3f, 8.0f, 0.0f, {"TIER1_OUT", "GND"} };
        // Vertical Copper TSV Pillars
        layoutHints["TSV_VDD_R"]    = { "RESISTOR", 9.8f, 7.6f, 0.0f, {"TIER0_VDD", "TIER1_VDD"} };
        layoutHints["TSV_SIG_R"]    = { "RESISTOR", 9.8f, 8.4f, 0.0f, {"TIER0_OUT", "TIER1_IN"} };

        // ====================================================================
        // 4. 3D MULTI-DIE ELECTRO-THERMAL FVM SIMULATION
        // ====================================================================
        workspace.thermalSettings.gridPresetIdx        = 1;     // 48x32x6 FVM grid
        workspace.thermalSettings.packagingModeIdx     = 0;     // 0 = Standard 3D-IC, 1 = BSPDN+CoWoS+SoIC, 2 = 3x3 SoW
        workspace.thermalSettings.powerScaleMultiplier = 10.0f; // Scale power density for thermal stress inspection
        workspace.updateElectroThermal(layoutHints, 0.85, false);

        double peakThermalC = workspace.thermalSolver.getMaxTempK() - 273.15;
        double minThermalC  = workspace.thermalSolver.getMinTempK() - 273.15;
        double tier0TempC   = workspace.thermalSolver.sampleTemperatureAtK(0.40, 0.50, 0) - 273.15;
        double tier1TempC   = workspace.thermalSolver.sampleTemperatureAtK(0.58, 0.50, 3) - 273.15;

        std::cout << "\n=== 2. 3D Multi-Die Electro-Thermal Summary ===\n";
        std::cout << std::fixed << std::setprecision(2)
                  << "  Total 3D Die Power:     " << (workspace.totalDiePowerW * 1e3) << " mW\n"
                  << "  Peak 3D Junction Temp:  " << peakThermalC << " C\n"
                  << "  Min Heatsink Temp:      " << minThermalC  << " C\n"
                  << "  Tier 0 Logic Temp:      " << tier0TempC   << " C\n"
                  << "  Tier 1 Cache Temp:      " << tier1TempC   << " C\n";

        // ====================================================================
        // 5. 3D ELECTRO-THERMO-MECHANICAL PACKAGE WARPAGE & STRESS FEA
        // ====================================================================
        workspace.electroMechSettings.couplingModeIdx    = 1; // 1 = System Circuit Coupling (from Netlist)
        workspace.electroMechSettings.structurePresetIdx = 2; // 2 = BGA / 3D-IC Package CTE Warpage
        workspace.electroMechSettings.meshPresetIdx      = 0; // 24x16x4 hexahedral mesh
        workspace.updateElectroMechanical(layoutHints);

        if (workspace.hasElectroMechResult) {
            const auto& mech = workspace.latestElectroMechResult;
            std::cout << "\n=== 3. 3D Structural Warpage & Stress Summary ===\n";
            std::cout << std::fixed << std::setprecision(4)
                      << "  Max Package Warpage:    " << mech.maxDisplacementMm << " mm\n"
                      << "  Max von Mises Stress:   " << mech.maxVonMisesMpa   << " MPa\n"
                      << "  Structural Safety Fact: " << std::setprecision(2) << mech.safetyFactor << "x\n"
                      << "  1st Vibration Mode:     " << mech.firstVibrationModeHz << " Hz\n";
        }

        // ====================================================================
        // 6. PHYSICS-OF-FAILURE LIFETIME & RELIABILITY PREDICTION
        // ====================================================================
        workspace.reliabilitySettings.envProfileIdx = 3;     // 3 = Data Center Server (25C -> 85C)
        workspace.reliabilitySettings.targetYears   = 10.0f; // 10-year service life target
        workspace.updateReliabilityPrediction(layoutHints);

        if (workspace.hasReliabilityReport) {
            const auto& rep = workspace.latestReliabilityReport;
            std::cout << "\n=== 4. Physics-of-Failure Lifetime Prediction ===\n";
            std::cout << std::fixed << std::setprecision(2)
                      << "  Overall Predicted Life: " << rep.overallBoardLifeYears << " years\n"
                      << "  Reliability @ 10 Years: " << rep.boardReliabilityAtTargetPct << " %\n"
                      << "  Weakest Component:      " << rep.weakestComponent << "\n"
                      << "  Governing Failure Mode: " << rep.governingFailureMechanism << "\n"
                      << "  Mechanism Breakdown:\n"
                      << "    - Semiconductor Wearout: " << rep.minSemiWearoutYears    << " yrs\n"
                      << "    - TSV / Via Fatigue:     " << rep.minPthTraceYears       << " yrs\n"
                      << "    - Micro-Bump / Solder:   " << rep.minSolderFatigueYears  << " yrs\n"
                      << "    - Vibration / Shock:     " << rep.minVibrationShockYears << " yrs\n"
                      << "    - CAF Migration:         " << rep.minCafMigrationYears   << " yrs\n";
        }

        // ====================================================================
        // 7. EXPORT PHYSICAL FLOORPLAN & TSV GEOMETRY TO BINARY GDSII (.gds)
        // ====================================================================
        LayoutDesign gdsDesign;
        gdsDesign.designName  = "3D_CHIPLET_TSV_DEMO";
        gdsDesign.boardMinXMm = 0.0;
        gdsDesign.boardMinYMm = 0.0;
        gdsDesign.boardMaxXMm = 20.0;
        gdsDesign.boardMaxYMm = 16.0;

        // Tier 0 Logic Driver macro boundary (Metal 1 / Layer 0)
        LayoutPadOrPolygon die0Macro;
        die0Macro.netName      = "TIER0_VDD";
        die0Macro.componentRef = "X_DIE0";
        die0Macro.layerId      = 0;
        die0Macro.vertices     = { {7.5, 7.2}, {8.8, 7.2}, {8.8, 8.8}, {7.5, 8.8} };
        gdsDesign.polygons.push_back(die0Macro);

        // Tier 1 Cache Receiver macro boundary (Metal 2 / Layer 1)
        LayoutPadOrPolygon die1Macro;
        die1Macro.netName      = "TIER1_VDD";
        die1Macro.componentRef = "X_DIE1";
        die1Macro.layerId      = 1;
        die1Macro.vertices     = { {11.0, 7.2}, {12.6, 7.2}, {12.6, 8.8}, {11.0, 8.8} };
        gdsDesign.polygons.push_back(die1Macro);

        // Vertical TSV Via Pads (TSV_VDD and TSV_SIG)
        LayoutPadOrPolygon tsvVddPad;
        tsvVddPad.netName         = "TIER0_VDD";
        tsvVddPad.componentRef    = "TSV_VDD";
        tsvVddPad.layerId         = 0;
        tsvVddPad.isVia           = true;
        tsvVddPad.drillDiameterMm = 0.05;
        tsvVddPad.vertices        = { {9.7, 7.5}, {9.9, 7.5}, {9.9, 7.7}, {9.7, 7.7} };
        gdsDesign.polygons.push_back(tsvVddPad);

        LayoutPadOrPolygon tsvSigPad;
        tsvSigPad.netName         = "TIER0_OUT";
        tsvSigPad.componentRef    = "TSV_SIG";
        tsvSigPad.layerId         = 0;
        tsvSigPad.isVia           = true;
        tsvSigPad.drillDiameterMm = 0.05;
        tsvSigPad.vertices        = { {9.7, 8.3}, {9.9, 8.3}, {9.9, 8.5}, {9.7, 8.5} };
        gdsDesign.polygons.push_back(tsvSigPad);

        // Redistribution Layer (RDL) Interconnect Traces
        gdsDesign.traces.push_back({ "TIER0_VDD", 0, 0.08, {8.8, 7.6}, {9.7, 7.6} });
        gdsDesign.traces.push_back({ "TIER1_VDD", 1, 0.08, {9.9, 7.6}, {11.0, 7.6} });
        gdsDesign.traces.push_back({ "TIER0_OUT", 0, 0.05, {8.8, 8.4}, {9.7, 8.4} });
        gdsDesign.traces.push_back({ "TIER1_IN",  1, 0.05, {9.9, 8.4}, {11.0, 8.4} });

        const std::string gdsOutPath = "3d_chiplet_tsv_demo.gds";
        if (LayoutGeometryEngine::exportGdsii(gdsOutPath, gdsDesign)) {
            std::cout << "\n=== 5. GDSII Layout Export ===\n";
            std::cout << "  Successfully exported binary GDSII layout to: " << gdsOutPath << "\n";
        } else {
            std::cerr << "\n[Warning] Failed to export GDSII layout to: " << gdsOutPath << "\n";
        }

    } catch (const std::exception& ex) {
        std::cerr << "Fatal Error: " << ex.what() << std::endl;
        return 1;
    }

    return 0;
}
