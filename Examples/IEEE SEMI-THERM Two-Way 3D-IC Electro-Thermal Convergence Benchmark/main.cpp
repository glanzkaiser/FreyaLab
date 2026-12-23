// main_semitherm_3dic_twoway.cpp
// Benchmark 3: IEEE / SEMI-THERM Two-Way Coupled 3D-IC Electro-Thermal Packaging Benchmark
#include "freyalab/SimulationWorkspace.h"
#include "freyalab/ElectroThermal.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

// Exact affine projection from ComponentLayoutHint floorplan coordinates to normalized [0, 1] FVM domain
std::pair<double, double> computeNormalizedDeviceCoords(
    const std::map<std::string, ComponentLayoutHint>& layoutHints,
    const std::string& targetComponent,
    int packagingModeIdx)
{
    float minX = 1e30f, maxX = -1e30f, minY = 1e30f, maxY = -1e30f;
    for (const auto& kv : layoutHints) {
        minX = std::min(minX, kv.second.posX);
        maxX = std::max(maxX, kv.second.posX + 120.0f);
        minY = std::min(minY, kv.second.posY);
        maxY = std::max(maxY, kv.second.posY + 60.0f);
    }
    float spanX = std::max(maxX - minX, 120.0f);
    float spanY = std::max(maxY - minY, 60.0f);

    double nx = 0.5, ny = 0.5;
    auto it = layoutHints.find(targetComponent);
    if (it != layoutHints.end()) {
        nx = 0.12 + 0.76 * ((it->second.posX + 60.0f - minX) / spanX);
        ny = 0.12 + 0.76 * ((it->second.posY + 30.0f - minY) / spanY);
    }

    // Center reticle (gx = 1, gy = 1) mapping for 3x3 System-on-Wafer grid (kerfMargin = 0.04, activeFrac = 0.92)
    if (packagingModeIdx == 2) {
        nx = (1.0 + 0.04 + nx * 0.92) / 3.0;
        ny = (1.0 + 0.04 + ny * 0.92) / 3.0;
    }
    return { nx, ny };
}

// Writes a physically scaled temporary netlist without altering 3d_chiplet_tsv_demo.cir:
// - Scales R_ACT0 / R_ACT1 by 1/M (KCL for M parallel macro cells so electrical PDN carries true array current)
// - Scales TSV_VDD / TSV_SIG R & L by stackup vertical interconnect thickness L_z and Cu thermal resistivity alpha_Cu
bool generateCoupledNetlist(
    const std::string& basePath,
    const std::string& outPath,
    double macroArrayMultiplier,
    double lengthRatio,
    double tempRiseK)
{
    std::ifstream in(basePath);
    if (!in.is_open()) return false;

    constexpr double alphaCu = 0.00393; // Matthiessen linear temperature coefficient of Cu [1/K]
    const double thermalResistivityFactor = 1.0 + alphaCu * std::max(0.0, tempRiseK);

    const double rActOhms  = 1000.0 / std::max(1.0, macroArrayMultiplier);
    const double rTsvVdd   = 0.035 * lengthRatio * thermalResistivityFactor;
    const double lTsvVddPs = 12.0  * lengthRatio;
    const double rTsvSig   = 0.080 * lengthRatio * thermalResistivityFactor;
    const double lTsvSigPs = 18.0  * lengthRatio;

    std::ofstream out(outPath);
    if (!out.is_open()) return false;

    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind("R_ACT0 ", 0) == 0) {
            out << "R_ACT0 Tier0_VDD 0 " << std::setprecision(6) << rActOhms << "\n";
        } else if (line.rfind("R_ACT1 ", 0) == 0) {
            out << "R_ACT1 Tier1_VDD 0 " << std::setprecision(6) << rActOhms << "\n";
        } else if (line.rfind("TSV_VDD ", 0) == 0) {
            out << "TSV_VDD Tier0_VDD Tier1_VDD R=" << std::setprecision(6) << rTsvVdd
                << " L=" << lTsvVddPs << "p C=45f\n";
        } else if (line.rfind("TSV_SIG ", 0) == 0) {
            out << "TSV_SIG Tier0_OUT Tier1_IN  R=" << std::setprecision(6) << rTsvSig
                << " L=" << lTsvSigPs << "p C=25f\n";
        } else {
            out << line << "\n";
        }
    }
    return true;
}

} // namespace

int main() {
    std::cout << "================================================================================\n";
    std::cout << "PhD Benchmark 3: IEEE / SEMI-THERM Two-Way 3D-IC Electro-Thermal Packaging Study\n";
    std::cout << "================================================================================\n";

    std::ofstream csv("semitherm_3dic_packaging.csv");
    csv << "PackagingArchitecture,TotalPowerMw,PeakTempC,Tier0TempC,Tier1TempC,DelayPs,VddMinV\n";

    std::cout << std::left << std::setw(30) << "3D-IC Packaging Architecture"
              << std::right << std::setw(12) << "Power(mW)"
              << std::setw(12) << "T_peak(C)"
              << std::setw(12) << "Tier0(C)"
              << std::setw(12) << "Tier1(C)"
              << std::setw(12) << "Delay(ps)"
              << std::setw(12) << "VddMin(V)" << "\n";
    std::cout << std::string(102, '-') << "\n";

    const std::vector<std::pair<int, std::string>> pkgModes = {
        { 0, "Standard 3D-IC (TSV+Bumps)" },
        { 1, "BSPDN + CoWoS + SoIC" },
        { 2, "3x3 System-on-Wafer (SoW)" }
    };

    std::map<std::string, ComponentLayoutHint> layoutHints;
    layoutHints["X_DIE0:M_P1"] = { "FINFET",    8.0f, 8.0f, 0.0f, { "TIER0_OUT", "TIER0_IN", "TIER0_VDD" } };
    layoutHints["X_DIE0:M_N1"] = { "FINFET",    8.4f, 8.0f, 0.0f, { "TIER0_OUT", "TIER0_IN", "GND" } };
    layoutHints["R_ACT0"]      = { "RESISTOR",  8.2f, 8.0f, 0.0f, { "TIER0_VDD", "GND" } };
    layoutHints["X_DIE1:M_P2"] = { "FINFET",   11.5f, 8.0f, 0.0f, { "TIER1_OUT", "TIER1_IN", "TIER1_VDD" } };
    layoutHints["X_DIE1:M_N2"] = { "FINFET",   11.9f, 8.0f, 0.0f, { "TIER1_OUT", "TIER1_IN", "GND" } };
    layoutHints["R_ACT1"]      = { "RESISTOR", 11.7f, 8.0f, 0.0f, { "TIER1_VDD", "GND" } };

    constexpr double kMacroArrayMultiplier = 250.0; // M = 250 parallel macro cells per die (~360 mW)
    constexpr double kRefInterTierThickM   = 35.0e-6; // Standard 3D-IC TSV+Micro-Bump thickness from stackup
    const std::string activeDeck           = "semitherm_3dic_coupled.cir";

    for (const auto& [modeIdx, label] : pkgModes) {
        if (!generateCoupledNetlist("3d_chiplet_tsv_demo.cir", activeDeck, kMacroArrayMultiplier, 1.0, 0.0)) {
            std::cerr << "Error generating coupled netlist from 3d_chiplet_tsv_demo.cir\n";
            return 1;
        }

        SimulationWorkspace ws;
        std::string err;
        if (!ws.loadNetlistFromFile(activeDeck, err)) {
            std::cerr << "Error loading " << activeDeck << ": " << err << "\n";
            return 1;
        }

        // Step 1: Initial electrical transient solve at nominal 27 C
        ws.executeBatchDirectives();

        // Step 2: Two-way Electro-Thermal FVM solve
        // Note: powerScaleMultiplier is 1.0f because R_ACT0/R_ACT1 already carry full M=250 array current
        ws.thermalSettings.gridPresetIdx = 1;
        ws.thermalSettings.packagingModeIdx = modeIdx;
        ws.thermalSettings.powerScaleMultiplier = 1.0f;
        ws.updateElectroThermal(layoutHints, 0.85, false);

        // Extract physical inter-tier vertical interconnect thickness L_z directly from solved stackup
        const auto& stackup = ws.thermalSolver.getConfig().stackup;
        const size_t interTierLayerIdx = (modeIdx == 0) ? 2 : 5;
        const double interTierThickM = (interTierLayerIdx < stackup.size())
            ? stackup[interTierLayerIdx].thicknessM
            : kRefInterTierThickM;
        const double lengthRatio = interTierThickM / kRefInterTierThickM;

        // Sample exact hotspot coordinates for Tier 0 and Tier 1
        const int zTier0 = (modeIdx == 0) ? 0 : 3;
        const int zTier1 = (modeIdx == 0) ? 3 : 6;
        auto [u0, v0] = computeNormalizedDeviceCoords(layoutHints, "R_ACT0", modeIdx);
        auto [u1, v1] = computeNormalizedDeviceCoords(layoutHints, "R_ACT1", modeIdx);

        const double ambientC = ws.thermalSolver.getConfig().ambientTempK - 273.15;
        double peakC  = ws.thermalSolver.getMaxTempK() - 273.15;
        double tier0C = ws.thermalSolver.sampleTemperatureAtK(u0, v0, zTier0) - 273.15;
        double tier1C = ws.thermalSolver.sampleTemperatureAtK(u1, v1, zTier1) - 273.15;
        const double avgRiseK = 0.5 * ((tier0C - ambientC) + (tier1C - ambientC));

        // Step 3: Update PDN R(T) & L from stackup geometry + Matthiessen Cu resistivity, then re-solve timing, droop & thermal
        generateCoupledNetlist("3d_chiplet_tsv_demo.cir", activeDeck, kMacroArrayMultiplier, lengthRatio, avgRiseK);
        ws.loadNetlistFromFile(activeDeck, err);
        ws.executeBatchDirectives();

        ws.thermalSettings.gridPresetIdx = 1;
        ws.thermalSettings.packagingModeIdx = modeIdx;
        ws.thermalSettings.powerScaleMultiplier = 1.0f;
        ws.updateElectroThermal(layoutHints, 0.85, false);

        // Refresh coupled temperatures after PDN R(T) & L feedback
        peakC  = ws.thermalSolver.getMaxTempK() - 273.15;
        tier0C = ws.thermalSolver.sampleTemperatureAtK(u0, v0, zTier0) - 273.15;
        tier1C = ws.thermalSolver.sampleTemperatureAtK(u1, v1, zTier1) - 273.15;

        const double powerMw = ws.totalDiePowerW * 1e3;

        double delayPs = 0.0, vddMin = 0.0;
        for (const auto& m : ws.getNetlist()->getMeasureResults()) {
            if (m.measureName == "tpd_3d_intertier" && m.passed) delayPs = m.value * 1e12;
            if (m.measureName == "vdd_tier1_min" && m.passed) vddMin = m.value;
        }

        std::cout << std::fixed << std::setprecision(2)
                  << std::left << std::setw(30) << label
                  << std::right << std::setw(12) << powerMw
                  << std::setw(12) << peakC
                  << std::setw(12) << tier0C
                  << std::setw(12) << tier1C
                  << std::setw(12) << delayPs
                  << std::setprecision(4) << std::setw(12) << vddMin << "\n";

        csv << "\"" << label << "\","
            << std::fixed << std::setprecision(4)
            << powerMw << "," << peakC << "," << tier0C << "," << tier1C << ","
            << delayPs << "," << vddMin << "\n";
    }

    std::cout << std::string(102, '=') << "\n";
    std::cout << "Saved 3D-IC packaging thermal-timing comparison to: semitherm_3dic_packaging.csv\n";
    return 0;
}
