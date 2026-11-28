// ElectronicsReliability.h
#pragma once

#include "freyalab/ElectroMechanical.h"
#include "freyalab/LayoutGeometry.h"
#include <cstdint>
#include <string>
#include <vector>

enum class OperatingEnvironmentProfile {
    CONSUMER_INDOOR      = 0, // 20 C -> 55 C, 1.5 Grms, 45% RH, 5 yr target
    AUTOMOTIVE_UNDERHOOD = 1, // -40 C -> 125 C, 8.5 Grms, 85% RH, 15 yr target
    AEROSPACE_AVIONICS   = 2, // -55 C -> 105 C, 12.0 Grms, 60% RH, 20 yr target
    DATA_CENTER_SERVER   = 3  // 25 C -> 85 C, 2.0 Grms, 50% RH, 10 yr target
};

struct ComponentElectricalStress {
    std::string name;
    std::string typeStr;
    double normX = 0.5;
    double normY = 0.5;
    double operatingVoltageV = 0.0;
    double ratedVoltageV = 5.0;
    double operatingCurrentA = 0.0;
    double powerLossW = 0.0;
    double ratedPowerW = 0.25;
    double junctionTempC = 27.0;
    double packageLengthMm = 4.0;
    double solderBallHeightMm = 0.25;
    bool isHeavyOrBga = false;
};

struct ComponentReliabilityResult {
    std::string componentName;
    std::string componentType;
    double junctionTempC = 27.0;

    // 1. Solder Joint Thermal Fatigue (Engelmaier / Coffin-Manson)
    double solderCyclesToFailure = 1e6;
    double solderLifeYears = 25.0;

    // 2. Vibration & Drop Shock (Steinberg + Basquin)
    double vibLifeYears = 25.0;
    double dropShockSurvivalProb = 1.0;

    // 3. PTH & Copper Trace Fatigue (IPC-TR-579)
    double pthViaCyclesToFailure = 1e6;
    double pthLifeYears = 25.0;

    // 4. Semiconductor Wearout & Electrical Derating (Arrhenius + Stress Ratio)
    double electricalDeratingRatio = 0.0; // > 1.0 means overstressed
    double wearoutMttfYears = 25.0;

    // 5. Conductive Anodic Filament (CAF) Electrochemical Migration
    double cafTimeToShortYears = 25.0;

    // Governing Earliest Failure Mode
    double governingLifeYears = 25.0;
    std::string dominantFailureMode = "Healthy";
    double healthScorePct = 100.0;
};

struct ReliabilityConfig {
    OperatingEnvironmentProfile envProfile = OperatingEnvironmentProfile::AUTOMOTIVE_UNDERHOOD;
    double targetServiceYears   = 10.0;
    double ambientMinTempC      = -20.0;
    double thermalCyclesPerDay  = 2.0;
    double randomVibGrms        = 5.0;   // PSD root-mean-square acceleration (G_rms)
    double dropShockG           = 500.0; // Half-sine drop shock peak (G)
    double relativeHumidityPct  = 75.0;  // For Conductive Anodic Filament (CAF)
    double minTraceSpacingMm    = 0.15;  // Minimum copper-to-copper spacing (mm)
    double pcbThicknessMm       = 1.6;
    double pcbCtePpmK           = 15.5;
    double componentCtePpmK     = 3.2;   // Silicon/Ceramic package CTE
};

struct ReliabilityReport {
    double overallBoardLifeYears = 25.0;
    double boardReliabilityAtTargetPct = 99.9;
    std::string weakestComponent = "None";
    std::string governingFailureMechanism = "None";

    // Mechanism-level worst-case lifetimes (years) for instant bar chart comparison
    double minSolderFatigueYears = 25.0;
    double minVibrationShockYears = 25.0;
    double minPthTraceYears = 25.0;
    double minSemiWearoutYears = 25.0;
    double minCafMigrationYears = 25.0;

    // 25-point Weibull survival curve R(t) from t = 0 .. 2 * targetServiceYears
    std::vector<double> timeAxisYears;
    std::vector<double> survivalProbPct;

    std::vector<ComponentReliabilityResult> components;
};

class ElectronicsReliabilityPredictor {
public:
    explicit ElectronicsReliabilityPredictor(const ReliabilityConfig& cfg = ReliabilityConfig{});

    void setConfig(const ReliabilityConfig& cfg) { config = cfg; }
    const ReliabilityConfig& getConfig() const { return config; }

    static ReliabilityConfig createPresetConfig(OperatingEnvironmentProfile profile);

    // Lightweight ODB++ / IPC-2581 / KiCad PCB board & trace spacing extractor
    static bool importOdbOrIpc2581Layout(const std::string& filepath,
                                         LayoutDesign& outDesign,
                                         double& outMinTraceSpacingMm,
                                         std::string& outSummary);

    ReliabilityReport evaluate(
        const std::vector<ComponentElectricalStress>& electricalStresses,
        const ElectroMechanicalResult& mechResult,
        double maxDieTempC,
        double pcbAreaMm2 = 1600.0) const;

private:
    ReliabilityConfig config;
};

