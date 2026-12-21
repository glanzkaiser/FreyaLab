// ElectronicsReliability.cpp
#include "freyalab/ElectronicsReliability.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>

ElectronicsReliabilityPredictor::ElectronicsReliabilityPredictor(const ReliabilityConfig& cfg)
    : config(cfg) {}

ReliabilityConfig ElectronicsReliabilityPredictor::createPresetConfig(OperatingEnvironmentProfile profile) {
    ReliabilityConfig cfg;
    cfg.envProfile = profile;
    switch (profile) {
        case OperatingEnvironmentProfile::CONSUMER_INDOOR:
            cfg.targetServiceYears  = 5.0;
            cfg.ambientMinTempC     = 20.0;
            cfg.thermalCyclesPerDay = 1.5;
            cfg.randomVibGrms       = 0.5;
            cfg.dropShockG          = 250.0;
            cfg.relativeHumidityPct = 50.0;
            break;
        case OperatingEnvironmentProfile::AUTOMOTIVE_UNDERHOOD:
            cfg.targetServiceYears  = 15.0;
            cfg.ambientMinTempC     = -40.0;
            cfg.thermalCyclesPerDay = 3.0;
            cfg.randomVibGrms       = 8.5;
            cfg.dropShockG          = 300.0;
            cfg.relativeHumidityPct = 85.0;
            break;
        case OperatingEnvironmentProfile::AEROSPACE_AVIONICS:
            cfg.targetServiceYears  = 20.0;
            cfg.ambientMinTempC     = -55.0;
            cfg.thermalCyclesPerDay = 2.0;
            cfg.randomVibGrms       = 12.0;
            cfg.dropShockG          = 400.0;
            cfg.relativeHumidityPct = 60.0;
            break;
        case OperatingEnvironmentProfile::DATA_CENTER_SERVER:
        default:
            cfg.targetServiceYears  = 10.0;
            cfg.ambientMinTempC     = 22.0;
            cfg.thermalCyclesPerDay = 0.5;
            cfg.randomVibGrms       = 0.25;
            cfg.dropShockG          = 100.0;
            cfg.relativeHumidityPct = 55.0;
            break;
    }
    return cfg;
}

bool ElectronicsReliabilityPredictor::importOdbOrIpc2581Layout(
    const std::string& filepath,
    LayoutDesign& outDesign,
    double& outMinTraceSpacingMm,
    std::string& outSummary)
{
    std::ifstream in(filepath);
    if (!in.is_open()) {
        outSummary = "File not found: " + filepath;
        return false;
    }

    outDesign = LayoutDesign{};
    outDesign.designName = filepath;
    outDesign.boardMinXMm = 0.0;
    outDesign.boardMinYMm = 0.0;
    outDesign.boardMaxXMm = 50.0;
    outDesign.boardMaxYMm = 35.0;
    outMinTraceSpacingMm = 0.15;

    std::string line;
    int parsedFeatures = 0;
    while (std::getline(in, line)) {
        // Parse IPC-2581 <Line startX="..." startY="..." endX="..." endY="..."/> or ODB++ L x1 y1 x2 y2
        if (line.find("<Line") != std::string::npos || (line.size() > 2 && line[0] == 'L' && line[1] == ' ')) {
            std::vector<double> nums;
            std::string token;
            for (char c : line) {
                if (std::isdigit(static_cast<unsigned char>(c)) || c == '.' || c == '-' || c == '+') {
                    token += c;
                } else if (!token.empty()) {
                    try { nums.push_back(std::stod(token)); } catch (...) {}
                    token.clear();
                }
            }
            if (nums.size() >= 4) {
                outDesign.traces.push_back({ "NET_ODB", 0, 0.20, { nums[0], nums[1] }, { nums[2], nums[3] } });
                outDesign.boardMaxXMm = std::max(outDesign.boardMaxXMm, std::max(nums[0], nums[2]) + 2.0);
                outDesign.boardMaxYMm = std::max(outDesign.boardMaxYMm, std::max(nums[1], nums[3]) + 2.0);
                parsedFeatures++;
            }
        }
        if (line.find("MIN_SPACING=") != std::string::npos) {
            size_t pos = line.find("MIN_SPACING=") + 12;
            try { outMinTraceSpacingMm = std::max(0.03, std::stod(line.substr(pos))); } catch (...) {}
        }
    }

    if (parsedFeatures == 0) {
        // Fallback: try KiCad PCB parser if file uses S-expression syntax
        if (LayoutGeometryEngine::importKiCadPcb(filepath, outDesign)) {
            parsedFeatures = static_cast<int>(outDesign.traces.size() + outDesign.polygons.size());
        }
    }

    outSummary = "Loaded " + std::to_string(parsedFeatures) + " PCB features (spacing=" +
                 std::to_string(outMinTraceSpacingMm).substr(0, 4) + " mm)";
    return parsedFeatures > 0;
}

ReliabilityReport ElectronicsReliabilityPredictor::evaluate(
    const std::vector<ComponentElectricalStress>& electricalStresses,
    const ElectroMechanicalResult& mechResult,
    double maxDieTempC,
    double pcbAreaMm2) const
{
    ReliabilityReport rep;
    const double capYears = 50.0;
    rep.minSolderFatigueYears  = capYears;
    rep.minVibrationShockYears = capYears;
    rep.minPthTraceYears       = capYears;
    rep.minSemiWearoutYears    = capYears;
    rep.minCafMigrationYears   = capYears;

    const double kBoltzmannEv = 8.617333e-5;
    const double tRefK = 55.0 + 273.15;
    const double cyclesPerYear = std::max(1.0, config.thermalCyclesPerDay * 365.25);

    // PCB fundamental natural frequency & Steinberg dynamic RMS deflection
    double boardLenMm = std::sqrt(std::max(100.0, pcbAreaMm2));
    double fBoardHz = std::max(45.0, mechResult.firstVibrationModeHz > 1.0
        ? mechResult.firstVibrationModeHz
        : (185.0 * (config.pcbThicknessMm / 1.6) * (40.0 / boardLenMm)));
    double zDynRmsMm = (9.81 * config.randomVibGrms) /
                       std::max(1.0, std::pow(2.0 * 3.14159265 * fBoardHz, 2)) * 1e3;
    // Static thermal warpage contributes a bounded pre-strain offset rather than full AC vibration amplitude
    double staticWarpageOffsetMm = std::min(0.0015, mechResult.maxDisplacementMm * 0.02);
    double zPcbRmsMm = zDynRmsMm + staticWarpageOffsetMm;

    for (const auto& comp : electricalStresses) {
        ComponentReliabilityResult cr;
        cr.componentName = comp.name;
        cr.componentType = comp.typeStr;
        cr.junctionTempC = std::max(comp.junctionTempC, maxDieTempC * 0.85);

        // ---------------------------------------------------------------------
        // 1. SOLDER JOINT THERMAL FATIGUE (IPC-SM-785 / Engelmaier SAC305)
        //    N_f = 0.5 * ( (F * L_DNP * dAlpha * dT) / (h * 2 * eps_f') )^(1 / c)
        // ---------------------------------------------------------------------
        double deltaT = std::max(5.0, cr.junctionTempC - config.ambientMinTempC);
        double dnpMm = 0.5 * std::sqrt(2.0) * std::max(1.5, comp.packageLengthMm);
        // Use organic BGA substrate effective CTE (~12.5 ppm/K) when componentCtePpmK is unset/bare-Si
        double effPkgCte = (comp.typeStr == "BGA" && config.componentCtePpmK < 8.0) ? 12.5 : config.componentCtePpmK;
        double deltaAlpha = std::abs(config.pcbCtePpmK - effPkgCte) * 1e-6;
        const double nonIdealityF = 0.70;  // IPC-SM-785 BGA joint geometry factor (0.5 - 1.0)
        const double twoEpsFPrime = 0.96;  // SAC305 cyclic fatigue ductility coefficient (2 * eps_f')
        double shearStrain = (nonIdealityF * dnpMm * deltaAlpha * deltaT) / std::max(0.08, comp.solderBallHeightMm);
        double fatigueExponent = -0.442 - 6e-4 * (0.5 * (cr.junctionTempC + config.ambientMinTempC)) +
                                 1.74e-2 * std::log(1.0 + 360.0 / std::max(5.0, 1440.0 / config.thermalCyclesPerDay));
        double nfSolder = 0.5 * std::pow(std::max(1e-5, shearStrain) / twoEpsFPrime, 1.0 / fatigueExponent);
        cr.solderCyclesToFailure = std::clamp(nfSolder, 50.0, 5e6);
        cr.solderLifeYears = std::min(capYears, cr.solderCyclesToFailure / cyclesPerYear);

        // ---------------------------------------------------------------------
        // 2. VIBRATION & DROP SHOCK DAMAGE (Steinberg PCB Deflection + Basquin)
        // ---------------------------------------------------------------------
        double cPkgFactor = comp.isHeavyOrBga ? 1.0 : 1.35;
        // Steinberg empirical formula uses inches (B, h, L in inches -> Z_crit in inches); multiply by 25.4 for mm
        double bInch = boardLenMm / 25.4;
        double hInch = config.pcbThicknessMm / 25.4;
        double lInch = std::max(0.04, comp.packageLengthMm / 25.4);
        double zCritMm = 25.4 * (0.00022 * bInch) / (cPkgFactor * hInch * std::sqrt(lInch));
        double vibStressRatio = std::max(0.05, zPcbRmsMm / std::max(0.01, zCritMm));
        double nfVibCycles = 2.0e7 * std::pow(1.0 / vibStressRatio, 3.8);
        double vibYears = nfVibCycles / (std::max(10.0, fBoardHz) * 3600.0 * 1200.0); // ~1,200 operating vib hrs/yr
        cr.vibLifeYears = std::min(capYears, vibYears);

        double shockRatio = (config.dropShockG / 1500.0) * (comp.isHeavyOrBga ? 1.45 : 0.85);
        cr.dropShockSurvivalProb = std::exp(-std::pow(std::max(0.0, shockRatio), 2.4));

        // ---------------------------------------------------------------------
        // 3. PLATED THROUGH-HOLE (PTH) & TSV CRACKING (IPC-TR-579 Differential CTE)
        // ---------------------------------------------------------------------
        // True differential Z-axis CTE: |alpha_substrate_Z - alpha_Cu|
        // FR4 Z-axis (~55 ppm/K) vs Cu (~16.5 ppm/K) = 38.5 ppm/K; Silicon TSV (~2.6 ppm/K) vs Cu = 13.9 ppm/K
        double zCteMismatch = (comp.typeStr == "VIA_ARRAY")
            ? std::abs(2.6 - 16.5) * 1e-6
            : std::abs(55.0 - 16.5) * 1e-6;
        double elasticFlexStrain = std::min(0.002, mechResult.maxVonMisesMpa / 117000.0);
        double pthStrain = (zCteMismatch * deltaT) + elasticFlexStrain;
        double nfPth = 1.2e5 * std::pow(0.004 / std::max(1e-5, pthStrain), 2.2);
        cr.pthViaCyclesToFailure = std::clamp(nfPth, 100.0, 5e6);
        cr.pthLifeYears = std::min(capYears, cr.pthViaCyclesToFailure / cyclesPerYear);

        // ---------------------------------------------------------------------
        // 4. SEMICONDUCTOR WEAROUT & DERATING (Arrhenius + Voltage/Power Stress)
        // ---------------------------------------------------------------------
        double vRatio = std::abs(comp.operatingVoltageV) / std::max(0.5, comp.ratedVoltageV);
        double pRatio = comp.powerLossW / std::max(1e-3, comp.ratedPowerW);
        cr.electricalDeratingRatio = std::max(vRatio, pRatio);

        double tJuncK = cr.junctionTempC + 273.15;
        double eaEv = 0.72; // Activation energy for HCI / TDDB / Electromigration (eV)
        double accelThermal = std::exp((eaEv / kBoltzmannEv) * ((1.0 / tRefK) - (1.0 / tJuncK)));
        double accelElec    = std::pow(std::max(0.25, cr.electricalDeratingRatio / 0.65), 2.8);
        double baseMttfYrs  = 65.0;
        cr.wearoutMttfYears = std::min(capYears, baseMttfYrs / std::max(0.1, accelThermal * accelElec));

        // ---------------------------------------------------------------------
        // 5. CONDUCTIVE ANODIC FILAMENT (CAF) FAILURE (IPC-9691)
        // ---------------------------------------------------------------------
        double eFieldVmm = std::max(0.1, std::abs(comp.operatingVoltageV)) / std::max(0.04, config.minTraceSpacingMm);
        double rhFactor  = std::pow(std::max(10.0, config.relativeHumidityPct) / 65.0, 3.2);
        double cafYears  = (180.0 / (eFieldVmm * rhFactor)) * std::exp(0.18 / (kBoltzmannEv * tJuncK) - 6.9);
        cr.cafTimeToShortYears = std::min(capYears, std::max(0.05, cafYears));

        // Governing earliest failure mode for this component
        cr.governingLifeYears = cr.solderLifeYears;
        cr.dominantFailureMode = "Solder Thermal Fatigue";

        if (cr.vibLifeYears < cr.governingLifeYears) {
            cr.governingLifeYears = cr.vibLifeYears;
            cr.dominantFailureMode = "Vibration / Drop Fatigue";
        }
        if (cr.pthLifeYears < cr.governingLifeYears) {
            cr.governingLifeYears = cr.pthLifeYears;
            cr.dominantFailureMode = "PTH Via / Trace Crack";
        }
        if (cr.wearoutMttfYears < cr.governingLifeYears) {
            cr.governingLifeYears = cr.wearoutMttfYears;
            cr.dominantFailureMode = (cr.electricalDeratingRatio > 0.85) ? "Overstress Derating" : "Silicon Wearout";
        }
        if (cr.cafTimeToShortYears < cr.governingLifeYears) {
            cr.governingLifeYears = cr.cafTimeToShortYears;
            cr.dominantFailureMode = "CAF Dendrite Short";
        }

        cr.healthScorePct = std::clamp((cr.governingLifeYears / std::max(1.0, config.targetServiceYears)) * 100.0, 0.0, 100.0);

        rep.minSolderFatigueYears  = std::min(rep.minSolderFatigueYears,  cr.solderLifeYears);
        rep.minVibrationShockYears = std::min(rep.minVibrationShockYears, cr.vibLifeYears);
        rep.minPthTraceYears       = std::min(rep.minPthTraceYears,       cr.pthLifeYears);
        rep.minSemiWearoutYears    = std::min(rep.minSemiWearoutYears,    cr.wearoutMttfYears);
        rep.minCafMigrationYears   = std::min(rep.minCafMigrationYears,   cr.cafTimeToShortYears);

        rep.components.push_back(std::move(cr));
    }

    // Sort components so highest-risk (lowest lifetime) items appear first
    std::sort(rep.components.begin(), rep.components.end(),
              [](const ComponentReliabilityResult& a, const ComponentReliabilityResult& b) {
                  return a.governingLifeYears < b.governingLifeYears;
              });

    if (!rep.components.empty()) {
        rep.overallBoardLifeYears     = rep.components.front().governingLifeYears;
        rep.weakestComponent          = rep.components.front().componentName;
        rep.governingFailureMechanism = rep.components.front().dominantFailureMode;
    }

    // Generate 25-point Weibull survival curve R(t) = exp(-(t / eta)^beta)
    const double beta = 2.4; // Wearout shape parameter
    const double eta  = std::max(0.25, rep.overallBoardLifeYears * 1.15);
    const int pts = 25;
    rep.timeAxisYears.resize(pts);
    rep.survivalProbPct.resize(pts);
    for (int i = 0; i < pts; ++i) {
        double tYrs = (2.0 * config.targetServiceYears * i) / (pts - 1);
        rep.timeAxisYears[i]   = tYrs;
        rep.survivalProbPct[i] = 100.0 * std::exp(-std::pow(tYrs / eta, beta));
    }
    rep.boardReliabilityAtTargetPct = 100.0 * std::exp(-std::pow(config.targetServiceYears / eta, beta));

    return rep;
}
