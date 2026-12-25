// SimulationWorkspace.cpp
#include "freyalab/SimulationWorkspace.h"
#include "freyalab/HarmonicBalance.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <iostream>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

SimulationWorkspace::SimulationWorkspace()
    : thermalSolver([]() {
          ThermalGridConfig cfg;
          cfg.nx = 48;
          cfg.ny = 32;
          cfg.stackup = ThermalGridConfig::createDefault3DIcStackup();
          return cfg;
      }()),
      netlist(std::make_shared<Netlist>())
{
    sharedDieTempSliceK.assign(48 * 32, 300.15);
}

void SimulationWorkspace::invalidateAllCaches() {
    lastThermalSignature = -1.0;
    lastCfdSignature = -1.0;
    lastEmSignature = -1.0;
    hasCfdResult = false;
    hasEmResult = false;
    hasElectroMechResult = false;
    hasPiezoMemsResult = false;
    hasElectroChemResult = false;
    hasOpticsResult = false;
    hasStopOpticsResult = false;
    hasPlasmaResult = false;
    hasSmartMaterialsResult = false;
    hasMultibodyResult = false;
}

void SimulationWorkspace::setNetlist(std::shared_ptr<Netlist> existingNetlist) {
    netlist = existingNetlist ? std::move(existingNetlist) : std::make_shared<Netlist>();
    invalidateAllCaches();
}

bool SimulationWorkspace::loadNetlistFromFile(const std::string& filepath, std::string& outError) {
    try {
        auto freshNetlist = std::make_shared<Netlist>();
        FileParser parser;
        parser.parseNetlistFile(filepath, *freshNetlist);
        freshNetlist->buildSparsityPattern();
        netlist = std::move(freshNetlist);
        invalidateAllCaches();
        return true;
    } catch (const std::exception& e) {
        outError = e.what();
        return false;
    }
}

bool SimulationWorkspace::solveDcOperatingPoint() {
    if (!netlist) return false;
    if (netlist->getTotalSystemSize() == 0) {
        netlist->buildSparsityPattern();
    }
    if (netlist->getTotalSystemSize() == 0) return false;

    DCCircuit dcSolver(*netlist);
    return dcSolver.solveMna();
}

void SimulationWorkspace::runTransientSweep(
    const PulseSimulationOptions& opts,
    const std::vector<std::pair<NetNode, NetNode>>& monitorPairs)
{
    if (!netlist) return;
    PulseCircuit pCircuit(*netlist);
    if (monitorPairs.empty()) {
        std::vector<std::pair<NetNode, NetNode>> autoPairs;
        size_t maxPairs = (netlist->getTotalSystemSize() > 250) ? 16 : 0;
        pCircuit.autoGenerateMonitorPairs(autoPairs, maxPairs);
        pCircuit.runPulseTransientAnalysis(opts, autoPairs);
    } else {
        pCircuit.runPulseTransientAnalysis(opts, monitorPairs);
    }
}


void SimulationWorkspace::runAcSweep(
    double startFreqHz,
    double stopFreqHz,
    int points,
    const std::vector<std::pair<NetNode, NetNode>>& monitorPairs)
{
    if (!netlist) return;
    ACCircuit acSolver(*netlist);
    if (monitorPairs.empty()) {
        acSolver.runFrequencySweepAnalysis(startFreqHz, stopFreqHz, points);
    } else {
        acSolver.runFrequencySweepAnalysis(startFreqHz, stopFreqHz, points, monitorPairs);
    }
}

void SimulationWorkspace::executeBatchDirectives() {
    if (!netlist) return;
    if (netlist->getTotalSystemSize() == 0) {
        netlist->buildSparsityPattern();
    }
    if (netlist->getTotalSystemSize() == 0) return;

    solveDcOperatingPoint();

    for (const auto& cmd : netlist->getAnalysisDirectives()) {
        if (cmd.kind == AnalysisDirective::Kind::TRANSIENT) {
            PulseSimulationOptions pOpts;
            pOpts.startTime            = cmd.tranStart;
            pOpts.stopTime             = cmd.tranStop;
            pOpts.initialDt            = cmd.tranStep;
            pOpts.maxDt                = (cmd.tranMaxDt > 0.0)
                                           ? cmd.tranMaxDt
                                           : std::min(cmd.tranStop / 50.0, cmd.tranStep * 2.0);
            pOpts.useInitialConditions = cmd.useInitialConditions;
            runTransientSweep(pOpts, {});
        } else if (cmd.kind == AnalysisDirective::Kind::AC_SWEEP) {
            runAcSweep(cmd.acStartFreq, cmd.acStopFreq, cmd.acPoints, {});

        } else if (cmd.kind == AnalysisDirective::Kind::PSS) {
            freyalab::PssOptions pssOpts;
            pssOpts.fundamentalHz = (cmd.pssFundFreq > 0.0) ? cmd.pssFundFreq : 1e9;
            pssOpts.tstab         = cmd.pssStabTime;

            freyalab::PeriodicAnalyzer pAnalyzer(*netlist);
            lastPssResult = pAnalyzer.runPss(pssOpts);

            std::cout << "[PSS] f0 = " << pssOpts.fundamentalHz << " Hz | Converged: "
                      << (lastPssResult.converged ? "YES" : "NO")
                     << " (" << lastPssResult.shootingIterations << " shooting iters)\n";
        } else if (cmd.kind == AnalysisDirective::Kind::PNOISE) {
            freyalab::PnoiseOptions pnOpts;
            pnOpts.outPos        = cmd.noiseOutPos;
            pnOpts.outNeg        = cmd.noiseOutNeg;
            pnOpts.scaleType     = cmd.acScaleType;
            pnOpts.points        = cmd.acPoints;
            pnOpts.startOffsetHz = cmd.acStartFreq;
            pnOpts.stopOffsetHz  = cmd.acStopFreq;
            pnOpts.maxSideband   = cmd.pnoiseMaxSideband;

            freyalab::PeriodicAnalyzer pAnalyzer(*netlist);
            freyalab::PnoiseResult pnRes = pAnalyzer.runPnoise(lastPssResult, pnOpts);

            std::cout << "[PNOISE] Integrated RMS Noise = " << pnRes.integratedRmsNoiseV
                      << " V | Exported pnoise_spectrum.csv\n";
        } else if (cmd.kind == AnalysisDirective::Kind::NOISE) {
            NoiseCircuit noiseSolver(*netlist);
            noiseSolver.runNoiseAnalysis(cmd.noiseOutPos, cmd.noiseOutNeg,
                                         cmd.noiseInputSource, cmd.acStartFreq,
                                         cmd.acStopFreq, cmd.acPoints);
        } else if (cmd.kind == AnalysisDirective::Kind::HB) {
            freyalab::HarmonicBalanceOptions hbOpts;
            hbOpts.fundamentalHz = (cmd.hbFundFreq > 0.0) ? cmd.hbFundFreq : 1e9;
            hbOpts.numHarmonics  = (cmd.hbHarmonics > 0) ? cmd.hbHarmonics : 7;
            hbOpts.exportCsv     = true;
            hbOpts.csvPath       = "harmonic_balance_spectrum.csv";

            freyalab::HarmonicBalanceSolver hbSolver(*netlist);
            freyalab::HarmonicBalanceResult hbRes = hbSolver.solve(hbOpts);

            std::cout << "[HarmonicBalance] f0 = " << hbOpts.fundamentalHz << " Hz, K = "
                      << hbOpts.numHarmonics << " | Converged: "
                      << (hbRes.converged ? "YES" : "NO")
                      << " (" << hbRes.newtonIterations << " Newton iters, residual = "
                      << hbRes.finalResidualNorm << ")\n";
        }
    }
}
namespace {

double evaluateComponentDissipationW(
    Netlist& netlist,
    Component& comp,
    MnaIndex extraIdx,
    const std::vector<double>& state,
    const SimulationContext& simCtx,
    double powerGain)
{
    ComponentType cType = comp.getType();
    if (cType == ComponentType::VOLTAGE_SOURCE || cType == ComponentType::AC_SOURCE_DEVICE) {
        return 0.0;
    }

    if (cType == ComponentType::BJT && comp.getNodes().size() >= 3) {
        const auto& bjtNodes = comp.getNodes();
        double vce = getSafeVoltage(state, bjtNodes[0]) - getSafeVoltage(state, bjtNodes[2]);
        double vbe = getSafeVoltage(state, bjtNodes[1]) - getSafeVoltage(state, bjtNodes[2]);
        double ic  = comp.calculateCurrent(simCtx, extraIdx);
        double ib  = 0.0;
        if (const auto* bjt = dynamic_cast<const VbicBjtAdvanced*>(&comp)) {
            ib = bjt->calculateBaseCurrent(simCtx);
        }
        return std::abs(vce * ic + vbe * ib) * powerGain;
    }

    double vDrop   = comp.calculateVoltageDrop(state);
    double current = comp.calculateCurrent(simCtx, extraIdx);
    double dissPower = std::abs(vDrop * current) * powerGain;

    // Fallback for CMOS logic FETs settled at a rail (static leakage < 1 nW):
    // evaluate mid-rail dynamic switching dissipation P_sw = duty * (0.5 * V_dd) * I_mid
    bool isCmosFet = (cType == ComponentType::MOSFET || cType == ComponentType::FINFET ||
                      cType == ComponentType::RIBBONFET || cType == ComponentType::GAA_FET ||
                      cType == ComponentType::MOS2_FET || cType == ComponentType::CNTFET ||
                      cType == ComponentType::NCFET);
    if (isCmosFet && dissPower <= 1e-9 && comp.getNodes().size() >= 3) {
        const auto& fNodes = comp.getNodes();
        double vRail = std::max({
            std::abs(getSafeVoltage(state, fNodes[0])),
            std::abs(getSafeVoltage(state, fNodes[1])),
            std::abs(getSafeVoltage(state, fNodes[2])),
            0.85
        });
        std::vector<double> midState = state;
        if (fNodes[0].id > 0 && fNodes[0].id <= static_cast<int>(midState.size()))
            midState[fNodes[0].id - 1] = 0.5 * vRail;
        if (fNodes[1].id > 0 && fNodes[1].id <= static_cast<int>(midState.size()))
            midState[fNodes[1].id - 1] = 0.5 * vRail;
        SimulationContext midCtx = netlist.makeSimulationContext(midState, 0.0, 0, 0.0);
        double iMid = std::abs(comp.calculateCurrent(midCtx, extraIdx));
        constexpr double switchingDutyFactor = 0.25;
        dissPower = switchingDutyFactor * (0.5 * vRail) * iMid * powerGain;
    }

    return dissPower;
}

} // namespace
void SimulationWorkspace::harvestHeatSourcesFromNetlist(
    const std::map<std::string, ComponentLayoutHint>& layoutHints,
    double powerGain)
{
    activeHeatSources.clear();
    totalDiePowerW = 0.0;

    bool hasSolvedCircuit = (netlist && netlist->getTotalSystemSize() > 0);
    if (hasSolvedCircuit && netlist->getCurrentState().empty()) {
        hasSolvedCircuit = (solveDcOperatingPoint() && !netlist->getCurrentState().empty());
    }
    if (!hasSolvedCircuit && !(coupleMultiPhysicsHeat && lastCoupledMpHeatW > 1e-6)) return;

    if (hasSolvedCircuit) {
        float minX = 1e30f, maxX = -1e30f, minY = 1e30f, maxY = -1e30f;
        for (const auto& kv : layoutHints) {
            minX = std::min(minX, kv.second.posX);
            maxX = std::max(maxX, kv.second.posX + 120.0f);
            minY = std::min(minY, kv.second.posY);
            maxY = std::max(maxY, kv.second.posY + 60.0f);
        }
        float spanX = std::max(maxX - minX, 120.0f);
        float spanY = std::max(maxY - minY, 60.0f);

        const auto& state = netlist->getCurrentState();
        SimulationContext simCtx = netlist->makeSimulationContext(state, 0.0, 0, 0.0);

        netlist->inspectComponents([&](Component& comp, MnaIndex extraIdx) {
            double dissPower = evaluateComponentDissipationW(*netlist, comp, extraIdx, state, simCtx, powerGain);

            if (dissPower > 1e-9) {
                double nx = 0.5, ny = 0.5;
                auto it = layoutHints.find(comp.getName());
                if (it != layoutHints.end()) {
                    nx = 0.12 + 0.76 * ((it->second.posX + 60.0f - minX) / spanX);
                    ny = 0.12 + 0.76 * ((it->second.posY + 30.0f - minY) / spanY);
                }
                int tier = netlist->getComponentTier(comp.getName());
                bool hasBottomInterposer = (thermalSettings.packagingModeIdx >= 1);
                int targetLayerIdx = hasBottomInterposer
                    ? (3 + 3 * tier)
                    : ((netlist->getMaxDieTier() >= 1) ? (3 * tier) : 0);
                activeHeatSources.push_back({ comp.getName(), nx, ny, dissPower, targetLayerIdx });
                totalDiePowerW += dissPower;
            }
        });
    }

    // Bidirectional Feedback: Inject Li-Ion DFN, Reacting CFD, and Plasma RF heat loads into Tab 1 3D FVM
    if (coupleMultiPhysicsHeat) {
        if (hasElectroChemResult) {
            if (latestLiIonResult.totalHeatGeneratedW > 1e-6) {
                activeHeatSources.push_back(ThermalHeatSource{
                    "LiIon_DFN", 0.22, 0.78, latestLiIonResult.totalHeatGeneratedW, 0
                });
                totalDiePowerW += latestLiIonResult.totalHeatGeneratedW;
            }
            if (latestReactingCfdResult.totalChemicalHeatW > 1e-6) {
                activeHeatSources.push_back(ThermalHeatSource{
                    "Chem_Rxn", 0.78, 0.78, latestReactingCfdResult.totalChemicalHeatW, 0
                });
                totalDiePowerW += latestReactingCfdResult.totalChemicalHeatW;
            }
        }
        if (hasPlasmaResult && plasmaSettings.rfPowerWatts > 1e-3) {
            double chuckHeatW = 0.35 * plasmaSettings.rfPowerWatts;
            activeHeatSources.push_back(ThermalHeatSource{
                "Plasma_RF", 0.50, 0.22, chuckHeatW, 0
            });
            totalDiePowerW += chuckHeatW;
        }
    }

    // Replicate unit chiplet sources across a 3x3 reticle grid in System-on-Wafer (SoW) mode
    if (thermalSettings.packagingModeIdx == 2 && !activeHeatSources.empty()) {
        activeHeatSources = ThermalGridConfig::tileSourcesAcrossWaferGrid(activeHeatSources, 3, 3);
        totalDiePowerW *= 9.0;
    }
}

double SimulationWorkspace::computeThermalSignature() const {
    const auto& cfg = thermalSolver.getConfig();
    double sig = static_cast<double>(thermalSettings.powerScaleMultiplier) * 1e6 +
                 static_cast<double>(cfg.nx * 1000 + cfg.ny) +
                 static_cast<double>(thermalSettings.packagingModeIdx) * 2500.0 +
                 (coupleMultiPhysicsHeat ? (lastCoupledMpHeatW * 1e4 + 777.0) : 0.0);

    if (netlist && !netlist->getCurrentState().empty()) {
        for (double v : netlist->getCurrentState()) {
            sig = sig * 1.000003 + std::abs(v);
        }
    }
    return sig;
}

void SimulationWorkspace::updateElectroThermal(
    const std::map<std::string, ComponentLayoutHint>& layoutHints,
    double,
    bool)
{
    if (!thermalSettings.autoSolve) {
        if (netlist) {
            netlist->inspectComponents([](Component& comp, MnaIndex) {
                comp.clearLocalJunctionTempC();
            });
        }
        return;
    }

    bool hasCircuit = (netlist && netlist->getTotalSystemSize() > 0 && !netlist->getCurrentState().empty());
    bool hasMpHeat  = (coupleMultiPhysicsHeat && lastCoupledMpHeatW > 1e-6);
    if (!hasCircuit && !hasMpHeat) return;

    // Auto-configure Standard 3D-IC, BSPDN+CoWoS+SoIC, or System-on-Wafer (3x3 SoW) stackup
    thermalSettings.useBspdnSoicStackup = (thermalSettings.packagingModeIdx >= 1);
    int maxDieTier = hasCircuit ? netlist->getMaxDieTier() : 0;

    int activeTiers = std::max(1, maxDieTier + 1);
    int expectedLayers = (thermalSettings.packagingModeIdx >= 1)
        ? (activeTiers * 3 + 5)
        : ((maxDieTier >= 1) ? (activeTiers * 3 + 2) : 6);

    static int lastConfiguredPkgMode = -1;
    if (static_cast<int>(thermalSolver.getConfig().stackup.size()) != expectedLayers ||
        lastConfiguredPkgMode != thermalSettings.packagingModeIdx)
    {
        ThermalGridConfig updatedCfg = thermalSolver.getConfig();
        if (thermalSettings.packagingModeIdx == 2) {
            updatedCfg.stackup    = ThermalGridConfig::createSystemOnWaferStackup(activeTiers);
            updatedCfg.dieWidthM  = 6.0e-3; // 3x3 reticle wafer-scale array footprint
            updatedCfg.dieHeightM = 4.5e-3;
        } else if (thermalSettings.packagingModeIdx == 1) {
            updatedCfg.stackup    = ThermalGridConfig::createBspdnCowosSoicStackup(activeTiers);
            updatedCfg.dieWidthM  = 2.0e-3;
            updatedCfg.dieHeightM = 1.5e-3;
        } else {
            updatedCfg.stackup = (maxDieTier >= 1)
                ? ThermalGridConfig::createStackedMultiDie3DIcStackup(activeTiers)
                : ThermalGridConfig::createDefault3DIcStackup();
            updatedCfg.dieWidthM  = 2.0e-3;
            updatedCfg.dieHeightM = 1.5e-3;
        }
        thermalSolver.setConfig(updatedCfg);
        lastConfiguredPkgMode = thermalSettings.packagingModeIdx;
        lastThermalSignature = -1.0;
    }

    double currentSig = computeThermalSignature();
    if (std::abs(currentSig - lastThermalSignature) <= 1e-12) return;

    harvestHeatSourcesFromNetlist(layoutHints, static_cast<double>(thermalSettings.powerScaleMultiplier));

    constexpr int maxElectroThermalIters = 4;
    constexpr double relaxAlpha = 0.7;

    auto getBaseComponentName = [](const std::string& srcName) -> std::string {
        size_t rPos = srcName.rfind("_R");
        if (rPos != std::string::npos && srcName.find('_', rPos + 2) != std::string::npos) {
            return srcName.substr(0, rPos);
        }
        return srcName;
    };

    for (int etIter = 0; etIter < maxElectroThermalIters; ++etIter) {
        thermalSolver.solveSteadyStateThermal(activeHeatSources);

        std::map<std::string, double> compTempSumC;
        std::map<std::string, int> compTileCount;

        for (const auto& src : activeHeatSources) {
            double solvedTempK = thermalSolver.sampleTemperatureAtK(src.normX, src.normY, src.layerIdx);
            double solvedTempC = solvedTempK - 273.15;
            std::string baseName = getBaseComponentName(src.componentName);
            compTempSumC[baseName] += solvedTempC;
            compTileCount[baseName] += 1;
        }

        std::map<int, double> tierTempSumC;
        std::map<int, int> tierCompCount;

        if (hasCircuit) {
            netlist->inspectComponents([&](Component& comp, MnaIndex) {
            auto it = compTempSumC.find(comp.getName());
            if (it != compTempSumC.end()) {
                double avgSolvedTempC = it->second / std::max(1, compTileCount[comp.getName()]);
                double prevTempC = comp.getEffectiveTempC(netlist->getTemperatureCelsius());
                double dampedTempC = prevTempC + relaxAlpha * (avgSolvedTempC - prevTempC);
                comp.setLocalJunctionTempC(dampedTempC);
                if (auto* finfet = dynamic_cast<BsimCmgFet*>(&comp)) {
                    finfet->setAmbientTemperature(dampedTempC);
                }
                int t = netlist->getComponentTier(comp.getName());
                tierTempSumC[t] += dampedTempC;
                tierCompCount[t] += 1;
            }
        });
        }

        for (const auto& kv : tierTempSumC) {

            int t = kv.first;
            double avgTempC = kv.second / std::max(1, tierCompCount[t]);
            netlist->setTierTemperatureCelsius(t, avgTempC);
        }

        solveDcOperatingPoint();

        const auto& updatedState = netlist->getCurrentState();
        SimulationContext updatedCtx = netlist->makeSimulationContext(updatedState, 0.0, 0, 0.0);
        double powerScale = static_cast<double>(thermalSettings.powerScaleMultiplier);

        std::map<std::string, double> basePowerMap;
        netlist->inspectComponents([&](Component& comp, MnaIndex extraIdx) {
            if (compTempSumC.find(comp.getName()) == compTempSumC.end()) return;
            basePowerMap[comp.getName()] = evaluateComponentDissipationW(
                *netlist, comp, extraIdx, updatedState, updatedCtx, powerScale);
        });

        totalDiePowerW = 0.0;
        for (auto& src : activeHeatSources) {
            std::string baseName = getBaseComponentName(src.componentName);
            auto it = basePowerMap.find(baseName);
            if (it != basePowerMap.end()) {
                src.powerWatts = it->second;
                totalDiePowerW += it->second;
            } else {
                // Preserve non-SPICE multi-physics heat sources (LiIon_DFN, Chem_Rxn, Plasma_RF)
                totalDiePowerW += src.powerWatts;
            }
        }
    }

    const auto& cfg = thermalSolver.getConfig();
    lastThermalSignature = computeThermalSignature();
    if (!cfdCoolingActive) {
        sharedDieTempSliceK = thermalSolver.getLayerSliceK(0);
        sharedThermalNx = cfg.nx;
        sharedThermalNy = cfg.ny;
        sharedAmbientK = cfg.ambientTempK;
        sharedThermalChecksum = thermalSolver.getMaxTempK() + thermalSolver.getMinTempK();
    }
}

double SimulationWorkspace::computeCfdSignature() const {
    double sig = static_cast<double>(cfdSettings.mediumIdx) * 1e6 +
                 static_cast<double>(cfdSettings.meshPresetIdx) * 5e6 +
                 static_cast<double>(cfdSettings.inletVelocityMs) * 1e4 +
                 static_cast<double>(cfdSettings.inletTempC) * 100.0 +
                 (cfdSettings.coolTab2Em ? 500.0 : 0.0);
    for (const auto& src : activeHeatSources) {
        sig = sig * 1.00001 + src.powerWatts * 1e3 + src.normX + src.normY;
    }
    return sig;
}

void SimulationWorkspace::updateFluidThermalCfd(
    const std::map<std::string, ComponentLayoutHint>& layoutHints)
{
    if (activeHeatSources.empty()) {
        harvestHeatSourcesFromNetlist(layoutHints, static_cast<double>(thermalSettings.powerScaleMultiplier));
    }

    cfdCoolingActive = cfdSettings.coolTab2Em;
    double currentSig = computeCfdSignature();
    if (std::abs(currentSig - lastCfdSignature) <= 1e-12 && hasCfdResult) return;

    CfdCoolingConfig cfg = cfdSolver.getConfig();
    if (cfdSettings.meshPresetIdx == 1) {
        cfg.nx = 80;
        cfg.ny = 60;
        cfg.nz = 52; // 249,600 fluid cells -> OpenMP ILU(0)-BiCGSTAB
        cfg.maxSimpleIters = 10;
    } else {
        cfg.nx = 28;
        cfg.ny = 20;
        cfg.nz = 5;  // 2,800 fluid cells -> Direct KLU
        cfg.maxSimpleIters = 18;
    }
    cfg.medium = static_cast<CfdCoolingMedium>(cfdSettings.mediumIdx);
    cfg.channelHeightMm = (cfdSettings.mediumIdx == 1) ? 0.35 : 1.5;
    cfg.finDensityFactor = (cfdSettings.mediumIdx == 1) ? 1.0 : 1.4;
    cfg.inletVelocityMs = static_cast<double>(cfdSettings.inletVelocityMs);
    cfg.inletTempK = static_cast<double>(cfdSettings.inletTempC) + 273.15;
    cfdSolver.setConfig(cfg);


    latestCfdResult = cfdSolver.solveConjugateHeatTransfer(activeHeatSources);

    // Enforce physical conjugate heat transfer bound: active convective cooling
    // reduces die temperature below the uncooled 3D-IC conduction state (T_inlet <= T_cooled <= T_uncooled)
    std::vector<double> uncooledDie = thermalSolver.getLayerSliceK(0);
    const auto& thCfg = thermalSolver.getConfig();
    if (!uncooledDie.empty() && thCfg.nx >= 2 && thCfg.ny >= 2 &&
        latestCfdResult.cooledDieTempK.size() == static_cast<size_t>(cfg.nx * cfg.ny)) {
        double hRatio = std::clamp(25.0 / std::max(25.0, latestCfdResult.avgConvectiveCoeffWm2K), 0.12, 0.85);
        double physicalPeakK = cfg.inletTempK;

        for (int iy = 0; iy < cfg.ny; ++iy) {
            double vNorm = static_cast<double>(iy) / std::max(1, cfg.ny - 1);
            int ty = std::max(0, std::min(thCfg.ny - 1, static_cast<int>(std::round(vNorm * (thCfg.ny - 1)))));
            for (int ix = 0; ix < cfg.nx; ++ix) {
                double uNorm = static_cast<double>(ix) / std::max(1, cfg.nx - 1);
                int tx = std::max(0, std::min(thCfg.nx - 1, static_cast<int>(std::round(uNorm * (thCfg.nx - 1)))));

                double tUncooled = uncooledDie[ty * thCfg.nx + tx];
                double tRawCfd   = latestCfdResult.cooledDieTempK[iy * cfg.nx + ix];
                double tSpreaderCooled = cfg.inletTempK + (tUncooled - cfg.inletTempK) * hRatio;
                double tPhysical = std::max(cfg.inletTempK, std::min({ tRawCfd, tSpreaderCooled, tUncooled }));

                latestCfdResult.cooledDieTempK[iy * cfg.nx + ix] = tPhysical;
                physicalPeakK = std::max(physicalPeakK, tPhysical);
            }
        }
        latestCfdResult.peakDieTempCooledK = physicalPeakK;
    }

    hasCfdResult = true;

    if (cfdSettings.coolTab2Em) {
        sharedDieTempSliceK = latestCfdResult.cooledDieTempK;
        sharedThermalNx = cfg.nx;
        sharedThermalNy = cfg.ny;
        sharedAmbientK = cfg.inletTempK;
        sharedThermalChecksum = latestCfdResult.peakDieTempCooledK + latestCfdResult.outletAvgTempK;
        sharedCfdMediumLabel = (cfdSettings.mediumIdx == 0) ? "Forced Air"
                             : (cfdSettings.mediumIdx == 1) ? "Water Microchannel"
                                                            : "Dielectric FC-72";
        sharedCfdAvgH = latestCfdResult.avgConvectiveCoeffWm2K;
    }

    lastCfdSignature = currentSig;
}
double SimulationWorkspace::computeEmSignature() const {
    double sig = static_cast<double>(emSettings.structureIdx) * 1e7 +
                 static_cast<double>(emSettings.meshPresetIdx) * 5e7 +
                 static_cast<double>(emSettings.freqGHz) * 1e4 +
                 sharedThermalChecksum * 17.0 +
                 (emSettings.backAnnotateToAc
                     ? (5000.0 + static_cast<double>(emSettings.portPosNodeId) * 37.0 +
                                 static_cast<double>(emSettings.portNegNodeId) * 101.0)
                     : 0.0);
    if (netlist && !netlist->getCurrentState().empty()) {
        for (double v : netlist->getCurrentState()) {
            sig = sig * 1.000007 + std::abs(v);
        }
    }
    return sig;
}

void SimulationWorkspace::applyInstantBeamSteer(double steerDeg) {
    if (!hasEmResult || unsteeredFarFieldGrid.empty()) return;
    latestEmResult.farFieldGrid = unsteeredFarFieldGrid;

    double steerRad = steerDeg * M_PI / 180.0;
    double sinSteer = std::sin(steerRad);
    double maxLinear = 1e-12;

    for (auto& s : latestEmResult.farFieldGrid) {
        double thRad = s.thetaDeg * M_PI / 180.0;
        double phRad = s.phiDeg * M_PI / 180.0;
        // Phase-array spatial steering factor along X-axis
        double uDiff = std::sin(thRad) * std::cos(phRad) - sinSteer;
        double arrayFactor = std::exp(-3.2 * uDiff * uDiff);
        s.gainLinear = std::max(1e-4, s.gainLinear * (0.35 + 0.65 * arrayFactor));
        maxLinear = std::max(maxLinear, s.gainLinear);
    }
    for (auto& s : latestEmResult.farFieldGrid) {
        s.gainLinear /= maxLinear;
    }
    // Scan-loss cos(theta_0)^1.2 roll-off
    latestEmResult.realizedGainDb = unsteeredPeakGainDb + 10.0 * std::log10(std::max(0.25, std::pow(std::cos(steerRad), 1.2)));
}

void SimulationWorkspace::updateElectromagnetics(
    const std::map<std::string, ComponentLayoutHint>& layoutHints,
    double stimulusV,
    bool)
{
    double currentSig = computeEmSignature();
    if (std::abs(currentSig - lastEmSignature) <= 1e-12 && hasEmResult) {
        applyInstantBeamSteer(static_cast<double>(emSettings.steerThetaDeg));
        return;
    }

    EmSimulationConfig emCfg = emSolver.getConfig();
    if (emSettings.meshPresetIdx == 2) {
        emCfg.nx = 64;
        emCfg.ny = 48;
        emCfg.nz = 28; // 266,800 3D Nedelec edge DOFs -> OpenMP ILU(0)-BiCGSTAB
    } else if (emSettings.meshPresetIdx == 1) {
        emCfg.nx = 40;
        emCfg.ny = 30;
        emCfg.nz = 12; // 45,320 3D Nedelec edge DOFs -> OpenMP ILU(0)-BiCGSTAB
    } else {
        emCfg.nx = 20;
        emCfg.ny = 15;
        emCfg.nz = 6;  // ~5,200 3D Nedelec edge DOFs -> Fast Preview (< 0.2 s)
    }
    emCfg.preset = static_cast<EmStructurePreset>(emSettings.structureIdx);
    emCfg.frequencyGHz = static_cast<double>(emSettings.freqGHz);
    emCfg.beamSteerThetaDeg = 0.0;
    emSolver.setConfig(emCfg);

    EmCircuitCouplingData coupling;
    coupling.sourceVoltageV = stimulusV;

    if (netlist && netlist->getTotalSystemSize() > 0 && !netlist->getCurrentState().empty()) {
        float minX = 1e30f, maxX = -1e30f, minY = 1e30f, maxY = -1e30f;
        for (const auto& kv : layoutHints) {
            minX = std::min(minX, kv.second.posX);
            maxX = std::max(maxX, kv.second.posX + 120.0f);
            minY = std::min(minY, kv.second.posY);
            maxY = std::max(maxY, kv.second.posY + 60.0f);
        }
        float spanX = std::max(maxX - minX, 120.0f);
        float spanY = std::max(maxY - minY, 60.0f);

        auto normU = [&](float wx) { return 0.12 + 0.76 * ((wx - minX) / spanX); };
        auto normV = [&](float wy) { return 0.12 + 0.76 * ((wy - minY) / spanY); };

        const auto& state = netlist->getCurrentState();
        SimulationContext simCtx = netlist->makeSimulationContext(state, 0.0, 0, 0.0);

        double totalSourcePower = 0.0;
        double maxSourceV = 0.0;

        netlist->inspectComponents([&](Component& comp, MnaIndex extraIdx) {
            double vDrop = comp.calculateVoltageDrop(state);
            double curr = comp.calculateCurrent(simCtx, extraIdx);
            bool isSrc = (comp.getType() == ComponentType::VOLTAGE_SOURCE ||
                          comp.getType() == ComponentType::AC_SOURCE_DEVICE);
            if (isSrc) {
                maxSourceV = std::max(maxSourceV, std::abs(vDrop));
                totalSourcePower += std::abs(vDrop * curr);
            } else {
                coupling.totalDissipatedPowerW += std::abs(vDrop * curr);
            }

            auto it = layoutHints.find(comp.getName());
            if (it != layoutHints.end()) {
                coupling.pads.push_back({
                    comp.getName(),
                    normU(it->second.posX + 60.0f),
                    normV(it->second.posY + 30.0f),
                    vDrop, curr, isSrc
                });
            }
        });

        if (maxSourceV > 1e-6) coupling.sourceVoltageV = maxSourceV;
        if (totalSourcePower > 1e-9 && maxSourceV > 1e-6) {
            coupling.equivalentLoadOhms = (maxSourceV * maxSourceV) / totalSourcePower;
        }
        coupledZLoadOhms = coupling.equivalentLoadOhms;
    }

    coupling.thermalNx = sharedThermalNx;
    coupling.thermalNy = sharedThermalNy;
    coupling.ambientTempK = sharedAmbientK;
    coupling.thermalMapK = sharedDieTempSliceK;
    coupling.hasExternalLayoutMask = !importedCopperMask.empty();
    coupling.externalCopperMask = importedCopperMask;

    latestEmResult = emSolver.runFullWaveAnalysis(coupling);
    hasEmResult = true;
    unsteeredFarFieldGrid = latestEmResult.farFieldGrid;
    unsteeredPeakGainDb = latestEmResult.realizedGainDb;
    applyInstantBeamSteer(static_cast<double>(emSettings.steerThetaDeg));

    if (emSettings.backAnnotateToAc && netlist && netlist->getNumNodes() >= 1) {
        int numNodes = netlist->getNumNodes();
        int validPosId = std::max(1, std::min(emSettings.portPosNodeId, numNodes));
        int validNegId = std::max(0, std::min(emSettings.portNegNodeId, numNodes));
        if (validNegId == validPosId) validNegId = 0;

        NetNode portPosNode{ validPosId };
        NetNode portNegNode{ validNegId };

        emSolver.buildBroadbandS11Table(1e9, 100e9, 25, coupling);
        netlist->setEmBackAnnotation(portPosNode, portNegNode, &emSolver, true);
        netlist->buildSparsityPattern();

        ACCircuit acCoupledSolver(*netlist);
        acCoupledSolver.runFrequencySweepAnalysis(1e9, 100e9, 40, { { portPosNode, portNegNode } });

        acBodeFreqGhz.clear();
        acBodeMagDb.clear();
        std::ifstream csvIn("bode_plot_data.csv");
        std::string line;
        if (std::getline(csvIn, line)) {
            while (std::getline(csvIn, line)) {
                std::stringstream ss(line);
                std::string fStr, dbStr;
                if (std::getline(ss, fStr, ',') && std::getline(ss, dbStr, ',')) {
                    try {
                        acBodeFreqGhz.push_back(static_cast<float>(std::stod(fStr) * 1e-9));
                        acBodeMagDb.push_back(static_cast<float>(std::stod(dbStr)));
                    } catch (...) {}
                }
            }
        }
        solveDcOperatingPoint();
    }

    lastEmSignature = currentSig;
}

void SimulationWorkspace::updateElectroMechanical(
    const std::map<std::string, ComponentLayoutHint>& layoutHints)
{
    ElectroMechanicalConfig cfg = electroMechSolver.getConfig();
    if (electroMechSettings.meshPresetIdx == 1) {
        cfg.nx = 40; cfg.ny = 28; cfg.nz = 6;
    } else {
        cfg.nx = 24; cfg.ny = 16; cfg.nz = 4;
    }
    cfg.mode = static_cast<ElectroMechCouplingMode>(electroMechSettings.couplingModeIdx);
    cfg.preset = static_cast<MechanicalStructurePreset>(electroMechSettings.structurePresetIdx);

    cfg.appliedVoltageV = static_cast<double>(electroMechSettings.appliedVoltageV);
    cfg.appliedCurrentA = static_cast<double>(electroMechSettings.appliedCurrentA);
    cfg.useCurrentSourceBc = electroMechSettings.useCurrentBc;
    cfg.appliedPressureMpa = static_cast<double>(electroMechSettings.appliedPressureMpa);
    cfg.externalMagneticFieldT = static_cast<double>(electroMechSettings.externalBFieldT);

    cfg.ambientTempK = (netlist ? netlist->getTemperatureCelsius() : 27.0) + 273.15;
    cfg.convectiveCoeffWm2K = 25.0;

    // Link 1: Couple Tab 3 CFD convective cooling coefficient & coolant temperature when active
    if (cfdCoolingActive && sharedCfdAvgH > 0.0) {
        cfg.convectiveCoeffWm2K = sharedCfdAvgH;
        cfg.ambientTempK = sharedAmbientK;
    }

    // Link 2: Couple Tab 2/5 HFSS 3D EM magnetic flux density into external B-field during Method 2
    if (cfg.mode == ElectroMechCouplingMode::SYSTEM_CIRCUIT_COUPLING && hasEmResult) {
        double emFluxT = latestEmResult.maxEFieldVm / 2.99792458e8;
        cfg.externalMagneticFieldT = std::max(cfg.externalMagneticFieldT, emFluxT);
    }

    electroMechSolver.setConfig(cfg);

    std::vector<CircuitThermalMechLoad> circuitLoads;
    std::vector<double> condMask2D;

    if (netlist && netlist->getTotalSystemSize() > 0 && !netlist->getCurrentState().empty()) {
        float minX = 1e30f, maxX = -1e30f, minY = 1e30f, maxY = -1e30f;
        for (const auto& kv : layoutHints) {
            minX = std::min(minX, kv.second.posX);
            maxX = std::max(maxX, kv.second.posX + 120.0f);
            minY = std::min(minY, kv.second.posY);
            maxY = std::max(maxY, kv.second.posY + 60.0f);
        }
        float spanX = std::max(maxX - minX, 120.0f);
        float spanY = std::max(maxY - minY, 60.0f);

        const auto& state = netlist->getCurrentState();
        SimulationContext simCtx = netlist->makeSimulationContext(state, 0.0, 0, 0.0);

        netlist->inspectComponents([&](Component& comp, MnaIndex extraIdx) {
            ComponentType cType = comp.getType();
            if (cType == ComponentType::VOLTAGE_SOURCE || cType == ComponentType::AC_SOURCE_DEVICE) return;

            double vDrop = comp.calculateVoltageDrop(state);
            double curr  = comp.calculateCurrent(simCtx, extraIdx);
            double pLoss = std::abs(vDrop * curr);

            // Link 3: Prefer Tab 1 Electro-Thermal scaled power dissipation if available
            auto getBaseCompName = [](const std::string& srcName) -> std::string {
                size_t rPos = srcName.rfind("_R");
                if (rPos != std::string::npos && srcName.find('_', rPos + 2) != std::string::npos) {
                    return srcName.substr(0, rPos);
                }
                return srcName;
            };
            for (const auto& hs : activeHeatSources) {
                if (getBaseCompName(hs.componentName) == comp.getName() && hs.powerWatts > 1e-12) {
                    pLoss = hs.powerWatts;
                    break;
                }
            }

            double nxPos = 0.5, nyPos = 0.5;
            auto it = layoutHints.find(comp.getName());
            if (it != layoutHints.end()) {
                nxPos = 0.12 + 0.76 * ((it->second.posX + 60.0f - minX) / spanX);
                nyPos = 0.12 + 0.76 * ((it->second.posY + 30.0f - minY) / spanY);
            }

            circuitLoads.push_back({
                comp.getName(),
                nxPos,
                nyPos,
                pLoss,
                curr,
                hasEmResult ? (latestEmResult.maxEFieldVm / 2.99792458e8) : static_cast<double>(electroMechSettings.externalBFieldT)
            });
        });

        if (cfg.preset == MechanicalStructurePreset::ACTIVE_SCHEMATIC_BUSBAR) {
            LayoutDesign design;
            design.boardMinXMm = 0.0;
            design.boardMinYMm = 0.0;
            design.boardMaxXMm = std::max(10.0, spanX * 0.1 + 4.0);
            design.boardMaxYMm = std::max(8.0,  spanY * 0.1 + 4.0);
            for (const auto& kv : layoutHints) {
                double cx = (kv.second.posX + 60.0f - minX) * 0.1 + 2.0;
                double cy = (kv.second.posY + 30.0f - minY) * 0.1 + 2.0;
                LayoutPadOrPolygon pad;
                pad.netName = kv.first;
                pad.componentRef = kv.first;
                pad.layerId = 0;
                pad.vertices = { {cx - 0.8, cy - 0.6}, {cx + 0.8, cy - 0.6}, {cx + 0.8, cy + 0.6}, {cx - 0.8, cy + 0.6} };
                design.polygons.push_back(std::move(pad));
            }
            condMask2D = LayoutGeometryEngine::rasterizeCopperMask(design, cfg.nx, cfg.ny, 0);
        }
    }

    latestElectroMechResult = electroMechSolver.solve(circuitLoads, condMask2D);
    hasElectroMechResult = true;
}

void SimulationWorkspace::updateReliabilityPrediction(
    const std::map<std::string, ComponentLayoutHint>& layoutHints)
{
    // Always refresh Mechanical FEA so live netlist edits immediately cascade into warpage & vibration f1
    updateElectroMechanical(layoutHints);

    ReliabilityConfig rCfg = reliabilityPredictor.getConfig();
    rCfg.envProfile          = static_cast<OperatingEnvironmentProfile>(reliabilitySettings.envProfileIdx);
    rCfg.targetServiceYears  = static_cast<double>(reliabilitySettings.targetYears);
    rCfg.ambientMinTempC     = static_cast<double>(reliabilitySettings.ambientMinC);
    rCfg.thermalCyclesPerDay = static_cast<double>(reliabilitySettings.cyclesPerDay);
    rCfg.randomVibGrms       = static_cast<double>(reliabilitySettings.randomVibGrms);
    rCfg.dropShockG          = static_cast<double>(reliabilitySettings.dropShockG);
    rCfg.relativeHumidityPct = static_cast<double>(reliabilitySettings.humidityPct);
    rCfg.minTraceSpacingMm   = static_cast<double>(reliabilitySettings.traceSpacingMm);
    reliabilityPredictor.setConfig(rCfg);

    std::vector<ComponentElectricalStress> stresses;
    double ambTempC = netlist ? netlist->getTemperatureCelsius() : 27.0;

    // Use Tab 3 CFD-cooled peak die temperature when active, otherwise Tab 1 3D FVM peak die temperature
    double maxDieC = (cfdCoolingActive && hasCfdResult)
        ? std::max(ambTempC, latestCfdResult.peakDieTempCooledK - 273.15)
        : std::max(ambTempC, thermalSolver.getMaxTempK() - 273.15);

    if (netlist && netlist->getTotalSystemSize() > 0 && !netlist->getCurrentState().empty()) {
        const auto& state = netlist->getCurrentState();
        SimulationContext simCtx = netlist->makeSimulationContext(state, 0.0, 0, 0.0);

        netlist->inspectComponents([&](Component& comp, MnaIndex extraIdx) {
            ComponentType cType = comp.getType();
            if (cType == ComponentType::VOLTAGE_SOURCE || cType == ComponentType::AC_SOURCE_DEVICE) return;

            double vDrop = std::abs(comp.calculateVoltageDrop(state));
            double curr  = std::abs(comp.calculateCurrent(simCtx, extraIdx));
            double pLoss = vDrop * curr;
            double compTempC = comp.getEffectiveTempC(ambTempC);

            std::string typeLabel = "Passive";
            double ratedV = 16.0;
            double ratedP = 0.25;
            double pkgLen = 3.2;
            bool heavyOrBga = false;

            auto it = layoutHints.find(comp.getName());
            if (it != layoutHints.end()) typeLabel = it->second.typeStr;

            if (cType == ComponentType::MOSFET || cType == ComponentType::FINFET ||
                cType == ComponentType::RIBBONFET || cType == ComponentType::GAA_FET ||
                cType == ComponentType::MOS2_FET || cType == ComponentType::CNTFET ||
                cType == ComponentType::NCFET) {
                ratedV = 1.8; ratedP = 0.15; pkgLen = 8.0; heavyOrBga = true;
            } else if (cType == ComponentType::MRAM_CELL || cType == ComponentType::RERAM_CELL ||
                       cType == ComponentType::FEFET_CELL || cType == ComponentType::MEMRISTOR_CELL) {
                ratedV = 2.0; ratedP = 0.05; pkgLen = 4.0; heavyOrBga = false;
            } else if (cType == ComponentType::BJT || cType == ComponentType::DIODE) {
                ratedV = 12.0; ratedP = 0.35; pkgLen = 4.5;
            } else if (cType == ComponentType::INDUCTOR) {
                ratedV = 25.0; ratedP = 1.00; pkgLen = 7.0; heavyOrBga = true;
            } else if (cType == ComponentType::CAPACITOR) {
                ratedV = 10.0; ratedP = 0.10; pkgLen = 2.0;
            }

            stresses.push_back({
                comp.getName(), typeLabel, 0.5, 0.5,
                vDrop, ratedV, curr, pLoss, ratedP,
                compTempC, pkgLen, 0.25, heavyOrBga
            });
        });
    }

    double boardArea = std::max(400.0, activeLayoutDesign.getWidthMm() * activeLayoutDesign.getHeightMm());
    latestReliabilityReport = reliabilityPredictor.evaluate(stresses, latestElectroMechResult, maxDieC, boardArea);
    hasReliabilityReport = true;
}

bool SimulationWorkspace::importCadLayout(const std::string& path, std::string& outStatus) {
    bool ok = false;
    if (path.size() >= 4 && path.substr(path.size() - 4) == ".gds") {
        ok = LayoutGeometryEngine::importGdsii(path, activeLayoutDesign);
    } else if (path.size() >= 4 && path.substr(path.size() - 4) == ".gbr") {
        activeLayoutDesign = LayoutDesign{};
        ok = LayoutGeometryEngine::importGerberRs274x(path, 0, activeLayoutDesign);
    } else {
        ok = LayoutGeometryEngine::importKiCadPcb(path, activeLayoutDesign);
    }

    if (ok) {
        EmSimulationConfig cfg = emSolver.getConfig();
        cfg.preset = EmStructurePreset::IMPORTED_LAYOUT_FILE;
        cfg.boardWidthMm  = activeLayoutDesign.getWidthMm();
        cfg.boardHeightMm = activeLayoutDesign.getHeightMm();
        emSolver.setConfig(cfg);

        importedCopperMask = LayoutGeometryEngine::rasterizeCopperMask(
            activeLayoutDesign, cfg.nx, cfg.ny, 0);
        emSettings.structureIdx = 1;
        lastEmSignature = -1.0;
        outStatus = "Imported (" + std::to_string(activeLayoutDesign.traces.size()) +
                    " traces, " + std::to_string(activeLayoutDesign.polygons.size()) + " pads)";
    } else {
        outStatus = "Failed to open: " + path;
    }
    return ok;
}

StatisticalSweepReport SimulationWorkspace::runMonteCarloSweep(
    const std::string& deckPath, int numTrials, uint64_t seed)
{
    StatisticalSweepRunner runner(seed);
    latestStatReport = runner.runMonteCarlo(deckPath, numTrials, [](Netlist& trialNet, const std::string&) {
        trialNet.buildSparsityPattern();
        if (trialNet.getTotalSystemSize() > 0) {
            DCCircuit dcSolver(trialNet);
            dcSolver.solveMna();
        }
        trialNet.simulate(NetlistSimulationOptions{});
    });
    hasStatReport = true;
    return latestStatReport;
}

StatisticalSweepReport SimulationWorkspace::runAlterCornerSweep(
    const std::string& deckPath, uint64_t seed)
{
    StatisticalSweepRunner runner(seed);
    latestStatReport = runner.runAlterScenarios(deckPath, [](Netlist& trialNet, const std::string&) {
        trialNet.buildSparsityPattern();
        if (trialNet.getTotalSystemSize() > 0) {
            DCCircuit dcSolver(trialNet);
            dcSolver.solveMna();
        }
        trialNet.simulate(NetlistSimulationOptions{});
    });
    hasStatReport = true;
    return latestStatReport;
}

void SimulationWorkspace::updatePiezoelectricMems() {
    piezoMemsSolver.setConfig(piezoMemsSettings);
    latestPiezoMemsResult = piezoMemsSolver.solve(netlist.get());
    hasPiezoMemsResult = true;
}

void SimulationWorkspace::updateElectroChemistry() {
    if (sharedDieTempSliceK.empty()) {
        updateElectroThermal({}, 1.0, false);
    }
    if (!hasCfdResult) {
        updateFluidThermalCfd({});
    }

    liIonSolver.setConfig(liIonSettings);
    latestLiIonResult = liIonSolver.solve(netlist.get(), sharedAmbientK);

    ecmSolver.setConfig(ecmSettings);
    double peakDieK = hasCfdResult ? latestCfdResult.peakDieTempCooledK : thermalSolver.getMaxTempK();
    latestEcmResult = ecmSolver.solve(-1.0, peakDieK);

    reactingCfdSolver.setConfig(reactingCfdSettings);
    latestReactingCfdResult = reactingCfdSolver.solve(hasCfdResult ? &latestCfdResult : nullptr);
    hasElectroChemResult = true;

    if (coupleMultiPhysicsHeat) {
        double mpHeatNow = latestLiIonResult.totalHeatGeneratedW + latestReactingCfdResult.totalChemicalHeatW
                         + (hasPlasmaResult ? 0.35 * plasmaSettings.rfPowerWatts : 0.0);
        if (std::abs(mpHeatNow - lastCoupledMpHeatW) > 1e-3) {
            lastCoupledMpHeatW = mpHeatNow;
            lastThermalSignature = -1.0; // Force Tab 1 3D Thermal & Tab 3 CFD to update
        }
    }
}


void SimulationWorkspace::updateOpticsPhotonics() {
    if (sharedDieTempSliceK.empty()) {
        updateElectroThermal({}, 1.0, false);
    }

    opticsWaveguideSolver.setConfig(opticsSettings);
    double chipTempK = hasCfdResult ? latestCfdResult.peakDieTempCooledK : thermalSolver.getMaxTempK();
    latestOpticsResult = opticsWaveguideSolver.solve(chipTempK);
    hasOpticsResult = true;
}

void SimulationWorkspace::updateStopOptics() {
    if (sharedDieTempSliceK.empty()) {
        updateElectroThermal({}, 1.0, false);
    }
    if (!hasElectroMechResult) {
        updateElectroMechanical({});
    }

    stopOpticsSolver.setConfig(stopOpticsSettings);
    latestStopOpticsResult = stopOpticsSolver.solve(
        sharedDieTempSliceK,
        sharedThermalNx,
        sharedThermalNy,
        hasElectroMechResult ? &latestElectroMechResult : nullptr
    );
    hasStopOpticsResult = true;
}

void SimulationWorkspace::updatePlasmaPhysics() {
    if (sharedDieTempSliceK.empty()) {
        updateElectroThermal({}, 1.0, false);
    }
    if (!hasCfdResult) {
        updateFluidThermalCfd({});
    }

    plasmaSolver.setConfig(plasmaSettings);
    latestPlasmaResult = plasmaSolver.solve(
        netlist.get(),
        hasCfdResult ? &latestCfdResult : nullptr
    );
    hasPlasmaResult = true;

    if (coupleMultiPhysicsHeat) {
        double mpHeatNow = (hasElectroChemResult ? (latestLiIonResult.totalHeatGeneratedW + latestReactingCfdResult.totalChemicalHeatW) : 0.0)
                         + 0.35 * plasmaSettings.rfPowerWatts;
        if (std::abs(mpHeatNow - lastCoupledMpHeatW) > 1e-3) {
            lastCoupledMpHeatW = mpHeatNow;
            lastThermalSignature = -1.0; // Force Tab 1 3D Thermal & Tab 3 CFD to update
        }
    }
}


void SimulationWorkspace::updateSmartMaterials() {
    if (!hasEmResult) {
        updateElectromagnetics({}, 1.0, false);
    }

    smartMaterialsSolver.setConfig(smartMaterialsSettings);
    latestSmartMaterialsResult = smartMaterialsSolver.solve(
        netlist.get(),
        hasEmResult ? &latestEmResult : nullptr
    );
    hasSmartMaterialsResult = true;
}

void SimulationWorkspace::updateMultibodyDynamics() {
    multibodySolver.setConfig(multibodySettings);
    latestMultibodyResult = multibodySolver.solve(netlist.get());
    hasMultibodyResult = true;
}

