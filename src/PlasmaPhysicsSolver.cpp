// PlasmaPhysicsSolver.cpp
#include "freyalab/PlasmaPhysicsSolver.h"
#include <algorithm>
#include <cmath>

namespace freyalab {

namespace {
constexpr double TR_GAMMA_OP = 2.0 - 1.41421356237309504880;
constexpr double PLASMA_PI = 3.14159265358979323846;
constexpr double Q_ELEM    = 1.602176634e-19;
constexpr double M_ELEC    = 9.1093837015e-31;
constexpr double AMU_KG    = 1.6605390666e-27;
constexpr double KB_J_K    = 1.380649e-23;
constexpr double EPS0_P    = 8.854187817e-12;
} // namespace

PlasmaPhysicsSolver::PlasmaPhysicsSolver(const PlasmaPhysicsConfig& cfg) : config(cfg) {}

PlasmaPhysicsResult PlasmaPhysicsSolver::solve(const Netlist* coupledNetlist,
                                               const CfdSimulationResult* cfdFlow) const {
    PlasmaPhysicsResult res;
    res.nx = std::max(12, config.nx);
    res.ny = std::max(8, config.ny);

    // 1. Gas species cross-section & mass constants
    double massAmu = 40.0;
    double eIzEv   = 15.76;
    double kIz0    = 2.3e-14; // m^3/s
    double sputterYield = 0.45;
    if (config.gasSpecies == PlasmaGasSpecies::CF4_ETCH) {
        massAmu = 88.0; eIzEv = 14.50; kIz0 = 3.1e-14; sputterYield = 1.15;
    } else if (config.gasSpecies == PlasmaGasSpecies::OXYGEN_O2_ASH) {
        massAmu = 32.0; eIzEv = 12.07; kIz0 = 2.7e-14; sputterYield = 0.85;
    }
    const double ionMassKg = massAmu * AMU_KG;

    // 2. Couple gas temperature from CFD & RF power from Netlist when available
    double gasTempK = config.gasTempK;
    if (cfdFlow && cfdFlow->outletAvgTempK > 200.0) {
        gasTempK = 0.5 * (gasTempK + cfdFlow->outletAvgTempK);
    }

    double rfPowerW = std::max(1.0, config.rfPowerWatts);
    if (coupledNetlist && config.coupledRfNodeId > 0 && !coupledNetlist->getCurrentState().empty()) {
        double vRf = std::abs(getSafeVoltage(coupledNetlist->getCurrentState(), NetNode{config.coupledRfNodeId}));
        if (vRf > 1e-3) {
            // Couple RF generator voltage into 50-Ohm matched plasma load
            rfPowerW = std::max(5.0, (vRf * vRf) / 50.0);
        }
    }

    const double pressurePa = std::max(0.05, config.pressureMtorr * 0.133322368);
    const double nGasM3     = pressurePa / (KB_J_K * std::max(200.0, gasTempK));

    const double radM = std::max(0.02, config.chamberRadiusMm * 1e-3);
    const double gapM = std::max(0.005, config.electrodeGapMm * 1e-3);
    const double chamberAreaM2 = PLASMA_PI * radM * radM;
    const double chamberVolM3  = chamberAreaM2 * gapM;

    // 3. Global particle balance -> bulk electron temperature T_e [eV]
    //    k_iz(T_e) * n_g * d_eff = u_B(T_e), where d_eff ~ 0.5 * gapM
    const double dEff = 0.5 * gapM / std::sqrt(1.0 + (gapM / radM) * (gapM / radM));
    double teEv = 2.8;
    for (int it = 0; it < 40; ++it) {
        double uBohm = std::sqrt((Q_ELEM * teEv) / ionMassKg);
        double kIz   = kIz0 * std::sqrt(teEv) * std::exp(-eIzEv / teEv);
        double lhs   = kIz * nGasM3 * dEff;
        if (lhs < uBohm) teEv += 0.12;
        else             teEv -= 0.08;
        teEv = std::clamp(teEv, 1.0, 12.0);
    }

    // Global power balance: P_abs = e * E_coll * n_bulk * u_B * A_loss
    double uBohm = std::sqrt((Q_ELEM * teEv) / ionMassKg);
    double eLossPerPairEv = eIzEv + 2.5 * teEv + 18.0; // Collisional + kinetic sheath loss
    double icpBoost = (config.reactorType == PlasmaReactorType::INDUCTIVE_ICP_SOURCE) ? 2.4 : 1.0;
    double nBulkM3 = (icpBoost * rfPowerW) /
                     std::max(1e-18, Q_ELEM * eLossPerPairEv * uBohm * (2.0 * chamberAreaM2));
    nBulkM3 = std::clamp(nBulkM3, 1e13, 5e19);

    // Debye length & Child-Langmuir capacitive sheath thickness
    double lambdaDebyeM = std::sqrt((EPS0_P * Q_ELEM * teEv) / (nBulkM3 * Q_ELEM * Q_ELEM));
    double vSheathDrop  = std::abs(config.waferBiasVolt) + 3.5 * teEv;
    double sheathM      = std::min(0.35 * gapM,
                                   lambdaDebyeM * std::pow(std::max(1.0, vSheathDrop / teEv), 0.75));

    // 4. Populate 2D Ambipolar Electron Density n_e(r, z), Potential Phi(r, z), and T_e(r, z)
    const int nCells = res.nx * res.ny;
    res.electronDensityFieldM3.resize(nCells);
    res.plasmaPotentialFieldV.resize(nCells);
    res.electronTempFieldEv.resize(nCells);

    double vPlasmaBulk = 0.5 * teEv * std::log(ionMassKg / (2.0 * PLASMA_PI * M_ELEC));
    double maxNe = 0.0;
    double sumTe = 0.0;

    for (int iy = 0; iy < res.ny; ++iy) {
        double zM = (static_cast<double>(iy) / static_cast<double>(res.ny - 1)) * gapM;
        double axialProfile = std::sin(PLASMA_PI * (zM / gapM));
        // Sheath depletion near bottom powered chuck (z -> 0) and top showerhead (z -> gapM)
        double sheathFactor = (1.0 - std::exp(-zM / std::max(1e-5, sheathM))) *
                              (1.0 - std::exp(-(gapM - zM) / std::max(1e-5, 0.5 * sheathM)));

        for (int ix = 0; ix < res.nx; ++ix) {
            double rNorm = static_cast<double>(ix) / static_cast<double>(res.nx - 1);
            // Bessel J0-like radial profile with ICP edge coil heating ring
            double radialProfile = std::max(0.05, 1.0 - 0.85 * rNorm * rNorm);
            if (config.reactorType == PlasmaReactorType::INDUCTIVE_ICP_SOURCE) {
                radialProfile += 0.18 * std::exp(-14.0 * (rNorm - 0.65) * (rNorm - 0.65));
            }

            int idx = iy * res.nx + ix;
            double neLoc = nBulkM3 * radialProfile * (0.15 + 0.85 * axialProfile) * sheathFactor;
            res.electronDensityFieldM3[idx] = neLoc;
            maxNe = std::max(maxNe, neLoc);

            // Boltzmann relation in bulk + Child-Langmuir drop in powered sheath (iy = 0 -> waferBiasVolt)
            double phiSheath = config.waferBiasVolt * std::exp(-zM / std::max(1e-5, sheathM));
            double phiBulk   = vPlasmaBulk * radialProfile * (0.2 + 0.8 * axialProfile);
            res.plasmaPotentialFieldV[idx] = phiBulk + phiSheath;

            double teLoc = teEv * (0.92 + 0.16 * std::exp(-zM / std::max(1e-5, sheathM)));
            res.electronTempFieldEv[idx] = teLoc;
            sumTe += teLoc;
        }
    }

    // 5. Wafer Ion Bombardment Flux & Etch Rate Uniformity (along iy = 0)
    res.waferIonFluxProfile.resize(res.nx);
    res.meanIonEnergyEv = std::max(5.0, vPlasmaBulk - config.waferBiasVolt);
    double sumFlux = 0.0, minFlux = 1e99, maxFlux = 0.0;

    for (int ix = 0; ix < res.nx; ++ix) {
        double rNorm = static_cast<double>(ix) / static_cast<double>(res.nx - 1);
        double radialProfile = std::max(0.1, 1.0 - 0.82 * rNorm * rNorm);
        if (config.reactorType == PlasmaReactorType::INDUCTIVE_ICP_SOURCE) {
            radialProfile += 0.16 * std::exp(-14.0 * (rNorm - 0.65) * (rNorm - 0.65));
        }
        double gammaIon = 0.61 * nBulkM3 * radialProfile * uBohm; // Bohm sheath edge flux [m^-2 s^-1]
        res.waferIonFluxProfile[ix] = gammaIon;
        sumFlux += gammaIon;
        minFlux = std::min(minFlux, gammaIon);
        maxFlux = std::max(maxFlux, gammaIon);
    }

    double avgFlux = sumFlux / static_cast<double>(res.nx);
    // Etch rate [nm/min]: Gamma_ion * Yield * sqrt(E_ion / 50 eV) / n_Si * 60e9
    constexpr double N_ATOM_SI = 5.0e28; // atoms/m^3
    double energyFactor = std::sqrt(res.meanIonEnergyEv / 50.0);
    res.meanEtchRateNmMin = ((avgFlux * sputterYield * energyFactor) / N_ATOM_SI) * 60.0e9;

    double nonUnif = (avgFlux > 1e-9) ? ((maxFlux - minFlux) / (2.0 * avgFlux)) : 0.0;
    res.waferUniformityPct = std::clamp(100.0 * (1.0 - nonUnif), 0.0, 100.0);

    (void)chamberVolM3;
    res.peakElectronDensityM3 = maxNe;
    res.avgElectronTempEv     = sumTe / static_cast<double>(nCells);
    res.bulkPlasmaPotentialV  = vPlasmaBulk;
    res.sheathThicknessMm     = sheathM * 1e3;
    res.converged             = true;
    return res;
}

// ============================================================================
// NONLINEAR RF PLASMA SHEATH COMPONENT IMPLEMENTATION
// ============================================================================
PlasmaSheathComponent::PlasmaSheathComponent(const std::string& name,
                                             const std::vector<NetNode>& nodes,
                                             const PlasmaSheathParams& p)
    : Component(name, ComponentType::CAPACITOR, nodes), params(p) {}

void PlasmaSheathComponent::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                                               MnaIndex extraIdx) const {
    (void)extraIdx;
    if (nodes.size() < 2) return;
    MnaIndex nPos = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex nNeg = MnaIndex::fromNetNode(nodes[1]);
    if (nPos.isValid()) patterns.emplace_back(nPos, nPos);
    if (nNeg.isValid()) patterns.emplace_back(nNeg, nNeg);
    if (nPos.isValid() && nNeg.isValid()) {
        patterns.emplace_back(nPos, nNeg);
        patterns.emplace_back(nNeg, nPos);
    }
}

void PlasmaSheathComponent::evalSheathIVQ(double vSh, double& iSheath, double& gSheath,
                                          double& qSheath, double& cSheath) const {
    const double vRef = std::max(0.5, params.vRefVolt);
    const double teV  = std::max(0.2, params.electronTempEv);
    const double gBulk = 1.0 / std::max(0.1, params.rPlasmaOhm);

    // 1. Child-Langmuir nonlinear sheath capacitance C_sh(V) = C0 * (1 + |V|/Vref)^(-0.75)
    //    Integral Q_sh(V) = sign(V) * 4 * C0 * Vref * ((1 + |V|/Vref)^(0.25) - 1)
    double absV = std::abs(vSh);
    double sgnV = (vSh >= 0.0) ? 1.0 : -1.0;
    double base = 1.0 + absV / vRef;
    cSheath = params.cSheath0F * std::pow(base, -0.75);
    qSheath = sgnV * 4.0 * params.cSheath0F * vRef * (std::pow(base, 0.25) - 1.0);

    // 2. Asymmetric Bohm ion + Boltzmann electron sheath conduction -> generates RF self-bias & harmonics in HB!
    double expArg = std::clamp(-vSh / teV, -30.0, 30.0);
    double iRect  = params.ionSatCurrentA * (1.0 - std::exp(expArg));
    double gRect  = (params.ionSatCurrentA / teV) * std::exp(expArg);

    iSheath = gBulk * vSh + iRect;
    gSheath = gBulk + gRect;
}

void PlasmaSheathComponent::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 2) return;
    MnaIndex nPos = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex nNeg = MnaIndex::fromNetNode(nodes[1]);

    double vOp = ctx.currentIterV
        ? (getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]))
        : 0.0;

    double iSh = 0.0, gSh = 0.0, qSh = 0.0, cSh = 0.0;
    evalSheathIVQ(vOp, iSh, gSh, qSh, cSh);

    double geqCap = 0.0;
    double ieqCap = 0.0;
    if (ctx.dt > 1e-18 && ctx.orderStep > 0) {
        auto evalQOnly = [&](const std::vector<double>* st) -> double {
            if (!st) return 0.0;
            double v = getSafeVoltage(st, nodes[0]) - getSafeVoltage(st, nodes[1]);
            double iT = 0.0, gT = 0.0, qT = 0.0, cT = 0.0;
            evalSheathIVQ(v, iT, gT, qT, cT);
            return qT;
        };

        double qN = evalQOnly(ctx.historicStepV);
        if (ctx.orderStep == 1) {
            double coeff = 2.0 / (TR_GAMMA_OP * ctx.dt);
            geqCap = coeff * cSh;
            ieqCap = coeff * (qSh - cSh * vOp - qN) - qHistN;
        } else {
            const double c1 = (2.0 - TR_GAMMA_OP) / (1.0 - TR_GAMMA_OP);
            const double c2 = 1.0 / (TR_GAMMA_OP * (1.0 - TR_GAMMA_OP));
            double qNc = ctx.midpointStepV ? evalQOnly(ctx.midpointStepV) : qN;
            geqCap = (c1 / ctx.dt) * cSh;
            ieqCap = (c1 / ctx.dt) * (qSh - cSh * vOp) - (1.0 / ctx.dt) * (c2 * qNc - (c2 - c1) * qN);
        }
    }

    double gTot = gSh + geqCap;
    double iRhs = (iSh - gSh * vOp) + ieqCap;

    if (nPos.isValid()) {
        ctx.G.addValue(nPos.idx, nPos.idx, gTot);
        addSafeRhs(ctx.B, nPos, -iRhs);
    }
    if (nNeg.isValid()) {
        ctx.G.addValue(nNeg.idx, nNeg.idx, gTot);
        addSafeRhs(ctx.B, nNeg, iRhs);
    }
    if (nPos.isValid() && nNeg.isValid()) {
        ctx.G.addValue(nPos.idx, nNeg.idx, -gTot);
        ctx.G.addValue(nNeg.idx, nPos.idx, -gTot);
    }
}

void PlasmaSheathComponent::updateHistory(const MnaMatrixContext& ctx) {
    if (nodes.size() < 2 || !ctx.currentIterV || ctx.dt <= 1e-18 || ctx.orderStep == 0) {
        qHistN = 0.0;
        return;
    }
    auto evalQAt = [&](const std::vector<double>* st) -> double {
        if (!st) return 0.0;
        double v = getSafeVoltage(st, nodes[0]) - getSafeVoltage(st, nodes[1]);
        double iTmp = 0.0, gTmp = 0.0, qTmp = 0.0, cTmp = 0.0;
        evalSheathIVQ(v, iTmp, gTmp, qTmp, cTmp);
        return qTmp;
    };

    double qCurr = evalQAt(ctx.currentIterV);
    double qPrev = ctx.historicStepV ? evalQAt(ctx.historicStepV) : qCurr;

    if (ctx.orderStep == 1) {
        double coeff = 2.0 / (TR_GAMMA_OP * ctx.dt);
        qHistN = coeff * (qCurr - qPrev) - qHistN;
    } else if (ctx.orderStep == 2) {
        const double c1 = (2.0 - TR_GAMMA_OP) / (1.0 - TR_GAMMA_OP);
        const double c2 = 1.0 / (TR_GAMMA_OP * (1.0 - TR_GAMMA_OP));
        double qMid = ctx.midpointStepV ? evalQAt(ctx.midpointStepV) : qCurr;
        qHistN = (1.0 / ctx.dt) * (c1 * qCurr - c2 * qMid + (c2 - c1) * qPrev);
    }
}

void PlasmaSheathComponent::stampAC(CsrMatrixComplex& A_c,
                                    std::vector<std::complex<double>>& B_c,
                                    double omega,
                                    const std::vector<double>& dcState,
                                    double ambientTempCelsius) {
    (void)B_c; (void)ambientTempCelsius;
    if (nodes.size() < 2) return;
    MnaIndex nPos = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex nNeg = MnaIndex::fromNetNode(nodes[1]);

    double vOp = !dcState.empty()
        ? (getSafeVoltage(dcState, nodes[0]) - getSafeVoltage(dcState, nodes[1]))
        : 0.0;
    double iSh = 0.0, gSh = 0.0, qSh = 0.0, cSh = 0.0;
    evalSheathIVQ(vOp, iSh, gSh, qSh, cSh);

    std::complex<double> ySh(gSh, omega * cSh);
    if (nPos.isValid()) A_c.addValue(nPos.idx, nPos.idx,  ySh);
    if (nNeg.isValid()) A_c.addValue(nNeg.idx, nNeg.idx,  ySh);
    if (nPos.isValid() && nNeg.isValid()) {
        A_c.addValue(nPos.idx, nNeg.idx, -ySh);
        A_c.addValue(nNeg.idx, nPos.idx, -ySh);
    }
}

double PlasmaSheathComponent::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 2) return 0.0;
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
}

double PlasmaSheathComponent::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    (void)extraIdx;
    if (nodes.size() < 2) return 0.0;
    double vOp = getSafeVoltage(simCtx.state, nodes[0]) - getSafeVoltage(simCtx.state, nodes[1]);
    double iSh = 0.0, gSh = 0.0, qSh = 0.0, cSh = 0.0;
    evalSheathIVQ(vOp, iSh, gSh, qSh, cSh);
    return iSh;
}

void PlasmaSheathComponent::resetState() { qHistN = ckQHistN = 0.0; }
void PlasmaSheathComponent::saveCheckpoint() { ckQHistN = qHistN; }
void PlasmaSheathComponent::restoreCheckpoint() { qHistN = ckQHistN; }


} // namespace freyalab
