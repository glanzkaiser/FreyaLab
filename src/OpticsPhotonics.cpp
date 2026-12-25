// OpticsPhotonics.cpp
#include "freyalab/OpticsPhotonics.h"
#include <algorithm>
#include <cmath>

namespace freyalab {

namespace {
constexpr double OPT_PI      = 3.14159265358979323846;
constexpr double TR_GAMMA_OP = 2.0 - 1.4142135623730951;
} // namespace

// ============================================================================
// 1. OpticalWaveguideSolver IMPLEMENTATION (2D Scalar Helmholtz Eigenmode)
// ============================================================================
OpticalWaveguideSolver::OpticalWaveguideSolver(const OpticalWaveguideConfig& cfg) : config(cfg) {}

OpticalWaveguideResult OpticalWaveguideSolver::solve(double overrideTempK) const {
    OpticalWaveguideResult res;
    res.nx = std::max(16, config.nx);
    res.ny = std::max(16, config.ny);

    const double tempK = (overrideTempK > 200.0) ? overrideTempK : config.temperatureK;
    const double dT    = tempK - 300.15;

    double coreW = config.coreWidthNm * 1e-9;
    double coreH = config.coreHeightNm * 1e-9;
    double slabH = config.slabHeightNm * 1e-9;
    double nCore0 = 3.476; // Silicon at 1550 nm
    double dnDt   = 1.86e-4;

    if (config.preset == WaveguideGeometryPreset::SOI_RIB_500X220) {
        if (slabH <= 0.0) slabH = 90.0e-9;
    } else if (config.preset == WaveguideGeometryPreset::SIN_LOW_LOSS_800) {
        nCore0 = 1.996; // Si3N4
        dnDt   = 2.45e-5;
    }

    const double nCore = nCore0 + dnDt * dT;
    const double nClad = 1.444 + 1.0e-5 * dT; // SiO2 buried oxide / top cladding

    // Computational window: 3.0 x core width and 4.5 x core height
    const double winW = std::max(1.6e-6, 3.2 * coreW);
    const double winH = std::max(1.2e-6, 5.0 * coreH);
    const double dx   = winW / static_cast<double>(res.nx - 1);
    const double dy   = winH / static_cast<double>(res.ny - 1);

    res.refractiveIndexGrid.resize(res.nx * res.ny, nClad);
    std::vector<bool> isCoreMask(res.nx * res.ny, false);

    for (int iy = 0; iy < res.ny; ++iy) {
        double y = -0.5 * winH + iy * dy;
        for (int ix = 0; ix < res.nx; ++ix) {
            double x = -0.5 * winW + ix * dx;
            bool inRib  = (std::abs(x) <= 0.5 * coreW) && (std::abs(y) <= 0.5 * coreH);
            bool inSlab = (slabH > 0.0) && (y >= -0.5 * coreH) && (y <= -0.5 * coreH + slabH);
            if (inRib || inSlab) {
                res.refractiveIndexGrid[iy * res.nx + ix] = nCore;
                isCoreMask[iy * res.nx + ix] = inRib;
            }
        }
    }

    const double lambdaM = std::max(400e-9, config.wavelengthNm * 1e-9);
    const double k0 = (2.0 * OPT_PI) / lambdaM;
    const double k0Sq = k0 * k0;

    // Solve H * E = (k0^2 * neff^2) * E via shifted power iteration on the 5-point Laplacian + k0^2*n^2
    std::vector<double> field(res.nx * res.ny, 0.0);
    for (int iy = 1; iy < res.ny - 1; ++iy) {
        double y = -0.5 * winH + iy * dy;
        for (int ix = 1; ix < res.nx - 1; ++ix) {
            double x = -0.5 * winW + ix * dx;
            field[iy * res.nx + ix] = std::exp(-(x * x) / (coreW * coreW) - (y * y) / (coreH * coreH));
        }
    }

    // Shift parameter ensures largest-magnitude eigenvalue corresponds to the highest-neff guided mode
    const double shift = (2.0 / (dx * dx) + 2.0 / (dy * dy)) - k0Sq * (nClad * nClad);
    double rayleighEig = k0Sq * (0.5 * (nCore * nCore + nClad * nClad));

    for (int iter = 0; iter < 140; ++iter) {
        std::vector<double> nextField(res.nx * res.ny, 0.0);
        double normSq = 0.0;
        double dotNum = 0.0;

        for (int iy = 1; iy < res.ny - 1; ++iy) {
            for (int ix = 1; ix < res.nx - 1; ++ix) {
                int idx = iy * res.nx + ix;
                double nLoc = res.refractiveIndexGrid[idx];
                double lap = (field[idx - 1] - 2.0 * field[idx] + field[idx + 1]) / (dx * dx)
                           + (field[idx - res.nx] - 2.0 * field[idx] + field[idx + res.nx]) / (dy * dy);
                double hPsi = lap + k0Sq * (nLoc * nLoc) * field[idx];
                double shiftedPsi = hPsi + shift * field[idx];

                nextField[idx] = shiftedPsi;
                normSq += shiftedPsi * shiftedPsi;
                dotNum += field[idx] * hPsi;
            }
        }

        double norm = std::sqrt(std::max(1e-30, normSq));
        for (double& v : nextField) v /= norm;
        field = std::move(nextField);
        rayleighEig = dotNum;
    }

    double neffSq = std::clamp(rayleighEig / k0Sq, nClad * nClad, nCore * nCore);
    res.effectiveIndexNeff = std::sqrt(neffSq);

    // Compute mode intensity |E|^2 and core confinement factor Gamma
    res.modeIntensityGrid.resize(res.nx * res.ny, 0.0);
    double maxInt = 1e-30;
    double totalInt = 0.0;
    double coreInt = 0.0;
    for (int i = 0; i < res.nx * res.ny; ++i) {
        double p = field[i] * field[i];
        res.modeIntensityGrid[i] = p;
        maxInt = std::max(maxInt, p);
        totalInt += p;
        if (isCoreMask[i]) coreInt += p;
    }
    for (double& p : res.modeIntensityGrid) p /= maxInt;

    res.coreConfinementGamma = (totalInt > 1e-30) ? (coreInt / totalInt) : 0.8;
    // Dispersion group index approximation n_g ~ n_eff + 1.75 * Gamma for high-contrast SOI
    double dispFactor = (config.preset == WaveguideGeometryPreset::SIN_LOW_LOSS_800) ? 0.12 : 1.75;
    res.groupIndexNg = res.effectiveIndexNeff + dispFactor * res.coreConfinementGamma;

    const double lenM = std::max(0.0, config.waveguideLengthMm * 1e-3);
    res.thermoOpticPhaseRad = ((2.0 * OPT_PI * lenM) / lambdaM) * (dnDt * res.coreConfinementGamma) * dT;
    res.totalLossDb = config.propagationLossDbCm * (config.waveguideLengthMm * 0.1);
    res.converged = true;
    return res;
}

// ============================================================================
// 2. ElectroOpticModulator IMPLEMENTATION (MZM / Ring Modulator Component)
// ============================================================================
ElectroOpticModulator::ElectroOpticModulator(const std::string& name,
                                             const std::vector<NetNode>& nodes,
                                             const ElectroOpticModulatorParams& p)
    : Component(name, ComponentType::ANALOG_IC, nodes), params(p) {}

void ElectroOpticModulator::evalTransfer(double vDrive,
                                         double ambTempC,
                                         double& transOut,
                                         double& dTransDvOut) const {
    const double vPiSafe = std::max(0.05, params.vPi);
    const double dT      = getEffectiveTempC(ambTempC) - 27.0;
    const double lambdaM = std::max(400e-9, params.wavelengthNm * 1e-9);
    const double lenM    = std::max(0.0, params.armLengthMm * 1e-3);

    double phiThermal = ((2.0 * OPT_PI * lenM) / lambdaM) * params.dnDt * dT;
    double phiTot     = params.staticBiasRad + (OPT_PI * vDrive / vPiSafe) + phiThermal;

    double ilLin  = std::pow(10.0, -std::max(0.0, params.insertionLossDb) / 10.0);
    double erLin  = std::pow(10.0, -std::max(1.0, params.extinctionDb) / 10.0);
    double cosHalf = std::cos(0.5 * phiTot);
    double sinTot  = std::sin(phiTot);

    transOut    = ilLin * (erLin + (1.0 - erLin) * (cosHalf * cosHalf));
    dTransDvOut = -0.5 * ilLin * (1.0 - erLin) * sinTot * (OPT_PI / vPiSafe);
}

void ElectroOpticModulator::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 4) return;
    MnaIndex nVp   = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex nVm   = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex nPin  = MnaIndex::fromNetNode(nodes[2]);
    MnaIndex nPout = MnaIndex::fromNetNode(nodes[3]);

    // 1. Electrical RF drive port: conductance gDrive + depletion capacitance Cj
    double gDrive = 1.0 / std::max(1.0, params.rSeriesOhm);
    double geqCap = 0.0;
    double ieqCap = 0.0;
    if (ctx.dt > 1e-18 && ctx.orderStep > 0 && params.cJunctionF > 0.0) {
        double vN = ctx.historicStepV
            ? (getSafeVoltage(ctx.historicStepV, nodes[0]) - getSafeVoltage(ctx.historicStepV, nodes[1]))
            : 0.0;
        if (ctx.orderStep == 1) {
            geqCap = (2.0 * params.cJunctionF) / (TR_GAMMA_OP * ctx.dt);
            ieqCap = -geqCap * vN - icHistN;
        } else {
            const double c1 = (2.0 - TR_GAMMA_OP) / (1.0 - TR_GAMMA_OP);
            const double c2 = 1.0 / (TR_GAMMA_OP * (1.0 - TR_GAMMA_OP));
            double vNc = ctx.midpointStepV
                ? (getSafeVoltage(ctx.midpointStepV, nodes[0]) - getSafeVoltage(ctx.midpointStepV, nodes[1]))
                : vN;
            geqCap = (c1 * params.cJunctionF) / ctx.dt;
            ieqCap = -(params.cJunctionF / ctx.dt) * (c2 * vNc - (c2 - c1) * vN);
        }
    }

    double gTotDrive = gDrive + geqCap;
    if (nVp.isValid()) ctx.G.addValue(nVp.idx, nVp.idx,  gTotDrive);
    if (nVm.isValid()) ctx.G.addValue(nVm.idx, nVm.idx,  gTotDrive);
    if (nVp.isValid() && nVm.isValid()) {
        ctx.G.addValue(nVp.idx, nVm.idx, -gTotDrive);
        ctx.G.addValue(nVm.idx, nVp.idx, -gTotDrive);
    }
    addSafeRhs(ctx.B, nVp, -ieqCap);
    addSafeRhs(ctx.B, nVm,  ieqCap);

    // 2. Optical output port: V_opt_out = T(vDrive) * V_opt_in (1 Ohm unit output impedance)
    double vDrive = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);
    double pIn    = getSafeVoltage(ctx.currentIterV, nodes[2]);

    double trans = 0.0, dTransDv = 0.0;
    evalTransfer(vDrive, ctx.ambientTempCelsius, trans, dTransDv);

    double gmOpt  = dTransDv * pIn;
    double pOut0  = trans * pIn;
    double rhsOpt = pOut0 - trans * pIn - gmOpt * vDrive; // = -gmOpt * vDrive

    if (nPout.isValid()) {
        ctx.G.addValue(nPout.idx, nPout.idx, 1.0);
        if (nPin.isValid()) ctx.G.addValue(nPout.idx, nPin.idx, -trans);
        if (nVp.isValid())  ctx.G.addValue(nPout.idx, nVp.idx,  -gmOpt);
        if (nVm.isValid())  ctx.G.addValue(nPout.idx, nVm.idx,   gmOpt);
        addSafeRhs(ctx.B, nPout, rhsOpt);
    }
}

void ElectroOpticModulator::updateHistory(const MnaMatrixContext& ctx) {
    if (nodes.size() < 2 || !ctx.currentIterV || params.cJunctionF <= 0.0) return;
    if (ctx.orderStep == 0 || ctx.dt <= 1e-18) {
        icHistN = 0.0;
        return;
    }
    double vCurr = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);
    double vPrev = ctx.historicStepV
        ? (getSafeVoltage(ctx.historicStepV, nodes[0]) - getSafeVoltage(ctx.historicStepV, nodes[1]))
        : vCurr;

    if (ctx.orderStep == 1) {
        double geq = (2.0 * params.cJunctionF) / (TR_GAMMA_OP * ctx.dt);
        icHistN = geq * (vCurr - vPrev) - icHistN;
    } else if (ctx.orderStep == 2) {
        const double c1 = (2.0 - TR_GAMMA_OP) / (1.0 - TR_GAMMA_OP);
        const double c2 = 1.0 / (TR_GAMMA_OP * (1.0 - TR_GAMMA_OP));
        double vNc = ctx.midpointStepV
            ? (getSafeVoltage(ctx.midpointStepV, nodes[0]) - getSafeVoltage(ctx.midpointStepV, nodes[1]))
            : vCurr;
        icHistN = (params.cJunctionF / ctx.dt) * (c1 * vCurr - c2 * vNc + (c2 - c1) * vPrev);
    }
}

void ElectroOpticModulator::stampAC(CsrMatrixComplex& A_c,
                                    std::vector<std::complex<double>>& B_c,
                                    double omega,
                                    const std::vector<double>& dcState,
                                    double ambientTempCelsius) {
    (void)B_c;
    if (nodes.size() < 4) return;
    MnaIndex nVp   = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex nVm   = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex nPin  = MnaIndex::fromNetNode(nodes[2]);
    MnaIndex nPout = MnaIndex::fromNetNode(nodes[3]);

    std::complex<double> yDrive(1.0 / std::max(1.0, params.rSeriesOhm), omega * params.cJunctionF);
    if (nVp.isValid()) A_c.addValue(nVp.idx, nVp.idx,  yDrive);
    if (nVm.isValid()) A_c.addValue(nVm.idx, nVm.idx,  yDrive);
    if (nVp.isValid() && nVm.isValid()) {
        A_c.addValue(nVp.idx, nVm.idx, -yDrive);
        A_c.addValue(nVm.idx, nVp.idx, -yDrive);
    }

    double vDrive = getSafeVoltage(dcState, nodes[0]) - getSafeVoltage(dcState, nodes[1]);
    double pIn    = getSafeVoltage(dcState, nodes[2]);
    double trans = 0.0, dTransDv = 0.0;
    evalTransfer(vDrive, ambientTempCelsius, trans, dTransDv);

    if (nPout.isValid()) {
        A_c.addValue(nPout.idx, nPout.idx, {1.0, 0.0});
        if (nPin.isValid()) A_c.addValue(nPout.idx, nPin.idx, {-trans, 0.0});
        if (nVp.isValid())  A_c.addValue(nPout.idx, nVp.idx,  {-dTransDv * pIn, 0.0});
        if (nVm.isValid())  A_c.addValue(nPout.idx, nVm.idx,  { dTransDv * pIn, 0.0});
    }
}

double ElectroOpticModulator::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 2) return 0.0;
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
}

double ElectroOpticModulator::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    (void)extraIdx;
    return calculateVoltageDrop(simCtx.state) / std::max(1.0, params.rSeriesOhm);
}

void ElectroOpticModulator::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                                               MnaIndex extraIdx) const {
    (void)extraIdx;
    if (nodes.size() < 4) return;
    MnaIndex nVp   = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex nVm   = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex nPin  = MnaIndex::fromNetNode(nodes[2]);
    MnaIndex nPout = MnaIndex::fromNetNode(nodes[3]);

    if (nVp.isValid()) patterns.push_back({nVp, nVp});
    if (nVm.isValid()) patterns.push_back({nVm, nVm});
    if (nVp.isValid() && nVm.isValid()) {
        patterns.push_back({nVp, nVm});
        patterns.push_back({nVm, nVp});
    }
    if (nPout.isValid()) {
        patterns.push_back({nPout, nPout});
        if (nPin.isValid()) patterns.push_back({nPout, nPin});
        if (nVp.isValid())  patterns.push_back({nPout, nVp});
        if (nVm.isValid())  patterns.push_back({nPout, nVm});
    }
}

void ElectroOpticModulator::resetState() { icHistN = ckIcHistN = 0.0; }
void ElectroOpticModulator::saveCheckpoint() { ckIcHistN = icHistN; }
void ElectroOpticModulator::restoreCheckpoint() { icHistN = ckIcHistN; }


// ============================================================================
// 3. PhotodiodeComponent IMPLEMENTATION (Ge-on-Si PIN / APD Photodetector)
// ============================================================================
PhotodiodeComponent::PhotodiodeComponent(const std::string& name,
                                         const std::vector<NetNode>& nodes,
                                         const PhotodiodeParams& p)
    : Component(name, ComponentType::DIODE, nodes), params(p) {}

void PhotodiodeComponent::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                                             MnaIndex extraIdx) const {
    (void)extraIdx;
    if (nodes.size() < 3) return;
    MnaIndex nA   = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex nK   = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex nOpt = MnaIndex::fromNetNode(nodes[2]);

    if (nA.isValid()) patterns.push_back({nA, nA});
    if (nK.isValid()) patterns.push_back({nK, nK});
    if (nA.isValid() && nK.isValid()) {
        patterns.push_back({nA, nK});
        patterns.push_back({nK, nA});
    }
    if (nOpt.isValid()) {
        if (nA.isValid()) patterns.push_back({nA, nOpt});
        if (nK.isValid()) patterns.push_back({nK, nOpt});
    }
}

void PhotodiodeComponent::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 3) return;
    MnaIndex nA   = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex nK   = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex nOpt = MnaIndex::fromNetNode(nodes[2]);

    double gShunt = 1.0 / std::max(1.0, params.rShuntOhm);
    double geqCap = 0.0;
    double ieqCap = 0.0;

    if (ctx.dt > 1e-18 && ctx.orderStep > 0 && params.cJunctionF > 0.0) {
        double vN = ctx.historicStepV
            ? (getSafeVoltage(ctx.historicStepV, nodes[0]) - getSafeVoltage(ctx.historicStepV, nodes[1]))
            : 0.0;
        if (ctx.orderStep == 1) {
            geqCap = (2.0 * params.cJunctionF) / (TR_GAMMA_OP * ctx.dt);
            ieqCap = -geqCap * vN - icHistN;
        } else {
            const double c1 = (2.0 - TR_GAMMA_OP) / (1.0 - TR_GAMMA_OP);
            const double c2 = 1.0 / (TR_GAMMA_OP * (1.0 - TR_GAMMA_OP));
            double vNc = ctx.midpointStepV
                ? (getSafeVoltage(ctx.midpointStepV, nodes[0]) - getSafeVoltage(ctx.midpointStepV, nodes[1]))
                : vN;
            geqCap = (c1 * params.cJunctionF) / ctx.dt;
            ieqCap = -(params.cJunctionF / ctx.dt) * (c2 * vNc - (c2 - c1) * vN);
        }
    }

    double gTot = gShunt + geqCap;
    if (nA.isValid()) ctx.G.addValue(nA.idx, nA.idx,  gTot);
    if (nK.isValid()) ctx.G.addValue(nK.idx, nK.idx,  gTot);
    if (nA.isValid() && nK.isValid()) {
        ctx.G.addValue(nA.idx, nK.idx, -gTot);
        ctx.G.addValue(nK.idx, nA.idx, -gTot);
    }

    // Photocurrent flows from Cathode to Anode (reverse bias): I_K->A = R * M * P_opt + I_dark(T)
    double gmPhoto = params.responsivityAW * std::max(1.0, params.apdGain);
    double dT = getEffectiveTempC(ctx.ambientTempCelsius) - 27.0;
    double iDark = params.darkCurrentA * std::pow(2.0, dT / 10.0);

    if (nOpt.isValid()) {
        if (nK.isValid()) ctx.G.addValue(nK.idx, nOpt.idx,  gmPhoto);
        if (nA.isValid()) ctx.G.addValue(nA.idx, nOpt.idx, -gmPhoto);
    }
    addSafeRhs(ctx.B, nA,  iDark - ieqCap);
    addSafeRhs(ctx.B, nK, -iDark + ieqCap);
}

void PhotodiodeComponent::updateHistory(const MnaMatrixContext& ctx) {
    if (nodes.size() < 2 || !ctx.currentIterV || params.cJunctionF <= 0.0) return;
    if (ctx.orderStep == 0 || ctx.dt <= 1e-18) {
        icHistN = 0.0;
        return;
    }
    double vCurr = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);
    double vPrev = ctx.historicStepV
        ? (getSafeVoltage(ctx.historicStepV, nodes[0]) - getSafeVoltage(ctx.historicStepV, nodes[1]))
        : vCurr;

    if (ctx.orderStep == 1) {
        double geq = (2.0 * params.cJunctionF) / (TR_GAMMA_OP * ctx.dt);
        icHistN = geq * (vCurr - vPrev) - icHistN;
    } else if (ctx.orderStep == 2) {
        const double c1 = (2.0 - TR_GAMMA_OP) / (1.0 - TR_GAMMA_OP);
        const double c2 = 1.0 / (TR_GAMMA_OP * (1.0 - TR_GAMMA_OP));
        double vNc = ctx.midpointStepV
            ? (getSafeVoltage(ctx.midpointStepV, nodes[0]) - getSafeVoltage(ctx.midpointStepV, nodes[1]))
            : vCurr;
        icHistN = (params.cJunctionF / ctx.dt) * (c1 * vCurr - c2 * vNc + (c2 - c1) * vPrev);
    }
}

void PhotodiodeComponent::stampAC(CsrMatrixComplex& A_c,
                                  std::vector<std::complex<double>>& B_c,
                                  double omega,
                                  const std::vector<double>& dcState,
                                  double ambientTempCelsius) {
    (void)B_c; (void)dcState; (void)ambientTempCelsius;
    if (nodes.size() < 3) return;
    MnaIndex nA   = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex nK   = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex nOpt = MnaIndex::fromNetNode(nodes[2]);

    std::complex<double> yJunc(1.0 / std::max(1.0, params.rShuntOhm), omega * params.cJunctionF);
    if (nA.isValid()) A_c.addValue(nA.idx, nA.idx,  yJunc);
    if (nK.isValid()) A_c.addValue(nK.idx, nK.idx,  yJunc);
    if (nA.isValid() && nK.isValid()) {
        A_c.addValue(nA.idx, nK.idx, -yJunc);
        A_c.addValue(nK.idx, nA.idx, -yJunc);
    }

    double gmPhoto = params.responsivityAW * std::max(1.0, params.apdGain);
    if (nOpt.isValid()) {
        if (nK.isValid()) A_c.addValue(nK.idx, nOpt.idx, { gmPhoto, 0.0});
        if (nA.isValid()) A_c.addValue(nA.idx, nOpt.idx, {-gmPhoto, 0.0});
    }
}

double PhotodiodeComponent::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 2) return 0.0;
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
}

double PhotodiodeComponent::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    (void)extraIdx;
    if (nodes.size() < 3) return 0.0;
    double pOpt = std::max(0.0, getSafeVoltage(simCtx.state, nodes[2]));
    return -(params.responsivityAW * std::max(1.0, params.apdGain) * pOpt);
}

void PhotodiodeComponent::resetState() { icHistN = ckIcHistN = 0.0; }
void PhotodiodeComponent::saveCheckpoint() { ckIcHistN = icHistN; }
void PhotodiodeComponent::restoreCheckpoint() { icHistN = ckIcHistN; }

} // namespace freyalab
