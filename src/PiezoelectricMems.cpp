// PiezoelectricMems.cpp
#include "freyalab/PiezoelectricMems.h"
#include <algorithm>
#include <cmath>

namespace freyalab {

namespace {
constexpr double PIEZO_PI   = 3.14159265358979323846;
constexpr double EPS0_VAC   = 8.854187817e-12;
constexpr double TR_GAMMA_M = 2.0 - 1.4142135623730951;
} // namespace

// ============================================================================
// 1. PiezoelectricResonator IMPLEMENTATION
// ============================================================================
PiezoelectricResonator::PiezoelectricResonator(const std::string& name,
                                               const std::vector<NetNode>& nodes,
                                               const PiezoelectricResonatorParams& p)
    : Component(name, ComponentType::CAPACITOR, nodes), params(p) {
    if (params.modes.empty()) {
        params.modes.push_back(PiezoMotionalMode{});
    }
    const size_t nModes = params.modes.size();
    prevIm.assign(nModes, 0.0);   midIm.assign(nModes, 0.0);   prevDidt.assign(nModes, 0.0);
    ckPrevIm.assign(nModes, 0.0); ckMidIm.assign(nModes, 0.0); ckPrevDidt.assign(nModes, 0.0);
    prevVcm.assign(nModes, 0.0);  midVcm.assign(nModes, 0.0);  prevDvdt.assign(nModes, 0.0);
    ckPrevVcm.assign(nModes, 0.0);ckMidVcm.assign(nModes, 0.0);ckPrevDvdt.assign(nModes, 0.0);
}

PiezoelectricResonatorParams PiezoelectricResonator::fromPhysicalSpecs(
    double fsHz, double qFactor, double keffSq, double c0Farads) {
    PiezoelectricResonatorParams p;
    p.c0 = std::max(1e-16, c0Farads);
    double safeFs = std::max(1.0, fsHz);
    double safeQ  = std::max(1.0, qFactor);
    double safeK2 = std::clamp(keffSq, 1e-5, 0.5);

    // Standard BVD mapping: Cm = C0 * (8 / pi^2) * keff^2, Lm = 1 / ((2*pi*fs)^2 * Cm), Rm = (2*pi*fs*Lm) / Q
    double ws = 2.0 * PIEZO_PI * safeFs;
    double cm = p.c0 * (8.0 / (PIEZO_PI * PIEZO_PI)) * safeK2;
    double lm = 1.0 / (ws * ws * cm);
    double rm = (ws * lm) / safeQ;

    p.modes = { PiezoMotionalMode{rm, lm, cm} };
    return p;
}

void PiezoelectricResonator::allocateRows(int& globalExtraRowCounter) {
    int req = getExtraRowRequirement();
    if (req > 0) {
        assignedExtraRowIdx = MnaIndex::fromExtraRow(globalExtraRowCounter);
        globalExtraRowCounter += req;
    }
}

double PiezoelectricResonator::computeTempScale(double ambTempC) const {
    double dT = getEffectiveTempC(ambTempC) - 27.0;
    double dfOverF = params.tcf1 * dT + params.tcf2 * dT * dT;
    return std::max(0.5, 1.0 + dfOverF);
}

double PiezoelectricResonator::getSeriesResonanceHz() const {
    const auto& m = params.modes.front();
    double denom = 2.0 * PIEZO_PI * std::sqrt(std::max(1e-30, m.lm * m.cm));
    return 1.0 / denom;
}

double PiezoelectricResonator::getParallelResonanceHz() const {
    const auto& m = params.modes.front();
    double cEq = (m.cm * params.c0) / std::max(1e-30, m.cm + params.c0);
    double denom = 2.0 * PIEZO_PI * std::sqrt(std::max(1e-30, m.lm * cEq));
    return 1.0 / denom;
}

void PiezoelectricResonator::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                                                MnaIndex extraIdx) const {
    if (nodes.size() < 2) return;
    MnaIndex n1 = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex n2 = MnaIndex::fromNetNode(nodes[1]);

    if (n1.isValid()) patterns.push_back({n1, n1});
    if (n2.isValid()) patterns.push_back({n2, n2});
    if (n1.isValid() && n2.isValid()) {
        patterns.push_back({n1, n2});
        patterns.push_back({n2, n1});
    }

    MnaIndex baseRow = extraIdx.isValid() ? extraIdx : assignedExtraRowIdx;
    if (!baseRow.isValid()) return;

    for (size_t m = 0; m < params.modes.size(); ++m) {
        MnaIndex rRow = MnaIndex::fromExtraRow(baseRow.idx + static_cast<int>(m));
        patterns.push_back({rRow, rRow});
        if (n1.isValid()) {
            patterns.push_back({n1, rRow});
            patterns.push_back({rRow, n1});
        }
        if (n2.isValid()) {
            patterns.push_back({n2, rRow});
            patterns.push_back({rRow, n2});
        }
    }
}

void PiezoelectricResonator::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 2) return;
    MnaIndex n1 = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex n2 = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex baseRow = ctx.assignedExtraIdx.isValid() ? ctx.assignedExtraIdx : assignedExtraRowIdx;

    const double fScale = computeTempScale(ctx.ambientTempCelsius);
    const double invFScale = 1.0 / fScale;

    // 1. Static plate capacitance C0
    if (ctx.dt > 1e-18 && ctx.orderStep > 0 && params.c0 > 0.0) {
        double geqC0 = 0.0;
        double ieqC0 = 0.0;
        double vN = ctx.historicStepV
            ? (getSafeVoltage(ctx.historicStepV, nodes[0]) - getSafeVoltage(ctx.historicStepV, nodes[1]))
            : 0.0;

        if (ctx.orderStep == 1) {
            geqC0 = (2.0 * params.c0) / (TR_GAMMA_M * ctx.dt);
            ieqC0 = -geqC0 * vN - ic0HistN;
        } else {
            const double c1 = (2.0 - TR_GAMMA_M) / (1.0 - TR_GAMMA_M);
            const double c2 = 1.0 / (TR_GAMMA_M * (1.0 - TR_GAMMA_M));
            double vNc = ctx.midpointStepV
                ? (getSafeVoltage(ctx.midpointStepV, nodes[0]) - getSafeVoltage(ctx.midpointStepV, nodes[1]))
                : vN;
            geqC0 = (c1 * params.c0) / ctx.dt;
            ieqC0 = -(params.c0 / ctx.dt) * (c2 * vNc - (c2 - c1) * vN);
        }

        if (n1.isValid()) ctx.G.addValue(n1.idx, n1.idx,  geqC0);
        if (n2.isValid()) ctx.G.addValue(n2.idx, n2.idx,  geqC0);
        if (n1.isValid() && n2.isValid()) {
            ctx.G.addValue(n1.idx, n2.idx, -geqC0);
            ctx.G.addValue(n2.idx, n1.idx, -geqC0);
        }
        addSafeRhs(ctx.B, n1, -ieqC0);
        addSafeRhs(ctx.B, n2,  ieqC0);
    }

    // 2. Motional RLC acoustic branches (each mode allocates 1 branch current row Im)
    if (!baseRow.isValid()) return;
    for (size_t m = 0; m < params.modes.size(); ++m) {
        MnaIndex rRow = MnaIndex::fromExtraRow(baseRow.idx + static_cast<int>(m));
        const double rm = params.modes[m].rm;
        const double lm = params.modes[m].lm * invFScale;
        const double cm = std::max(1e-24, params.modes[m].cm * invFScale);

        // KCL coupling +/- Im into n1, n2 and voltage drop V1 - V2 in branch equation
        if (n1.isValid()) {
            ctx.G.addValue(n1.idx, rRow.idx,  1.0);
            ctx.G.addValue(rRow.idx, n1.idx,  1.0);
        }
        if (n2.isValid()) {
            ctx.G.addValue(n2.idx, rRow.idx, -1.0);
            ctx.G.addValue(rRow.idx, n2.idx, -1.0);
        }

        if (ctx.orderStep == 0 || ctx.dt <= 1e-18) {
            // At DC: inductor is short, motional capacitor Cm is open (1e12 Ohm)
            ctx.G.addValue(rRow.idx, rRow.idx, -(rm + 1e12));
        } else if (ctx.orderStep == 1) {
            const double h1 = TR_GAMMA_M * ctx.dt;
            const double rL = (2.0 * lm) / h1;
            const double rC = h1 / (2.0 * cm);
            ctx.G.addValue(rRow.idx, rRow.idx, -(rm + rL + rC));

            // V1 - V2 - (rm + rL + rC)*Im = -rL*Im_n - lm*dIm/dt_n + Vcm_n + (h1/2)*dVcm/dt_n
            double rhs = -rL * prevIm[m] - lm * prevDidt[m] + prevVcm[m] + 0.5 * h1 * prevDvdt[m];
            addSafeRhs(ctx.B, rRow, rhs);
        } else {
            const double c1 = (2.0 - TR_GAMMA_M) / (1.0 - TR_GAMMA_M);
            const double c2 = 1.0 / (TR_GAMMA_M * (1.0 - TR_GAMMA_M));
            const double rL = (c1 * lm) / ctx.dt;
            const double rC = ctx.dt / (c1 * cm);
            ctx.G.addValue(rRow.idx, rRow.idx, -(rm + rL + rC));

            double vLHist = -(lm / ctx.dt) * (c2 * midIm[m] - (c2 - c1) * prevIm[m]);
            double vCHist = (1.0 / c1) * (c2 * midVcm[m] - (c2 - c1) * prevVcm[m]);
            addSafeRhs(ctx.B, rRow, vLHist + vCHist);
        }
    }
}

void PiezoelectricResonator::updateHistory(const MnaMatrixContext& ctx) {
    if (nodes.size() < 2 || !ctx.currentIterV) return;
    MnaIndex baseRow = ctx.assignedExtraIdx.isValid() ? ctx.assignedExtraIdx : assignedExtraRowIdx;
    const double fScale = computeTempScale(ctx.ambientTempCelsius);
    const double invFScale = 1.0 / fScale;

    double vCurr = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);
    double vPrev = ctx.historicStepV
        ? (getSafeVoltage(ctx.historicStepV, nodes[0]) - getSafeVoltage(ctx.historicStepV, nodes[1]))
        : vCurr;

    if (ctx.orderStep == 0 || ctx.dt <= 1e-18) {
        ic0HistN = 0.0;
        if (baseRow.isValid()) {
            for (size_t m = 0; m < params.modes.size(); ++m) {
                MnaIndex rRow = MnaIndex::fromExtraRow(baseRow.idx + static_cast<int>(m));
                double im0 = getSafeExtraValue(*ctx.currentIterV, rRow);
                prevIm[m] = midIm[m] = im0;
                prevDidt[m] = 0.0;
                prevVcm[m] = midVcm[m] = vCurr;
                prevDvdt[m] = 0.0;
            }
        }
        return;
    }

    if (ctx.orderStep == 1) {
        double geqC0 = (2.0 * params.c0) / (TR_GAMMA_M * ctx.dt);
        ic0HistN = geqC0 * (vCurr - vPrev) - ic0HistN;
        const double h1 = TR_GAMMA_M * ctx.dt;

        if (baseRow.isValid()) {
            for (size_t m = 0; m < params.modes.size(); ++m) {
                MnaIndex rRow = MnaIndex::fromExtraRow(baseRow.idx + static_cast<int>(m));
                const double cm = std::max(1e-24, params.modes[m].cm * invFScale);
                double imNc = getSafeExtraValue(*ctx.currentIterV, rRow);
                midIm[m]  = imNc;
                midVcm[m] = prevVcm[m] + 0.5 * h1 * (prevDvdt[m] + imNc / cm);
            }
        }
    } else if (ctx.orderStep == 2) {
        const double c1 = (2.0 - TR_GAMMA_M) / (1.0 - TR_GAMMA_M);
        const double c2 = 1.0 / (TR_GAMMA_M * (1.0 - TR_GAMMA_M));
        double vNc = ctx.midpointStepV
            ? (getSafeVoltage(ctx.midpointStepV, nodes[0]) - getSafeVoltage(ctx.midpointStepV, nodes[1]))
            : vCurr;
        ic0HistN = (params.c0 / ctx.dt) * (c1 * vCurr - c2 * vNc + (c2 - c1) * vPrev);

        if (baseRow.isValid()) {
            for (size_t m = 0; m < params.modes.size(); ++m) {
                MnaIndex rRow = MnaIndex::fromExtraRow(baseRow.idx + static_cast<int>(m));
                const double cm = std::max(1e-24, params.modes[m].cm * invFScale);
                double imNext = getSafeExtraValue(*ctx.currentIterV, rRow);
                double vcmNext = (1.0 / c1) * ((ctx.dt / cm) * imNext + c2 * midVcm[m] - (c2 - c1) * prevVcm[m]);

                prevDidt[m] = (c1 * imNext - c2 * midIm[m] + (c2 - c1) * prevIm[m]) / ctx.dt;
                prevDvdt[m] = imNext / cm;
                prevIm[m]   = imNext;
                prevVcm[m]  = vcmNext;
            }
        }
    }
}

void PiezoelectricResonator::stampAC(CsrMatrixComplex& A_c,
                                     std::vector<std::complex<double>>& B_c,
                                     double omega,
                                     const std::vector<double>& dcState,
                                     double ambientTempCelsius) {
    (void)B_c; (void)dcState;
    if (nodes.size() < 2) return;
    MnaIndex n1 = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex n2 = MnaIndex::fromNetNode(nodes[1]);

    const double fScale = computeTempScale(ambientTempCelsius);
    const double invFScale = 1.0 / fScale;

    // 1. Static capacitance admittance j * omega * C0
    std::complex<double> yC0(0.0, omega * params.c0);
    if (n1.isValid()) A_c.addValue(n1.idx, n1.idx,  yC0);
    if (n2.isValid()) A_c.addValue(n2.idx, n2.idx,  yC0);
    if (n1.isValid() && n2.isValid()) {
        A_c.addValue(n1.idx, n2.idx, -yC0);
        A_c.addValue(n2.idx, n1.idx, -yC0);
    }

    // 2. Motional RLC branches
    if (!assignedExtraRowIdx.isValid()) return;
    for (size_t m = 0; m < params.modes.size(); ++m) {
        MnaIndex rRow = MnaIndex::fromExtraRow(assignedExtraRowIdx.idx + static_cast<int>(m));
        const double rm = params.modes[m].rm;
        const double lm = params.modes[m].lm * invFScale;
        const double cm = std::max(1e-24, params.modes[m].cm * invFScale);

        double react = omega * lm - ((omega > 1e-12) ? (1.0 / (omega * cm)) : 1e12);
        std::complex<double> negZm(-rm, -react);

        if (n1.isValid()) {
            A_c.addValue(n1.idx, rRow.idx, {1.0, 0.0});
            A_c.addValue(rRow.idx, n1.idx, {1.0, 0.0});
        }
        if (n2.isValid()) {
            A_c.addValue(n2.idx, rRow.idx, {-1.0, 0.0});
            A_c.addValue(rRow.idx, n2.idx, {-1.0, 0.0});
        }
        A_c.addValue(rRow.idx, rRow.idx, negZm);
    }
}

double PiezoelectricResonator::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 2) return 0.0;
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
}

double PiezoelectricResonator::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    MnaIndex baseRow = extraIdx.isValid() ? extraIdx : assignedExtraRowIdx;
    if (!baseRow.isValid()) return 0.0;
    double totalIm = 0.0;
    for (size_t m = 0; m < params.modes.size(); ++m) {
        MnaIndex rRow = MnaIndex::fromExtraRow(baseRow.idx + static_cast<int>(m));
        totalIm += getSafeExtraValue(simCtx.state, rRow);
    }
    return totalIm;
}

void PiezoelectricResonator::resetState() {
    ic0HistN = ckIc0HistN = 0.0;
    std::fill(prevIm.begin(), prevIm.end(), 0.0);
    std::fill(midIm.begin(), midIm.end(), 0.0);
    std::fill(prevDidt.begin(), prevDidt.end(), 0.0);
    std::fill(prevVcm.begin(), prevVcm.end(), 0.0);
    std::fill(midVcm.begin(), midVcm.end(), 0.0);
    std::fill(prevDvdt.begin(), prevDvdt.end(), 0.0);
}

void PiezoelectricResonator::saveCheckpoint() {
    ckIc0HistN = ic0HistN;
    ckPrevIm = prevIm; ckMidIm = midIm; ckPrevDidt = prevDidt;
    ckPrevVcm = prevVcm; ckMidVcm = midVcm; ckPrevDvdt = prevDvdt;
}

void PiezoelectricResonator::restoreCheckpoint() {
    ic0HistN = ckIc0HistN;
    prevIm = ckPrevIm; midIm = ckMidIm; prevDidt = ckPrevDidt;
    prevVcm = ckPrevVcm; midVcm = ckMidVcm; prevDvdt = ckPrevDvdt;
}

// ============================================================================
// 2. MemsTransducer2D IMPLEMENTATION (2D Electro-Mechanical Pull-In & BVD)
// ============================================================================
MemsTransducer2D::MemsTransducer2D(const PiezoelectricMemsConfig& cfg) : config(cfg) {}

PiezoelectricMemsResult MemsTransducer2D::solve(const Netlist* coupledNetlist) const {
    PiezoelectricMemsResult res;
    res.nx = std::max(8, config.nx);
    res.ny = std::max(4, config.ny);

    const double L   = std::max(1e-6, config.lengthUm * 1e-6);
    const double W   = std::max(1e-6, config.widthUm * 1e-6);
    const double t   = std::max(1e-8, config.thicknessUm * 1e-6);
    const double g0  = std::max(1e-8, config.initialGapUm * 1e-6);
    const double E   = std::max(1e6,  config.youngModGpa * 1e9);
    const double rho = std::max(100.0, config.densityKgm3);
    const double d31 = config.piezoD31PmV * 1e-12;
    const double Q   = std::max(1.0, config.qualityFactor);

    // Resolve effective drive voltage (allows live coupling from Netlist node)
    double vDrive = config.appliedDcBiasV;
    if (coupledNetlist && config.coupledDriveNodeId > 0 && !coupledNetlist->getCurrentState().empty()) {
        vDrive = getSafeVoltage(coupledNetlist->getCurrentState(), NetNode{config.coupledDriveNodeId});
    }

    // Preset-specific structural stiffness, modal mass, and piezoelectric coupling
    const bool isFbar   = (config.preset == MemsDevicePreset::ALN_FBAR_MEMBRANE);
    const bool isSwitch = (config.preset == MemsDevicePreset::RF_MEMS_SWITCH_BEAM);
    const double effD31 = isSwitch ? 0.0 : d31;

    const double area    = L * W;
    const double momentI = (W * t * t * t) / 12.0;
    const double kMech   = isFbar
        ? ((PIEZO_PI * PIEZO_PI * E * area) / (2.0 * t)) // Thickness-extensional bulk acoustic stiffness [N/m]
        : ((384.0 * E * momentI) / (L * L * L));         // Clamped-clamped center-point bending stiffness [N/m]
    const double mEff    = isFbar
        ? (0.5 * rho * area * t)                         // Half-wavelength thickness-mode effective mass [kg]
        : (0.375 * rho * area * t);                      // Rayleigh beam effective modal mass [kg]

    // Static electrostatic pull-in voltage V_PI = sqrt(8 * k * g0^3 / (27 * eps0 * A))
    res.pullInVoltageV = isFbar
        ? 1e9
        : std::sqrt((8.0 * kMech * g0 * g0 * g0) / (27.0 * EPS0_VAC * area));

    // Fixed-point Newton iteration for coupled electrostatic + piezoelectric static equilibrium
    double wCenter = 0.0;
    for (int it = 0; it < 60; ++it) {
        double gapEff = std::max(0.05 * g0, g0 - wCenter);
        double fElec  = isFbar ? 0.0 : (0.5 * EPS0_VAC * area * (vDrive * vDrive) / (gapEff * gapEff));
        double fPiezo = (E * effD31 * W * t / L) * vDrive;
        double wNew   = (fElec + fPiezo) / kMech;

        if (!isFbar && wNew >= 0.3333 * g0) {
            res.pulledIn = true;
            wCenter = 0.95 * g0;
            break;
        }
        if (std::abs(wNew - wCenter) < 1e-13) {
            wCenter = wNew;
            res.converged = true;
            break;
        }
        wCenter = 0.5 * (wCenter + wNew);
    }
    if (!res.pulledIn) res.converged = true;

    res.maxDeflectionUm       = wCenter * 1e6;
    res.peakVonMisesStressMpa = isFbar
        ? ((E * wCenter / t) * 1e-6)
        : (((12.0 * E * t * wCenter) / (L * L)) * 1e-6);

    // Electrostatic spring softening (absent in solid-mounted FBAR): k_eff = k_mech - eps0 * A * V^2 / (g0 - w)^3
    double gapEq = std::max(0.05 * g0, g0 - wCenter);
    double kSoft = isFbar ? 0.0 : ((EPS0_VAC * area * vDrive * vDrive) / (gapEq * gapEq * gapEq));
    double kEff  = std::max(0.05 * kMech, kMech - kSoft);

    double omega0 = std::sqrt(kEff / mEff);
    res.resonanceFreqHz = omega0 / (2.0 * PIEZO_PI);

    // Equivalent BVD motional parameters & anti-resonance (with zero-bias / zero-coupling protection)
    double epsRel   = isFbar ? 9.5 : 1.0; // AlN relative permittivity (~9.5) vs air gap (1.0)
    double dPlate   = isFbar ? t : gapEq;
    double c0       = (epsRel * EPS0_VAC * area) / dPlate;
    double etaTrans = isFbar
        ? std::abs((E * effD31 * area) / t)
        : ((EPS0_VAC * area * std::abs(vDrive)) / (gapEq * gapEq) + std::abs(E * effD31 * W));
    const bool hasMotional = (etaTrans > 1e-18);

    double cm = hasMotional ? ((etaTrans * etaTrans) / kEff) : 0.0;
    double lm = hasMotional ? (mEff / (etaTrans * etaTrans)) : 1e30;
    double rm = hasMotional ? ((omega0 * lm) / Q) : 1e30;

    res.motionalCapacitanceF  = cm;
    res.motionalInductanceH   = lm;
    res.motionalResistanceOhm = rm;
    res.antiResonanceFreqHz   = res.resonanceFreqHz * std::sqrt(1.0 + cm / std::max(1e-24, c0));

    // Populate 2D clamped-clamped / membrane mode shape grid w(x, y)
    res.deflectionGridUm.resize(res.nx * res.ny);
    for (int iy = 0; iy < res.ny; ++iy) {
        double v = static_cast<double>(iy) / std::max(1, res.ny - 1);
        double shapeY = isFbar
            ? std::sin(PIEZO_PI * v)
            : (0.85 + 0.15 * std::sin(PIEZO_PI * v));
        for (int ix = 0; ix < res.nx; ++ix) {
            double u = static_cast<double>(ix) / std::max(1, res.nx - 1);
            // Clamped-clamped beam fundamental mode: 16 * u^2 * (1 - u)^2
            double shapeX = 16.0 * u * u * (1.0 - u) * (1.0 - u);
            res.deflectionGridUm[iy * res.nx + ix] = res.maxDeflectionUm * shapeX * shapeY;
        }
    }

    // Broadband impedance spectrum (121 points spanning 0.85 * fs to 1.15 * fp)
    const int nPts = 121;
    double fStart = std::max(1.0, 0.85 * res.resonanceFreqHz);
    double fStop  = std::max(fStart + 1.0, 1.15 * res.antiResonanceFreqHz);
    res.sweepFreqHz.resize(nPts);
    res.impedanceMagOhm.resize(nPts);
    res.impedancePhaseDeg.resize(nPts);

    for (int i = 0; i < nPts; ++i) {
        double f = fStart + (fStop - fStart) * (static_cast<double>(i) / (nPts - 1));
        double w = 2.0 * PIEZO_PI * f;
        std::complex<double> yTot(0.0, w * c0);
        if (hasMotional && cm > 1e-24) {
            std::complex<double> zMot(rm, w * lm - 1.0 / (w * cm));
            yTot += (1.0 / zMot);
        }
        std::complex<double> zTot = (std::abs(yTot) > 1e-30) ? (1.0 / yTot) : std::complex<double>(1e30, 0.0);

        res.sweepFreqHz[i]       = f;
        res.impedanceMagOhm[i]   = std::abs(zTot);
        res.impedancePhaseDeg[i] = std::arg(zTot) * (180.0 / PIEZO_PI);
    }

    return res;
}

} // namespace freyalab

