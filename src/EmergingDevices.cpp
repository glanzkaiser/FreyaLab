// EmergingDevices.cpp
#include "freyalab/EmergingDevices.h"

namespace {

inline double smoothMaxZero(double x, double k = 25.0) {
    double u = x * k;
    if (u > 35.0) return x;
    if (u < -35.0) return 0.0;
    return std::log1p(std::exp(u)) / k;
}

void stampFourTerminalMosJacobian(
    CsrMatrix& G, std::vector<double>& B,
    NetNode nD, NetNode nG, NetNode nS, NetNode nB,
    double ids, double gm, double gds, double gmb,
    double vds, double vgs, double vbs)
{
    MnaIndex d = MnaIndex::fromNetNode(nD);
    MnaIndex g = MnaIndex::fromNetNode(nG);
    MnaIndex s = MnaIndex::fromNetNode(nS);
    MnaIndex b = MnaIndex::fromNetNode(nB);

    double iEq = ids - (gm * vgs + gds * vds + gmb * vbs);

    if (d.isValid()) {
        G.addEntry(d, d,  gds);
        if (g.isValid()) G.addEntry(d, g,  gm);
        if (b.isValid()) G.addEntry(d, b,  gmb);
        if (s.isValid()) G.addEntry(d, s, -(gm + gds + gmb));
        addSafeRhs(B, d, -iEq);
    }
    if (s.isValid()) {
        if (d.isValid()) G.addEntry(s, d, -gds);
        if (g.isValid()) G.addEntry(s, g, -gm);
        if (b.isValid()) G.addEntry(s, b, -gmb);
        G.addEntry(s, s,  (gm + gds + gmb));
        addSafeRhs(B, s,  iEq);
    }
}

void appendFourTerminalSparsity(
    std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
    NetNode nD, NetNode nG, NetNode nS, NetNode nB)
{
    MnaIndex d = MnaIndex::fromNetNode(nD);
    MnaIndex g = MnaIndex::fromNetNode(nG);
    MnaIndex s = MnaIndex::fromNetNode(nS);
    MnaIndex b = MnaIndex::fromNetNode(nB);

    MnaIndex rows[2] = { d, s };
    MnaIndex cols[4] = { d, g, s, b };
    for (MnaIndex r : rows) {
        if (!r.isValid()) continue;
        for (MnaIndex c : cols) {
            if (c.isValid()) patterns.emplace_back(r, c);
        }
    }
}

} // namespace

// ============================================================================
// 1. Mos2Fet IMPLEMENTATION
// ============================================================================
Mos2Fet::Mos2Fet(const std::string& name, const std::vector<NetNode>& nodes, const Mos2FetParams& p)
    : Component(name, ComponentType::MOS2_FET, nodes), params(p) {}

double Mos2Fet::evalDrainCurrent(double vds, double vgs, double vt) const {
    double pol = params.isNChannel ? 1.0 : -1.0;
    double vgsPol = pol * vgs;
    double vdsPol = pol * vds;
    double dir = (vdsPol >= 0.0) ? 1.0 : -1.0;
    double vdsAbs = std::abs(vdsPol);
    double vgsEff = (vdsPol >= 0.0) ? vgsPol : (vgsPol - vdsPol);

    double cox = (3.9 * 8.854e-12) / std::max(0.4e-9, params.tox);
    double tempRatio = std::max(0.5, vt / 0.02586492);
    double muEff = params.mu0 * std::pow(tempRatio, -1.35);

    double vov = smoothMaxZero(vgsEff - params.vth0, 1.0 / (params.ssFactor * std::max(1e-3, vt)));
    double vsatCrit = (params.vsat * params.L) / std::max(1e-6, muEff);
    double vdsat = (vov * vsatCrit) / (vov + vsatCrit + 1e-9);
    double vdsEff = vdsAbs / std::pow(1.0 + std::pow(vdsAbs / (vdsat + 1e-6), 2.5), 0.4);

    double beta = muEff * cox * (params.W / std::max(1e-9, params.L));
    double iCore = beta * (vov * vdsEff - 0.5 * vdsEff * vdsEff) * (1.0 + params.lambda * vdsAbs);

    double wUm = std::max(0.01, params.W * 1e6);
    double rTot = (2.0 * params.rContact) / wUm;
    double iDamped = iCore / (1.0 + (beta * vov * rTot * 0.5));
    double iLeak = 1e-13 * (params.W / 1e-6) * std::tanh(vdsAbs / (2.0 * vt));

    return pol * dir * (iDamped + iLeak);
}

void Mos2Fet::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 3) return;
    NetNode nD = nodes[0], nG = nodes[1], nS = nodes[2];
    NetNode nB = (nodes.size() >= 4) ? nodes[3] : NetNode{0};

    double vd = getSafeVoltage(ctx.currentIterV, nD);
    double vg = getSafeVoltage(ctx.currentIterV, nG);
    double vs = getSafeVoltage(ctx.currentIterV, nS);
    double vb = getSafeVoltage(ctx.currentIterV, nB);

    double vds = vd - vs, vgs = vg - vs, vbs = vb - vs;
    double vt = getEffectiveThermalVoltage(ctx.thermalVoltage);
    constexpr double eps = 1e-5;

    double ids = evalDrainCurrent(vds, vgs, vt);
    double gm  = (evalDrainCurrent(vds, vgs + eps, vt) - evalDrainCurrent(vds, vgs - eps, vt)) / (2.0 * eps);
    double gds = std::max(1e-12, (evalDrainCurrent(vds + eps, vgs, vt) - evalDrainCurrent(vds - eps, vgs, vt)) / (2.0 * eps));

    stampFourTerminalMosJacobian(ctx.G, ctx.B, nD, nG, nS, nB, ids, gm, gds, 0.0, vds, vgs, vbs);
}

void Mos2Fet::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex) const {
    if (nodes.size() >= 3) {
        appendFourTerminalSparsity(patterns, nodes[0], nodes[1], nodes[2], (nodes.size() >= 4) ? nodes[3] : NetNode{0});
    }
}

double Mos2Fet::calculateCurrent(const SimulationContext& simCtx, MnaIndex) const {
    if (nodes.size() < 3) return 0.0;
    double vds = getSafeVoltage(simCtx.state, nodes[0]) - getSafeVoltage(simCtx.state, nodes[2]);
    double vgs = getSafeVoltage(simCtx.state, nodes[1]) - getSafeVoltage(simCtx.state, nodes[2]);
    return evalDrainCurrent(vds, vgs, getEffectiveThermalVoltage(simCtx.thermalVoltage));
}

double Mos2Fet::calculateVoltageDrop(const std::vector<double>& state) const {
    return (nodes.size() >= 3) ? (getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[2])) : 0.0;
}

void Mos2Fet::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>&, double omega,
                      const std::vector<double>& dcState, double) {
    if (nodes.size() < 3) return;
    MnaIndex d = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex g = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex s = MnaIndex::fromNetNode(nodes[2]);
    double vds = getSafeVoltage(dcState, nodes[0]) - getSafeVoltage(dcState, nodes[2]);
    double vgs = getSafeVoltage(dcState, nodes[1]) - getSafeVoltage(dcState, nodes[2]);
    double vt = getEffectiveThermalVoltage(0.02586492);
    double gm = (evalDrainCurrent(vds, vgs + 1e-5, vt) - evalDrainCurrent(vds, vgs - 1e-5, vt)) / 2e-5;
    double gds = std::max(1e-12, (evalDrainCurrent(vds + 1e-5, vgs, vt) - evalDrainCurrent(vds - 1e-5, vgs, vt)) / 2e-5);
    double cgg = ((3.9 * 8.854e-12) / std::max(0.4e-9, params.tox)) * params.W * params.L;
    std::complex<double> yCgs(0.0, omega * 0.65 * cgg);
    std::complex<double> yCgd(0.0, omega * 0.35 * cgg);

    if (d.isValid()) {
        A_c.addEntry(d, d, gds + yCgd);
        if (g.isValid()) A_c.addEntry(d, g, gm - yCgd);
        if (s.isValid()) A_c.addEntry(d, s, -(gm + gds));
    }
    if (s.isValid()) {
        if (d.isValid()) A_c.addEntry(s, d, -gds);
        if (g.isValid()) A_c.addEntry(s, g, -gm - yCgs);
        A_c.addEntry(s, s, gm + gds + yCgs);
    }
    if (g.isValid()) {
        A_c.addEntry(g, g, yCgs + yCgd);
        if (s.isValid()) A_c.addEntry(g, s, -yCgs);
        if (d.isValid()) A_c.addEntry(g, d, -yCgd);
    }
}

// ============================================================================
// 2. CntFet IMPLEMENTATION (1D BALLISTIC SUBBAND CONDUCTION)
// ============================================================================
CntFet::CntFet(const std::string& name, const std::vector<NetNode>& nodes, const CntFetParams& p)
    : Component(name, ComponentType::CNTFET, nodes), params(p) {}

double CntFet::evalDrainCurrent(double vds, double vgs, double vt) const {
    double pol = params.isNChannel ? 1.0 : -1.0;
    double vgsPol = pol * vgs;
    double vdsPol = pol * vds;
    double dir = (vdsPol >= 0.0) ? 1.0 : -1.0;
    double vdsAbs = std::abs(vdsPol);
    double vgsEff = (vdsPol >= 0.0) ? vgsPol : (vgsPol - vdsPol);

    double dNm = std::max(0.5, params.diameter * 1e9);
    double vthCnt = 0.42 / dNm;

    double screen = std::tanh(params.pitch / std::max(1.0e-9, 2.0 * params.tox));
    double cIns = (2.0 * 3.14159265358979323846 * params.epsR * 8.854e-12 * screen) /
                  std::log(1.0 + (2.0 * params.tox) / std::max(0.5e-9, params.diameter));
    double cQuant = 4.0e-10;
    double alphaG = cIns / (cIns + cQuant);

    constexpr double G0_CNT = 1.5496e-4;
    double psiS = alphaG * smoothMaxZero(vgsEff - vthCnt, 1.0 / std::max(1e-3, vt));
    double iTube = G0_CNT * params.ballisticEff * vt *
                   (std::log1p(std::exp(psiS / vt)) - std::log1p(std::exp((psiS - vdsAbs) / vt)));
    double iTot = static_cast<double>(std::max(1, params.tubes)) * iTube * (1.0 + params.lambda * vdsAbs);
    double iLeak = 1e-13 * params.tubes * std::tanh(vdsAbs / (2.0 * vt));
    return pol * dir * (iTot + iLeak);
}

void CntFet::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 3) return;
    NetNode nD = nodes[0], nG = nodes[1], nS = nodes[2];
    NetNode nB = (nodes.size() >= 4) ? nodes[3] : NetNode{0};

    double vd = getSafeVoltage(ctx.currentIterV, nD);
    double vg = getSafeVoltage(ctx.currentIterV, nG);
    double vs = getSafeVoltage(ctx.currentIterV, nS);
    double vb = getSafeVoltage(ctx.currentIterV, nB);

    double vds = vd - vs, vgs = vg - vs, vbs = vb - vs;
    double vt = getEffectiveThermalVoltage(ctx.thermalVoltage);
    constexpr double eps = 1e-5;

    double ids = evalDrainCurrent(vds, vgs, vt);
    double gm  = (evalDrainCurrent(vds, vgs + eps, vt) - evalDrainCurrent(vds, vgs - eps, vt)) / (2.0 * eps);
    double gds = std::max(1e-12, (evalDrainCurrent(vds + eps, vgs, vt) - evalDrainCurrent(vds - eps, vgs, vt)) / (2.0 * eps));

    stampFourTerminalMosJacobian(ctx.G, ctx.B, nD, nG, nS, nB, ids, gm, gds, 0.0, vds, vgs, vbs);
}

void CntFet::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex) const {
    if (nodes.size() >= 3) {
        appendFourTerminalSparsity(patterns, nodes[0], nodes[1], nodes[2], (nodes.size() >= 4) ? nodes[3] : NetNode{0});
    }
}

double CntFet::calculateCurrent(const SimulationContext& simCtx, MnaIndex) const {
    if (nodes.size() < 3) return 0.0;
    double vds = getSafeVoltage(simCtx.state, nodes[0]) - getSafeVoltage(simCtx.state, nodes[2]);
    double vgs = getSafeVoltage(simCtx.state, nodes[1]) - getSafeVoltage(simCtx.state, nodes[2]);
    return evalDrainCurrent(vds, vgs, getEffectiveThermalVoltage(simCtx.thermalVoltage));
}

double CntFet::calculateVoltageDrop(const std::vector<double>& state) const {
    return (nodes.size() >= 3) ? (getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[2])) : 0.0;
}

void CntFet::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>&, double omega,
                     const std::vector<double>& dcState, double) {
    if (nodes.size() < 3) return;
    MnaIndex d = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex g = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex s = MnaIndex::fromNetNode(nodes[2]);
    double vds = getSafeVoltage(dcState, nodes[0]) - getSafeVoltage(dcState, nodes[2]);
    double vgs = getSafeVoltage(dcState, nodes[1]) - getSafeVoltage(dcState, nodes[2]);
    double vt = getEffectiveThermalVoltage(0.02586492);
    double gm = (evalDrainCurrent(vds, vgs + 1e-5, vt) - evalDrainCurrent(vds, vgs - 1e-5, vt)) / 2e-5;
    double gds = std::max(1e-12, (evalDrainCurrent(vds + 1e-5, vgs, vt) - evalDrainCurrent(vds - 1e-5, vgs, vt)) / 2e-5);
    double cgg = static_cast<double>(params.tubes) * 2.5e-10 * params.L;
    std::complex<double> yCgs(0.0, omega * 0.6 * cgg);
    std::complex<double> yCgd(0.0, omega * 0.4 * cgg);

    if (d.isValid()) {
        A_c.addEntry(d, d, gds + yCgd);
        if (g.isValid()) A_c.addEntry(d, g, gm - yCgd);
        if (s.isValid()) A_c.addEntry(d, s, -(gm + gds));
    }
    if (s.isValid()) {
        if (d.isValid()) A_c.addEntry(s, d, -gds);
        if (g.isValid()) A_c.addEntry(s, g, -gm - yCgs);
        A_c.addEntry(s, s, gm + gds + yCgs);
    }
    if (g.isValid()) {
        A_c.addEntry(g, g, yCgs + yCgd);
        if (s.isValid()) A_c.addEntry(g, s, -yCgs);
        if (d.isValid()) A_c.addEntry(g, d, -yCgd);
    }
}

// ============================================================================
// 3. NcFet IMPLEMENTATION (STEEP-SLOPE NEGATIVE CAPACITANCE GATE)
// ============================================================================
NcFet::NcFet(const std::string& name, const std::vector<NetNode>& nodes, const NcFetParams& p)
    : Component(name, ComponentType::NCFET, nodes), params(p) {}

double NcFet::computeInternalGateVoltage(double vgs) const {
    double area = std::max(1e-16, params.W * params.L);
    double cFeMag = area / std::max(1e-3, 2.0 * std::abs(params.alphaFe) * params.tFe);
    double ratio = std::min(0.45, params.cMos / cFeMag);
    double aVolt = 1.0 / (1.0 - ratio);
    return aVolt * vgs;
}

double NcFet::evalDrainCurrent(double vds, double vgs, double vt) const {
    double pol = params.isNChannel ? 1.0 : -1.0;
    double vgsInt = computeInternalGateVoltage(pol * vgs);
    double vdsPol = pol * vds;
    double dir = (vdsPol >= 0.0) ? 1.0 : -1.0;
    double vdsAbs = std::abs(vdsPol);
    double vgsEff = (vdsPol >= 0.0) ? vgsInt : (vgsInt - vdsPol);

    double vov = smoothMaxZero(vgsEff - params.vth0, 1.0 / std::max(1e-3, vt));
    double iCore = 0.0;
    if (vdsAbs < vov) {
        iCore = params.kGain * (vov * vdsAbs - 0.5 * vdsAbs * vdsAbs) * (1.0 + params.lambda * vdsAbs);
    } else {
        iCore = 0.5 * params.kGain * vov * vov * (1.0 + params.lambda * vdsAbs);
    }
    double iLeak = 1e-13 * std::tanh(vdsAbs / (2.0 * vt));
    return pol * dir * (iCore + iLeak);
}

void NcFet::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 3) return;
    NetNode nD = nodes[0], nG = nodes[1], nS = nodes[2];
    NetNode nB = (nodes.size() >= 4) ? nodes[3] : NetNode{0};

    double vd = getSafeVoltage(ctx.currentIterV, nD);
    double vg = getSafeVoltage(ctx.currentIterV, nG);
    double vs = getSafeVoltage(ctx.currentIterV, nS);
    double vb = getSafeVoltage(ctx.currentIterV, nB);

    double vds = vd - vs, vgs = vg - vs, vbs = vb - vs;
    double vt = getEffectiveThermalVoltage(ctx.thermalVoltage);
    constexpr double eps = 1e-5;

    double ids = evalDrainCurrent(vds, vgs, vt);
    double gm  = (evalDrainCurrent(vds, vgs + eps, vt) - evalDrainCurrent(vds, vgs - eps, vt)) / (2.0 * eps);
    double gds = std::max(1e-12, (evalDrainCurrent(vds + eps, vgs, vt) - evalDrainCurrent(vds - eps, vgs, vt)) / (2.0 * eps));

    stampFourTerminalMosJacobian(ctx.G, ctx.B, nD, nG, nS, nB, ids, gm, gds, 0.0, vds, vgs, vbs);
}

void NcFet::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex) const {
    if (nodes.size() >= 3) {
        appendFourTerminalSparsity(patterns, nodes[0], nodes[1], nodes[2], (nodes.size() >= 4) ? nodes[3] : NetNode{0});
    }
}

double NcFet::calculateCurrent(const SimulationContext& simCtx, MnaIndex) const {
    if (nodes.size() < 3) return 0.0;
    double vds = getSafeVoltage(simCtx.state, nodes[0]) - getSafeVoltage(simCtx.state, nodes[2]);
    double vgs = getSafeVoltage(simCtx.state, nodes[1]) - getSafeVoltage(simCtx.state, nodes[2]);
    return evalDrainCurrent(vds, vgs, getEffectiveThermalVoltage(simCtx.thermalVoltage));
}

double NcFet::calculateVoltageDrop(const std::vector<double>& state) const {
    return (nodes.size() >= 3) ? (getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[2])) : 0.0;
}

void NcFet::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>&, double omega,
                    const std::vector<double>& dcState, double) {
    if (nodes.size() < 3) return;
    MnaIndex d = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex g = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex s = MnaIndex::fromNetNode(nodes[2]);
    double vds = getSafeVoltage(dcState, nodes[0]) - getSafeVoltage(dcState, nodes[2]);
    double vgs = getSafeVoltage(dcState, nodes[1]) - getSafeVoltage(dcState, nodes[2]);
    double vt = getEffectiveThermalVoltage(0.02586492);
    double gm = (evalDrainCurrent(vds, vgs + 1e-5, vt) - evalDrainCurrent(vds, vgs - 1e-5, vt)) / 2e-5;
    double gds = std::max(1e-12, (evalDrainCurrent(vds + 1e-5, vgs, vt) - evalDrainCurrent(vds - 1e-5, vgs, vt)) / 2e-5);
    double cTotal = params.cMos * 1.45;
    std::complex<double> yCgs(0.0, omega * 0.65 * cTotal);
    std::complex<double> yCgd(0.0, omega * 0.35 * cTotal);

    if (d.isValid()) {
        A_c.addEntry(d, d, gds + yCgd);
        if (g.isValid()) A_c.addEntry(d, g, gm - yCgd);
        if (s.isValid()) A_c.addEntry(d, s, -(gm + gds));
    }
    if (s.isValid()) {
        if (d.isValid()) A_c.addEntry(s, d, -gds);
        if (g.isValid()) A_c.addEntry(s, g, -gm - yCgs);
        A_c.addEntry(s, s, gm + gds + yCgs);
    }
    if (g.isValid()) {
        A_c.addEntry(g, g, yCgs + yCgd);
        if (s.isValid()) A_c.addEntry(g, s, -yCgs);
        if (d.isValid()) A_c.addEntry(g, d, -yCgd);
    }
}

// ============================================================================
// 4. MramCell IMPLEMENTATION (STT-MRAM MTJ)
// ============================================================================
MramCell::MramCell(const std::string& name, const std::vector<NetNode>& nodes, const MramParams& p)
    : Component(name, ComponentType::MRAM_CELL, nodes), params(p),
      magState(p.initialMag), committedMagState(p.initialMag), checkpointMagState(p.initialMag) {}

double MramCell::evalConductance(double vCell, double mVal) const {
    double mClamped = std::max(-1.0, std::min(1.0, mVal));
    double tmrEff = params.tmrRatio / (1.0 + std::pow(vCell / std::max(0.05, params.vHalfTmr), 2.0));
    double rEff = params.rParallel * (1.0 + 0.5 * (1.0 + mClamped) * tmrEff);
    return 1.0 / std::max(10.0, rEff);
}

double MramCell::advanceMagnetization(double vCell, double dt) const {
    if (dt <= 0.0) return committedMagState;
    double gCur = evalConductance(vCell, committedMagState);
    double iCell = vCell * gCur;
    double ratio = iCell / std::max(1e-9, params.ic0);
    if (std::abs(ratio) <= 1.0) return committedMagState;

    double drive = (std::abs(ratio) - 1.0) * ((ratio > 0.0) ? 1.0 : -1.0);
    double dm = (dt / std::max(1e-12, params.tauSwitch)) * drive * (1.0 - 0.85 * committedMagState * committedMagState);
    return std::max(-1.0, std::min(1.0, committedMagState + dm));
}

void MramCell::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 2) return;
    MnaIndex n1 = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex n2 = MnaIndex::fromNetNode(nodes[1]);

    double vCell = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);
    double mEff = (ctx.orderStep > 0) ? advanceMagnetization(vCell, ctx.dt) : committedMagState;
    if (!ctx.isTrialEvaluation) magState = mEff;

    double gEff = evalConductance(vCell, mEff);
    constexpr double eps = 1e-5;
    double i0 = vCell * gEff;
    double iP = (vCell + eps) * evalConductance(vCell + eps, (ctx.orderStep > 0) ? advanceMagnetization(vCell + eps, ctx.dt) : mEff);
    double gDiff = std::max(1e-12, (iP - i0) / eps);
    double iEq = i0 - gDiff * vCell;

    if (n1.isValid()) {
        ctx.G.addEntry(n1, n1, gDiff);
        if (n2.isValid()) ctx.G.addEntry(n1, n2, -gDiff);
        addSafeRhs(ctx.B, n1, -iEq);
    }
    if (n2.isValid()) {
        if (n1.isValid()) ctx.G.addEntry(n2, n1, -gDiff);
        ctx.G.addEntry(n2, n2, gDiff);
        addSafeRhs(ctx.B, n2, iEq);
    }
}

void MramCell::updateHistory(const MnaMatrixContext& ctx) {
    if (nodes.size() < 2) return;
    double vCell = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);
    magState = (ctx.orderStep > 0) ? advanceMagnetization(vCell, ctx.dt) : committedMagState;
    committedMagState = magState;
}

void MramCell::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex) const {
    if (nodes.size() < 2) return;
    MnaIndex n1 = MnaIndex::fromNetNode(nodes[0]), n2 = MnaIndex::fromNetNode(nodes[1]);
    if (n1.isValid()) patterns.emplace_back(n1, n1);
    if (n2.isValid()) patterns.emplace_back(n2, n2);
    if (n1.isValid() && n2.isValid()) {
        patterns.emplace_back(n1, n2);
        patterns.emplace_back(n2, n1);
    }
}

double MramCell::calculateCurrent(const SimulationContext& simCtx, MnaIndex) const {
    if (nodes.size() < 2) return 0.0;
    double vCell = getSafeVoltage(simCtx.state, nodes[0]) - getSafeVoltage(simCtx.state, nodes[1]);
    return vCell * evalConductance(vCell, magState);
}

double MramCell::calculateVoltageDrop(const std::vector<double>& state) const {
    return (nodes.size() >= 2) ? (getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1])) : 0.0;
}

void MramCell::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>&, double,
                       const std::vector<double>& dcState, double) {
    if (nodes.size() < 2) return;
    MnaIndex n1 = MnaIndex::fromNetNode(nodes[0]), n2 = MnaIndex::fromNetNode(nodes[1]);
    double vCell = getSafeVoltage(dcState, nodes[0]) - getSafeVoltage(dcState, nodes[1]);
    double g = evalConductance(vCell, magState);
    if (n1.isValid()) A_c.addEntry(n1, n1, g);
    if (n2.isValid()) A_c.addEntry(n2, n2, g);
    if (n1.isValid() && n2.isValid()) {
        A_c.addEntry(n1, n2, -g);
        A_c.addEntry(n2, n1, -g);
    }
}

void MramCell::resetState() {
    magState = committedMagState = checkpointMagState = params.initialMag;
}
void MramCell::saveCheckpoint() {
    checkpointMagState = committedMagState;
}
void MramCell::restoreCheckpoint() {
    magState = committedMagState = checkpointMagState;
}

// ============================================================================
// 5. ReRamCell IMPLEMENTATION (OXIDE CONDUCTIVE FILAMENT)
// ============================================================================
ReRamCell::ReRamCell(const std::string& name, const std::vector<NetNode>& nodes, const ReRamParams& p)
    : Component(name, ComponentType::RERAM_CELL, nodes), params(p),
      gapM(p.initialGap), committedGapM(p.initialGap), checkpointGapM(p.initialGap) {}

double ReRamCell::evalCurrent(double vCell, double gapVal) const {
    double gClamped = std::max(params.gMin, std::min(params.gMax, gapVal));
    return params.i0 * std::exp(-gClamped / std::max(1e-11, params.g0)) *
           std::sinh(vCell / std::max(0.02, params.v0));
}

double ReRamCell::advanceGap(double vCell, double dt) const {
    if (dt <= 0.0) return committedGapM;
    double dgDt = 0.0;
    if (vCell > params.vSet) {
        dgDt = -params.vel0 * std::sinh((vCell - params.vSet) / std::max(0.05, params.v0));
    } else if (vCell < params.vReset) {
        dgDt = params.vel0 * std::sinh((params.vReset - vCell) / std::max(0.05, params.v0));
    }
    return std::max(params.gMin, std::min(params.gMax, committedGapM + dgDt * dt));
}

void ReRamCell::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 2) return;
    MnaIndex n1 = MnaIndex::fromNetNode(nodes[0]), n2 = MnaIndex::fromNetNode(nodes[1]);

    double vCell = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);
    double gEff = (ctx.orderStep > 0) ? advanceGap(vCell, ctx.dt) : committedGapM;
    if (!ctx.isTrialEvaluation) gapM = gEff;

    constexpr double eps = 1e-5;
    double i0 = evalCurrent(vCell, gEff);
    double gPlus = (ctx.orderStep > 0) ? advanceGap(vCell + eps, ctx.dt) : gEff;
    double gDiff = std::max(1e-12, (evalCurrent(vCell + eps, gPlus) - i0) / eps);
    double iEq = i0 - gDiff * vCell;

    if (n1.isValid()) {
        ctx.G.addEntry(n1, n1, gDiff);
        if (n2.isValid()) ctx.G.addEntry(n1, n2, -gDiff);
        addSafeRhs(ctx.B, n1, -iEq);
    }
    if (n2.isValid()) {
        if (n1.isValid()) ctx.G.addEntry(n2, n1, -gDiff);
        ctx.G.addEntry(n2, n2, gDiff);
        addSafeRhs(ctx.B, n2, iEq);
    }
}

void ReRamCell::updateHistory(const MnaMatrixContext& ctx) {
    if (nodes.size() < 2) return;
    double vCell = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);
    gapM = (ctx.orderStep > 0) ? advanceGap(vCell, ctx.dt) : committedGapM;
    committedGapM = gapM;
}

void ReRamCell::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex) const {
    if (nodes.size() < 2) return;
    MnaIndex n1 = MnaIndex::fromNetNode(nodes[0]), n2 = MnaIndex::fromNetNode(nodes[1]);
    if (n1.isValid()) patterns.emplace_back(n1, n1);
    if (n2.isValid()) patterns.emplace_back(n2, n2);
    if (n1.isValid() && n2.isValid()) {
        patterns.emplace_back(n1, n2);
        patterns.emplace_back(n2, n1);
    }
}

double ReRamCell::calculateCurrent(const SimulationContext& simCtx, MnaIndex) const {
    if (nodes.size() < 2) return 0.0;
    double vCell = getSafeVoltage(simCtx.state, nodes[0]) - getSafeVoltage(simCtx.state, nodes[1]);
    return evalCurrent(vCell, gapM);
}

double ReRamCell::calculateVoltageDrop(const std::vector<double>& state) const {
    return (nodes.size() >= 2) ? (getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1])) : 0.0;
}

void ReRamCell::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>&, double,
                        const std::vector<double>& dcState, double) {
    if (nodes.size() < 2) return;
    MnaIndex n1 = MnaIndex::fromNetNode(nodes[0]), n2 = MnaIndex::fromNetNode(nodes[1]);
    double vCell = getSafeVoltage(dcState, nodes[0]) - getSafeVoltage(dcState, nodes[1]);
    double g = std::max(1e-12, (evalCurrent(vCell + 1e-5, gapM) - evalCurrent(vCell, gapM)) / 1e-5);
    if (n1.isValid()) A_c.addEntry(n1, n1, g);
    if (n2.isValid()) A_c.addEntry(n2, n2, g);
    if (n1.isValid() && n2.isValid()) {
        A_c.addEntry(n1, n2, -g);
        A_c.addEntry(n2, n1, -g);
    }
}

void ReRamCell::resetState() {
    gapM = committedGapM = checkpointGapM = params.initialGap;
}
void ReRamCell::saveCheckpoint() {
    checkpointGapM = committedGapM;
}
void ReRamCell::restoreCheckpoint() {
    gapM = committedGapM = checkpointGapM;
}

// ============================================================================
// 6. FeFetCell IMPLEMENTATION (HYSTERETIC HZO FERROELECTRIC TRANSISTOR)
// ============================================================================
FeFetCell::FeFetCell(const std::string& name, const std::vector<NetNode>& nodes, const FeFetParams& p)
    : Component(name, ComponentType::FEFET_CELL, nodes), params(p),
      polState(p.initialPol), committedPolState(p.initialPol), checkpointPolState(p.initialPol) {}

double FeFetCell::advancePolarization(double vgs, double dt) const {
    if (dt <= 0.0) return committedPolState;
    double pol = params.isNChannel ? 1.0 : -1.0;
    double vgPol = pol * vgs;
    double vc = std::max(0.1, params.vCoercive);

    double pTarget = std::tanh(3.5 * (vgPol / vc));
    double rateScale = std::exp(std::min(8.0, (std::abs(vgPol) - vc) / (0.25 * vc)));
    double alpha = 1.0 - std::exp(-(dt * rateScale) / std::max(1e-12, params.tauPol));
    double pNext = committedPolState + alpha * (pTarget - committedPolState);
    return std::max(-1.0, std::min(1.0, pNext));
}

double FeFetCell::evalDrainCurrent(double vds, double vgs, double polVal, double vt) const {
    double pol = params.isNChannel ? 1.0 : -1.0;
    double vgsPol = pol * vgs;
    double vdsPol = pol * vds;
    double dir = (vdsPol >= 0.0) ? 1.0 : -1.0;
    double vdsAbs = std::abs(vdsPol);
    double vgsEff = (vdsPol >= 0.0) ? vgsPol : (vgsPol - vdsPol);

    double vthEff = params.vthCenter - 0.5 * params.memoryWindow * polVal;
    double vov = smoothMaxZero(vgsEff - vthEff, 1.0 / std::max(1e-3, vt));
    double iCore = (vdsAbs < vov)
        ? params.kGain * (vov * vdsAbs - 0.5 * vdsAbs * vdsAbs) * (1.0 + params.lambda * vdsAbs)
        : 0.5 * params.kGain * vov * vov * (1.0 + params.lambda * vdsAbs);
    double iLeak = 1e-13 * std::tanh(vdsAbs / (2.0 * vt));
    return pol * dir * (iCore + iLeak);
}

void FeFetCell::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 3) return;
    NetNode nD = nodes[0], nG = nodes[1], nS = nodes[2];
    NetNode nB = (nodes.size() >= 4) ? nodes[3] : NetNode{0};

    double vd = getSafeVoltage(ctx.currentIterV, nD);
    double vg = getSafeVoltage(ctx.currentIterV, nG);
    double vs = getSafeVoltage(ctx.currentIterV, nS);
    double vb = getSafeVoltage(ctx.currentIterV, nB);

    double vds = vd - vs, vgs = vg - vs, vbs = vb - vs;
    double pEff = (ctx.orderStep > 0) ? advancePolarization(vgs, ctx.dt) : committedPolState;
    if (!ctx.isTrialEvaluation) polState = pEff;

    double vt = getEffectiveThermalVoltage(ctx.thermalVoltage);
    constexpr double eps = 1e-5;

    double ids = evalDrainCurrent(vds, vgs, pEff, vt);
    double pPlus = (ctx.orderStep > 0) ? advancePolarization(vgs + eps, ctx.dt) : pEff;
    double pMinus = (ctx.orderStep > 0) ? advancePolarization(vgs - eps, ctx.dt) : pEff;
    double gm = (evalDrainCurrent(vds, vgs + eps, pPlus, vt) - evalDrainCurrent(vds, vgs - eps, pMinus, vt)) / (2.0 * eps);
    double gds = std::max(1e-12, (evalDrainCurrent(vds + eps, vgs, pEff, vt) - evalDrainCurrent(vds - eps, vgs, pEff, vt)) / (2.0 * eps));

    stampFourTerminalMosJacobian(ctx.G, ctx.B, nD, nG, nS, nB, ids, gm, gds, 0.0, vds, vgs, vbs);
}

void FeFetCell::updateHistory(const MnaMatrixContext& ctx) {
    if (nodes.size() < 3) return;
    double vgs = getSafeVoltage(ctx.currentIterV, nodes[1]) - getSafeVoltage(ctx.currentIterV, nodes[2]);
    polState = (ctx.orderStep > 0) ? advancePolarization(vgs, ctx.dt) : committedPolState;
    committedPolState = polState;
}

void FeFetCell::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex) const {
    if (nodes.size() >= 3) {
        appendFourTerminalSparsity(patterns, nodes[0], nodes[1], nodes[2], (nodes.size() >= 4) ? nodes[3] : NetNode{0});
    }
}

double FeFetCell::calculateCurrent(const SimulationContext& simCtx, MnaIndex) const {
    if (nodes.size() < 3) return 0.0;
    double vds = getSafeVoltage(simCtx.state, nodes[0]) - getSafeVoltage(simCtx.state, nodes[2]);
    double vgs = getSafeVoltage(simCtx.state, nodes[1]) - getSafeVoltage(simCtx.state, nodes[2]);
    return evalDrainCurrent(vds, vgs, polState, getEffectiveThermalVoltage(simCtx.thermalVoltage));
}

double FeFetCell::calculateVoltageDrop(const std::vector<double>& state) const {
    return (nodes.size() >= 3) ? (getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[2])) : 0.0;
}

void FeFetCell::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>&, double omega,
                        const std::vector<double>& dcState, double) {
    if (nodes.size() < 3) return;
    MnaIndex d = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex g = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex s = MnaIndex::fromNetNode(nodes[2]);
    double vds = getSafeVoltage(dcState, nodes[0]) - getSafeVoltage(dcState, nodes[2]);
    double vgs = getSafeVoltage(dcState, nodes[1]) - getSafeVoltage(dcState, nodes[2]);
    double vt = getEffectiveThermalVoltage(0.02586492);
    double gm = (evalDrainCurrent(vds, vgs + 1e-5, polState, vt) - evalDrainCurrent(vds, vgs - 1e-5, polState, vt)) / 2e-5;
    double gds = std::max(1e-12, (evalDrainCurrent(vds + 1e-5, vgs, polState, vt) - evalDrainCurrent(vds - 1e-5, vgs, polState, vt)) / 2e-5);
    double cgg = 2.2e-15 * (params.W / 0.4e-6) * (params.L / 20e-9);
    std::complex<double> yCgs(0.0, omega * 0.65 * cgg);
    std::complex<double> yCgd(0.0, omega * 0.35 * cgg);

    if (d.isValid()) {
        A_c.addEntry(d, d, gds + yCgd);
        if (g.isValid()) A_c.addEntry(d, g, gm - yCgd);
        if (s.isValid()) A_c.addEntry(d, s, -(gm + gds));
    }
    if (s.isValid()) {
        if (d.isValid()) A_c.addEntry(s, d, -gds);
        if (g.isValid()) A_c.addEntry(s, g, -gm - yCgs);
        A_c.addEntry(s, s, gm + gds + yCgs);
    }
    if (g.isValid()) {
        A_c.addEntry(g, g, yCgs + yCgd);
        if (s.isValid()) A_c.addEntry(g, s, -yCgs);
        if (d.isValid()) A_c.addEntry(g, d, -yCgd);
    }
}

void FeFetCell::resetState() {
    polState = committedPolState = checkpointPolState = params.initialPol;
}
void FeFetCell::saveCheckpoint() {
    checkpointPolState = committedPolState;
}
void FeFetCell::restoreCheckpoint() {
    polState = committedPolState = checkpointPolState;
}
// ============================================================================
// 7. MemristorCell IMPLEMENTATION (HP TiO2, VTEAM & YAKOPCIC THRESHOLD MODELS)
// ============================================================================
MemristorCell::MemristorCell(const std::string& name, const std::vector<NetNode>& nodes, const MemristorParams& p)
    : Component(name, ComponentType::MEMRISTOR_CELL, nodes), params(p),
      stateX(p.initialX), committedStateX(p.initialX), checkpointStateX(p.initialX) {}

double MemristorCell::evalResistance(double xVal) const {
    double x = std::max(0.0, std::min(1.0, xVal));
    if (params.modelKind == MemristorModelKind::YAKOPCIC) {
        double aEff = 0.5 * (std::max(1e-12, params.a1) + std::max(1e-12, params.a2));
        double g0   = std::max(1e-12, x * aEff * std::max(1e-3, params.bSinh));
        return 1.0 / g0;
    }
    if (params.modelKind == MemristorModelKind::VTEAM && params.vteamExpIv) {
        double rOnSafe  = std::max(1.0, params.rOn);
        double rOffSafe = std::max(rOnSafe, params.rOff);
        double lambda   = std::log(rOffSafe / rOnSafe);
        return rOnSafe * std::exp(lambda * (1.0 - x));
    }
    double rMem = params.rOn * x + params.rOff * (1.0 - x);
    return std::max(1.0, rMem);
}

double MemristorCell::evalCurrent(double vCell, double xVal) const {
    double x = std::max(0.0, std::min(1.0, xVal));
    if (params.modelKind == MemristorModelKind::YAKOPCIC) {
        double aCoeff = (vCell >= 0.0) ? params.a1 : params.a2;
        double arg    = std::clamp(params.bSinh * vCell, -30.0, 30.0);
        return x * aCoeff * std::sinh(arg) + 1e-12 * vCell;
    }
    return vCell / evalResistance(x);
}

double MemristorCell::evalWindow(double xVal, double iCell) const {
    double x = std::max(0.0, std::min(1.0, xVal));
    int p2 = 2 * std::max(1, params.windowOrderP);
    if (params.useBiolekWindow) {
        double sgnStep = (iCell >= 0.0) ? 1.0 : 0.0;
        double u = x - sgnStep;
        return std::max(0.0, 1.0 - std::pow(u, p2));
    }
    return std::max(0.0, 1.0 - std::pow(2.0 * x - 1.0, p2));
}

double MemristorCell::advanceStateX(double vCell, double dt) const {
    if (dt <= 0.0) return committedStateX;
    const double x = committedStateX;
    double dxDt = 0.0;

    if (params.modelKind == MemristorModelKind::VTEAM) {
        // Kvatinsky VTEAM voltage-threshold state equation
        double vOnSafe  = std::max(1e-4, params.vOn);
        double vOffSafe = std::min(-1e-4, params.vOff);
        if (vCell > vOnSafe) {
            double overdrive = (vCell / vOnSafe) - 1.0;
            double winOn = evalWindow(x, 1.0);
            dxDt = std::abs(params.kOn) * std::pow(overdrive, std::max(0.1, params.alphaOn)) * winOn;
        } else if (vCell < vOffSafe) {
            double overdrive = (vCell / vOffSafe) - 1.0; // > 0 since both vCell and vOffSafe < 0
            double winOff = evalWindow(x, -1.0);
            dxDt = -std::abs(params.kOff) * std::pow(overdrive, std::max(0.1, params.alphaOff)) * winOff;
        }
    } else if (params.modelKind == MemristorModelKind::YAKOPCIC) {
        // Yakopcic asymmetric exponential threshold dynamics with smooth boundary windowing
        double vpSafe = std::max(1e-4, params.vp);
        double vnSafe = std::max(1e-4, std::abs(params.vn));
        if (vCell > vpSafe) {
            double gDrive = params.ap * (std::exp(std::min(20.0, vCell)) - std::exp(std::min(20.0, vpSafe)));
            double fWin = 1.0;
            if (x >= params.xp && params.xp < 1.0) {
                double denom = std::max(1e-6, 1.0 - params.xp);
                fWin = std::exp(-params.alphap * (x - params.xp)) * ((1.0 - x) / denom);
            }
            dxDt = gDrive * std::max(0.0, fWin);
        } else if (vCell < -vnSafe) {
            double gDrive = -params.an * (std::exp(std::min(20.0, -vCell)) - std::exp(std::min(20.0, vnSafe)));
            double fWin = 1.0;
            if (x <= (1.0 - params.xn) && params.xn < 1.0) {
                double denom = std::max(1e-6, 1.0 - params.xn);
                fWin = std::exp(params.alphan * (x + params.xn - 1.0)) * (x / denom);
            }
            dxDt = gDrive * std::max(0.0, fWin);
        }
    } else {
        // Default HP TiO2 linear / Biolek ion-drift
        double rCur = evalResistance(x);
        double iCell = vCell / rCur;
        double kDrift = (params.muV * params.rOn) / std::max(1e-20, params.dFilm * params.dFilm);
        dxDt = kDrift * iCell * evalWindow(x, iCell);
    }

    return std::max(0.0, std::min(1.0, x + dxDt * dt));
}

void MemristorCell::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 2) return;
    MnaIndex n1 = MnaIndex::fromNetNode(nodes[0]), n2 = MnaIndex::fromNetNode(nodes[1]);

    double vCell = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);
    double xEff = (ctx.orderStep > 0) ? advanceStateX(vCell, ctx.dt) : committedStateX;
    if (!ctx.isTrialEvaluation) stateX = xEff;

    constexpr double eps = 1e-5;
    double i0 = evalCurrent(vCell, xEff);
    double xPlus = (ctx.orderStep > 0) ? advanceStateX(vCell + eps, ctx.dt) : xEff;
    double iPlus = evalCurrent(vCell + eps, xPlus);
    double gDiff = std::max(1e-12, (iPlus - i0) / eps);
    double iEq = i0 - gDiff * vCell;

    if (n1.isValid()) {
        ctx.G.addEntry(n1, n1, gDiff);
        if (n2.isValid()) ctx.G.addEntry(n1, n2, -gDiff);
        addSafeRhs(ctx.B, n1, -iEq);
    }
    if (n2.isValid()) {
        if (n1.isValid()) ctx.G.addEntry(n2, n1, -gDiff);
        ctx.G.addEntry(n2, n2, gDiff);
        addSafeRhs(ctx.B, n2, iEq);
    }
}

void MemristorCell::updateHistory(const MnaMatrixContext& ctx) {
    if (nodes.size() < 2) return;
    double vCell = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);
    stateX = (ctx.orderStep > 0) ? advanceStateX(vCell, ctx.dt) : committedStateX;
    committedStateX = stateX;
}

void MemristorCell::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex) const {
    if (nodes.size() < 2) return;
    MnaIndex n1 = MnaIndex::fromNetNode(nodes[0]), n2 = MnaIndex::fromNetNode(nodes[1]);
    if (n1.isValid()) patterns.emplace_back(n1, n1);
    if (n2.isValid()) patterns.emplace_back(n2, n2);
    if (n1.isValid() && n2.isValid()) {
        patterns.emplace_back(n1, n2);
        patterns.emplace_back(n2, n1);
    }
}

double MemristorCell::calculateCurrent(const SimulationContext& simCtx, MnaIndex) const {
    if (nodes.size() < 2) return 0.0;
    double vCell = getSafeVoltage(simCtx.state, nodes[0]) - getSafeVoltage(simCtx.state, nodes[1]);
    return evalCurrent(vCell, stateX);
}

double MemristorCell::calculateVoltageDrop(const std::vector<double>& state) const {
    return (nodes.size() >= 2) ? (getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1])) : 0.0;
}

void MemristorCell::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>&, double,
                            const std::vector<double>& dcState, double) {
    if (nodes.size() < 2) return;
    MnaIndex n1 = MnaIndex::fromNetNode(nodes[0]), n2 = MnaIndex::fromNetNode(nodes[1]);
    double vCell = getSafeVoltage(dcState, nodes[0]) - getSafeVoltage(dcState, nodes[1]);
    constexpr double eps = 1e-5;
    double g = std::max(1e-12, (evalCurrent(vCell + eps, stateX) - evalCurrent(vCell, stateX)) / eps);
    if (n1.isValid()) A_c.addEntry(n1, n1, g);
    if (n2.isValid()) A_c.addEntry(n2, n2, g);
    if (n1.isValid() && n2.isValid()) {
        A_c.addEntry(n1, n2, -g);
        A_c.addEntry(n2, n1, -g);
    }
}

void MemristorCell::resetState() {
    stateX = committedStateX = checkpointStateX = params.initialX;
}
void MemristorCell::saveCheckpoint() {
    checkpointStateX = committedStateX;
}
void MemristorCell::restoreCheckpoint() {
    stateX = committedStateX = checkpointStateX;
}
