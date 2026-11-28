#include "freyalab/TransmissionLine.h"
#include "freyalab/math.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace freyalab {

LossyTransmissionLine::LossyTransmissionLine(const std::string& name,
                                             const std::vector<NetNode>& terminalNodes,
                                             const LossyLineParameters& lineParams)
    : Component(name, ComponentType::TRANSMISSION_LINE, terminalNodes),
      params(lineParams)
{
    if (nodes.size() < 4) {
        throw std::invalid_argument("LossyTransmissionLine [" + name + "] requires 4 nodes: P1+ P1- P2+ P2-.");
    }
    if (params.length <= 0.0 || params.L_per_m <= 0.0 || params.C_per_m <= 0.0) {
        throw std::invalid_argument("LossyTransmissionLine [" + name + "] requires positive L, C, and length.");
    }

    Z0 = std::sqrt(params.L_per_m / params.C_per_m);
    delayTd = params.length * std::sqrt(params.L_per_m * params.C_per_m);

    double totalR = std::max(0.0, params.R_per_m * params.length);
    double totalG = std::max(0.0, params.G_per_m * params.length);
    double exponent = -0.5 * (totalR / Z0 + totalG * Z0);
    attenFactor = std::exp(std::max(-40.0, exponent));
}

void LossyTransmissionLine::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                                               MnaIndex extraIdx) const {
    (void)extraIdx;
    if (nodes.size() < 4) return;

    // Stamp full 4x4 port coupling footprint so both DC resistive bridge and AC Y12/Y21 fit in CSR
    for (size_t i = 0; i < 4; ++i) {
        MnaIndex ri = MnaIndex::fromNetNode(nodes[i]);
        if (!ri.isValid()) continue;
        for (size_t j = 0; j < 4; ++j) {
            MnaIndex cj = MnaIndex::fromNetNode(nodes[j]);
            if (cj.isValid()) {
                patterns.push_back({ri, cj});
            }
        }
    }
}


void LossyTransmissionLine::interpolateDelayedWaves(double targetTime,
                                                    double& v1Delayed, double& i1Delayed,
                                                    double& v2Delayed, double& i2Delayed) const {
    if (historyBuffer.empty()) {
        v1Delayed = i1Delayed = v2Delayed = i2Delayed = 0.0;
        return;
    }
    if (targetTime <= historyBuffer.front().time) {
        const auto& pt = historyBuffer.front();
        v1Delayed = pt.v1; i1Delayed = pt.i1;
        v2Delayed = pt.v2; i2Delayed = pt.i2;
        return;
    }
    if (targetTime >= historyBuffer.back().time) {
        const auto& pt = historyBuffer.back();
        v1Delayed = pt.v1; i1Delayed = pt.i1;
        v2Delayed = pt.v2; i2Delayed = pt.i2;
        return;
    }

    // Binary search for bracket [it-1, it] straddling targetTime = t - Td
    auto it = std::lower_bound(historyBuffer.begin(), historyBuffer.end(), targetTime,
                               [](const WaveHistoryPoint& pt, double tVal) {
                                   return pt.time < tVal;
                               });
    if (it == historyBuffer.begin()) {
        v1Delayed = it->v1; i1Delayed = it->i1;
        v2Delayed = it->v2; i2Delayed = it->i2;
        return;
    }

    const auto& p1 = *(it - 1);
    const auto& p2 = *it;
    double span = p2.time - p1.time;
    double alpha = (span > 1e-24) ? (targetTime - p1.time) / span : 0.0;

    v1Delayed = p1.v1 + alpha * (p2.v1 - p1.v1);
    i1Delayed = p1.i1 + alpha * (p2.i1 - p1.i1);
    v2Delayed = p1.v2 + alpha * (p2.v2 - p1.v2);
    i2Delayed = p1.i2 + alpha * (p2.i2 - p1.i2);
}

void LossyTransmissionLine::stamp(MnaMatrixContext& ctx) {
    MnaIndex p1p = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex p1n = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex p2p = MnaIndex::fromNetNode(nodes[2]);
    MnaIndex p2n = MnaIndex::fromNetNode(nodes[3]);

    auto stampDifferentialG = [&](MnaIndex a, MnaIndex b, double gVal) {
        if (a.isValid()) ctx.G.addValue(a.idx, a.idx, gVal);
        if (b.isValid()) ctx.G.addValue(b.idx, b.idx, gVal);
        if (a.isValid() && b.isValid()) {
            ctx.G.addValue(a.idx, b.idx, -gVal);
            ctx.G.addValue(b.idx, a.idx, -gVal);
        }
    };

    double totalR = params.R_per_m * params.length;
    double totalG = params.G_per_m * params.length;

    // DC Operating Point (orderStep == 0 or dt <= 0): exact series R_total + shunt G_total/2 pi-model
    if (ctx.orderStep == 0 || ctx.dt <= 0.0) {
        double gSeries = (totalR > 1e-9) ? (1.0 / totalR) : 1e6;
        double gShunt  = 0.5 * totalG + 1e-12;

        stampDifferentialG(p1p, p1n, gShunt);
        stampDifferentialG(p2p, p2n, gShunt);

        // Series conductance between Port 1 differential and Port 2 differential
        auto addCoupled = [&](MnaIndex r, MnaIndex c, double val) {
            if (r.isValid() && c.isValid()) ctx.G.addValue(r.idx, c.idx, val);
        };
        addCoupled(p1p, p1p,  gSeries); addCoupled(p1n, p1n,  gSeries);
        addCoupled(p1p, p1n, -gSeries); addCoupled(p1n, p1p, -gSeries);

        addCoupled(p2p, p2p,  gSeries); addCoupled(p2n, p2n,  gSeries);
        addCoupled(p2p, p2n, -gSeries); addCoupled(p2n, p2p, -gSeries);

        addCoupled(p1p, p2p, -gSeries); addCoupled(p2p, p1p, -gSeries);
        addCoupled(p1n, p2n, -gSeries); addCoupled(p2n, p1n, -gSeries);
        addCoupled(p1p, p2n,  gSeries); addCoupled(p2n, p1p,  gSeries);
        addCoupled(p1n, p2p,  gSeries); addCoupled(p2p, p1n,  gSeries);
        return;
    }

    // Transient TR-BDF2: Method of Characteristics + Recursive Dispersion Convolution
    double rSeriesHalf = 0.25 * totalR;
    double zEff = Z0 + rSeriesHalf;
    double gChar = 1.0 / zEff;
    double gShunt = 0.25 * totalG;

    stampDifferentialG(p1p, p1n, gChar + gShunt);
    stampDifferentialG(p2p, p2n, gChar + gShunt);

    double v1Del = 0.0, i1Del = 0.0, v2Del = 0.0, i2Del = 0.0;
    interpolateDelayedWaves(ctx.time - delayTd, v1Del, i1Del, v2Del, i2Del);

    // Traveling-wave incident currents use characteristic admittance gChar (excluding local gShunt)
    double iHist1 = attenFactor * (v2Del * gChar + i2Del) + dispState1;
    double iHist2 = attenFactor * (v1Del * gChar + i1Del) + dispState2;

    addSafeRhs(ctx.B, p1p,  iHist1);
    addSafeRhs(ctx.B, p1n, -iHist1);
    addSafeRhs(ctx.B, p2p,  iHist2);
    addSafeRhs(ctx.B, p2n, -iHist2);
}

void LossyTransmissionLine::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                                    double omega, const std::vector<double>& dcState,
                                    double ambientTempCelsius) {
    (void)B_c;
    (void)dcState;
    (void)ambientTempCelsius;
    if (nodes.size() < 4) return;

    MnaIndex p1p = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex p1n = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex p2p = MnaIndex::fromNetNode(nodes[2]);
    MnaIndex p2n = MnaIndex::fromNetNode(nodes[3]);

    std::complex<double> Y11, Y12;
    if (omega < 1e-6) {
        double totalR = std::max(1e-9, params.R_per_m * params.length);
        double totalG = params.G_per_m * params.length;
        Y11 = std::complex<double>((1.0 / totalR) + totalG / 3.0, 0.0);
        Y12 = std::complex<double>(-(1.0 / totalR) + totalG / 6.0, 0.0);
    } else {
        std::complex<double> Z_series(params.R_per_m, omega * params.L_per_m);
        std::complex<double> Y_shunt(params.G_per_m, omega * params.C_per_m);
        std::complex<double> gamma = std::sqrt(Z_series * Y_shunt);
        std::complex<double> Zc    = std::sqrt(Z_series / Y_shunt);
        std::complex<double> gl    = gamma * params.length;

        std::complex<double> sinhGl = std::sinh(gl);
        std::complex<double> coshGl = std::cosh(gl);
        if (std::abs(sinhGl) < 1e-18) sinhGl = std::complex<double>(1e-18, 0.0);

        Y11 = (coshGl / sinhGl) / Zc;
        Y12 = std::complex<double>(-1.0, 0.0) / (sinhGl * Zc);
    }

    auto stampDiffComplex = [&](MnaIndex a1, MnaIndex b1, MnaIndex a2, MnaIndex b2, std::complex<double> yVal) {
        auto addC = [&](MnaIndex r, MnaIndex c, std::complex<double> v) {
            if (r.isValid() && c.isValid()) A_c.addValue(r.idx, c.idx, v);
        };
        addC(a1, a2,  yVal);
        addC(b1, b2,  yVal);
        addC(a1, b2, -yVal);
        addC(b1, a2, -yVal);
    };

    // Exact hyperbolic 2-port Y-matrix: I1 = Y11*V1 + Y12*V2, I2 = Y12*V1 + Y11*V2
    stampDiffComplex(p1p, p1n, p1p, p1n, Y11);
    stampDiffComplex(p2p, p2n, p2p, p2n, Y11);
    stampDiffComplex(p1p, p1n, p2p, p2n, Y12);
    stampDiffComplex(p2p, p2n, p1p, p1n, Y12);
}

void LossyTransmissionLine::updateHistory(const MnaMatrixContext& ctx) {
    if (!ctx.currentIterV) return;
    if (ctx.orderStep == 1) return; // Record accepted full steps (orderStep 0 and orderStep 2)

    double v1 = getSafeVoltage(*ctx.currentIterV, nodes[0]) - getSafeVoltage(*ctx.currentIterV, nodes[1]);
    double v2 = getSafeVoltage(*ctx.currentIterV, nodes[2]) - getSafeVoltage(*ctx.currentIterV, nodes[3]);

    // Seed exact DC operating point history at initialization (orderStep == 0)
    if (ctx.orderStep == 0) {
        double totalR = std::max(1e-9, params.R_per_m * params.length);
        double totalG = params.G_per_m * params.length;
        double iSeries = (v1 - v2) / totalR;
        double i1Dc = iSeries + 0.5 * totalG * v1;
        double i2Dc = -iSeries + 0.5 * totalG * v2;

        historyBuffer.clear();
        historyBuffer.push_back({ctx.time - delayTd, v1, i1Dc, v2, i2Dc});
        historyBuffer.push_back({ctx.time, v1, i1Dc, v2, i2Dc});
        dispState1 = 0.0;
        dispState2 = 0.0;
        return;
    }

    double zEff = Z0 + 0.25 * params.R_per_m * params.length;
    double gChar = 1.0 / zEff;

    double v1Del = 0.0, i1Del = 0.0, v2Del = 0.0, i2Del = 0.0;
    interpolateDelayedWaves(ctx.time - delayTd, v1Del, i1Del, v2Del, i2Del);

    double iHist1 = attenFactor * (v2Del * gChar + i2Del) + dispState1;
    double iHist2 = attenFactor * (v1Del * gChar + i1Del) + dispState2;

    // Store traveling-wave port currents (excluding local shunt conductance)
    double i1 = gChar * v1 - iHist1;
    double i2 = gChar * v2 - iHist2;

    // Update 1-pole Padé dispersion filter state when loss R*l > 0
    if (ctx.dt > 0.0 && params.R_per_m > 0.0) {
        double tauDisp = std::max(1e-15, (params.R_per_m * params.length * params.C_per_m * params.length) / 12.0);
        double beta = std::exp(-ctx.dt / tauDisp);
        dispState1 = beta * dispState1 + (1.0 - beta) * (0.05 * attenFactor * (v2Del / zEff));
        dispState2 = beta * dispState2 + (1.0 - beta) * (0.05 * attenFactor * (v1Del / zEff));
    }

    historyBuffer.push_back({ctx.time, v1, i1, v2, i2});
    // Prune history older than (t - 2 * Td) to keep memory O(1)
    double cutoff = ctx.time - 2.0 * delayTd - 10.0 * std::max(1e-15, ctx.dt);
    while (historyBuffer.size() > 2 && historyBuffer[1].time < cutoff) {
        historyBuffer.pop_front();
    }
}

void LossyTransmissionLine::resetState() {
    historyBuffer.clear();
    ckHistoryBuffer.clear();
    dispState1 = 0.0;
    dispState2 = 0.0;
    ckDispState1 = 0.0;
    ckDispState2 = 0.0;
}

void LossyTransmissionLine::saveCheckpoint() {
    ckHistoryBuffer = historyBuffer;
    ckDispState1 = dispState1;
    ckDispState2 = dispState2;
}

void LossyTransmissionLine::restoreCheckpoint() {
    historyBuffer = ckHistoryBuffer;
    dispState1 = ckDispState1;
    dispState2 = ckDispState2;
}

double LossyTransmissionLine::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    (void)extraIdx;
    if (!historyBuffer.empty()) {
        return historyBuffer.back().i1;
    }
    double v1 = getSafeVoltage(simCtx.state, nodes[0]) - getSafeVoltage(simCtx.state, nodes[1]);
    double v2 = getSafeVoltage(simCtx.state, nodes[2]) - getSafeVoltage(simCtx.state, nodes[3]);
    double totalR = params.R_per_m * params.length;
    return (totalR > 1e-9) ? ((v1 - v2) / totalR) : 0.0;
}


double LossyTransmissionLine::calculateVoltageDrop(const std::vector<double>& state) const {
    if (state.empty() || nodes.size() < 4) {
        return 0.0;
    }

    double vPort1 = getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
    double vPort2 = getSafeVoltage(state, nodes[2]) - getSafeVoltage(state, nodes[3]);
    return vPort1 - vPort2;
}

} // namespace freyalab
