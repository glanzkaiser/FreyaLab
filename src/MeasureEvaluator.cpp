// src/MeasureEvaluator.cpp
#include "freyalab/MeasureEvaluator.h"
#include <algorithm>
#include <cmath>
#include <sstream>
#include <iomanip>

namespace {

double sampleNodeDiff(const std::vector<double>& state, NetNode pos, NetNode neg) {
    double vp = 0.0, vn = 0.0;
    if (pos.id > 0) {
        MnaIndex idxP = MnaIndex::fromNetNode(pos);
        if (idxP.isValid() && static_cast<size_t>(idxP.idx) < state.size()) vp = state[idxP.idx];
    }
    if (neg.id > 0) {
        MnaIndex idxN = MnaIndex::fromNetNode(neg);
        if (idxN.isValid() && static_cast<size_t>(idxN.idx) < state.size()) vn = state[idxN.idx];
    }
    return vp - vn;
}

// Finds the N-th threshold crossing with linear sub-timestep interpolation
bool findCrossingX(const std::vector<double>& xAxis,
                   const std::vector<double>& yAxis,
                   double threshold,
                   int edgeDir,      // +1 = RISE, -1 = FALL, 0 = ANY
                   int occurrence,   // 1-based
                   double& outX,
                   double fromX = -1e30,
                   double toX   =  1e30)
{
    int count = 0;
    for (size_t i = 0; i + 1 < xAxis.size(); ++i) {
        if (xAxis[i + 1] < fromX || xAxis[i] > toX) continue;
        double y0 = yAxis[i] - threshold;
        double y1 = yAxis[i + 1] - threshold;

        bool rising  = (y0 < 0.0 && y1 >= 0.0);
        bool falling = (y0 > 0.0 && y1 <= 0.0);

        if ((edgeDir == 1 && rising) ||
            (edgeDir == -1 && falling) ||
            (edgeDir == 0 && (rising || falling)))
        {
            ++count;
            if (count == occurrence) {
                double denom = yAxis[i + 1] - yAxis[i];
                double alpha = (std::abs(denom) > 1e-30) ? ((threshold - yAxis[i]) / denom) : 0.0;
                alpha = std::max(0.0, std::min(1.0, alpha));
                outX = xAxis[i] + alpha * (xAxis[i + 1] - xAxis[i]);
                return true;
            }
        }
    }
    return false;
}

} // namespace

std::vector<MeasureResult> MeasureEvaluator::evaluateTransientMeasures(
    const Netlist& netlist,
    const std::vector<double>& timePoints,
    const std::vector<std::vector<double>>& stateHistory)
{
    std::vector<MeasureResult> results;
    if (timePoints.size() < 2 || timePoints.size() != stateHistory.size()) return results;

    for (const auto& m : netlist.getMeasureDirectives()) {
        if (m.domain != MeasureDirective::Domain::TRAN) continue;

        MeasureResult r;
        r.measureName = m.measureName;

        if (m.func == MeasureDirective::Func::TRIG_TARG) {
            std::vector<double> yTrig(timePoints.size()), yTarg(timePoints.size());
            for (size_t i = 0; i < timePoints.size(); ++i) {
                yTrig[i] = sampleNodeDiff(stateHistory[i], m.trigPos, m.trigNeg);
                yTarg[i] = sampleNodeDiff(stateHistory[i], m.targPos, m.targNeg);
            }
            double t1 = 0.0, t2 = 0.0;
            if (findCrossingX(timePoints, yTrig, m.trigVal, m.trigEdge, m.trigOccurrence, t1, m.fromVal, m.toVal) &&
                findCrossingX(timePoints, yTarg, m.targVal, m.targEdge, m.targOccurrence, t2, m.fromVal, m.toVal))
            {
                r.passed = true;
                r.trigX = t1;
                r.targX = t2;
                r.value = t2 - t1;
                r.unit = "s";
            }
        } else {
            double areaSum = 0.0, sqAreaSum = 0.0, timeSpan = 0.0;
            double minVal = 1e30, maxVal = -1e30;
            bool hasSamples = false;

            for (size_t i = 0; i + 1 < timePoints.size(); ++i) {
                double t0 = timePoints[i], t1 = timePoints[i + 1];
                if (t1 < m.fromVal || t0 > m.toVal) continue;

                double v0 = sampleNodeDiff(stateHistory[i], m.targetPos, m.targetNeg);
                double v1 = sampleNodeDiff(stateHistory[i + 1], m.targetPos, m.targetNeg);
                double dt = t1 - t0;

                areaSum   += 0.5 * (v0 + v1) * dt;
                sqAreaSum += 0.5 * (v0 * v0 + v1 * v1) * dt;
                timeSpan  += dt;
                minVal = std::min({minVal, v0, v1});
                maxVal = std::max({maxVal, v0, v1});
                hasSamples = true;
            }

            if (hasSamples && timeSpan > 0.0) {
                r.passed = true;
                r.unit = m.isCurrentMeasure ? "A" : "V";
                if (m.func == MeasureDirective::Func::AVG)      r.value = areaSum / timeSpan;
                else if (m.func == MeasureDirective::Func::RMS) r.value = std::sqrt(sqAreaSum / timeSpan);
                else if (m.func == MeasureDirective::Func::MAX) r.value = maxVal;
                else if (m.func == MeasureDirective::Func::MIN) r.value = minVal;
                else if (m.func == MeasureDirective::Func::PP)  r.value = maxVal - minVal;
            }
        }

        std::ostringstream oss;
        oss << r.measureName << " = ";
        if (r.passed) {
            oss << std::scientific << std::setprecision(4) << r.value;
        } else {
            oss << "FAILED";
        }
        r.summary = oss.str();
        results.push_back(std::move(r));
    }
    return results;
}

std::vector<MeasureResult> MeasureEvaluator::evaluateAcMeasures(
    const Netlist& netlist,
    const std::vector<double>& freqHz,
    const std::vector<std::vector<double>>& nodeMagDbHistory)
{
    std::vector<MeasureResult> results;
    if (freqHz.size() < 2 || freqHz.size() != nodeMagDbHistory.size()) return results;

    std::vector<double> logFreq(freqHz.size());
    for (size_t i = 0; i < freqHz.size(); ++i) {
        logFreq[i] = std::log10(std::max(1e-12, freqHz[i]));
    }

    for (const auto& m : netlist.getMeasureDirectives()) {
        if (m.domain != MeasureDirective::Domain::AC) continue;

        MeasureResult r;
        r.measureName = m.measureName;

        if (m.func == MeasureDirective::Func::WHEN && m.targetPos.id > 0) {
            std::vector<double> magDb(freqHz.size(), -120.0);
            for (size_t i = 0; i < freqHz.size(); ++i) {
                size_t idx = static_cast<size_t>(m.targetPos.id);
                if (idx < nodeMagDbHistory[i].size()) magDb[i] = nodeMagDbHistory[i][idx];
            }
            double logFCross = 0.0;
            if (findCrossingX(logFreq, magDb, m.whenVal, 0, 1, logFCross)) {
                r.passed = true;
                r.value = std::pow(10.0, logFCross);
                r.unit = "Hz";
            }
        }

        std::ostringstream oss;
        oss << r.measureName << " = ";
        if (r.passed) {
            oss << std::scientific << std::setprecision(4) << r.value;
        } else {
            oss << "FAILED";
        }
        r.summary = oss.str();
        results.push_back(std::move(r));
    }
    return results;
}
