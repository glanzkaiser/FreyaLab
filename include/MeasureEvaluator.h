// include/freyalab/MeasureEvaluator.h
#pragma once
#include "freyalab/Netlist.h"
#include <vector>

class MeasureEvaluator {
public:
    // Evaluates all .MEASURE TRAN directives over recorded time-domain waveforms
    static std::vector<MeasureResult> evaluateTransientMeasures(
        const Netlist& netlist,
        const std::vector<double>& timePoints,
        const std::vector<std::vector<double>>& stateHistory);

    // Evaluates all .MEASURE AC directives (e.g., -3dB bandwidth WHEN VDB(out)=-3.0)
    static std::vector<MeasureResult> evaluateAcMeasures(
        const Netlist& netlist,
        const std::vector<double>& freqHz,
        const std::vector<std::vector<double>>& nodeMagDbHistory);
};

