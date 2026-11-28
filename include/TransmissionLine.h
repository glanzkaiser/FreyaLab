// TransmissionLine.h
#pragma once
#include "CircuitComponents.h"
#include <complex>
#include <deque>
#include <string>
#include <vector>

namespace freyalab {

struct LossyLineParameters {
    double R_per_m = 0.0;      // Series resistance (Ohm/m)
    double L_per_m = 250e-9;   // Series inductance (H/m)
    double G_per_m = 0.0;      // Shunt conductance (S/m)
    double C_per_m = 100e-12;  // Shunt capacitance (F/m)
    double length  = 0.1;      // Physical trace length (m)
};

// ============================================================================
// LOSSY TRANSMISSION LINE (SPICE O-CARD / W-CARD)
// Terminals: {Port1+, Port1-, Port2+, Port2-}
// ============================================================================
class LossyTransmissionLine : public Component {
private:
    LossyLineParameters params;
    double Z0 = 50.0;
    double delayTd = 0.0;
    double attenFactor = 1.0;

    struct WaveHistoryPoint {
        double time = 0.0;
        double v1 = 0.0, i1 = 0.0;
        double v2 = 0.0, i2 = 0.0;
    };

    std::deque<WaveHistoryPoint> historyBuffer;
    std::deque<WaveHistoryPoint> ckHistoryBuffer;

    // 2-pole recursive convolution dispersion states
    double dispState1 = 0.0, dispState2 = 0.0;
    double ckDispState1 = 0.0, ckDispState2 = 0.0;

    void interpolateDelayedWaves(double targetTime, double& v1Delayed, double& i1Delayed,
                                 double& v2Delayed, double& i2Delayed) const;

public:
    LossyTransmissionLine(const std::string& name,
                          const std::vector<NetNode>& terminalNodes,
                          const LossyLineParameters& lineParams);

    const LossyLineParameters& getLineParameters() const noexcept { return params; }
    double getCharacteristicImpedance() const noexcept { return Z0; }
    double getPropagationDelay() const noexcept { return delayTd; }

    void allocateRows(int& globalExtraRowCounter) override { (void)globalExtraRowCounter; }
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    void stamp(MnaMatrixContext& ctx) override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                 double omega, const std::vector<double>& dcState,
                 double ambientTempCelsius = 27.0) override;

    void saveCheckpoint() override;
    void restoreCheckpoint() override;
    void resetState() override;
    void updateHistory(const MnaMatrixContext& ctx) override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
};

} // namespace freyalab

