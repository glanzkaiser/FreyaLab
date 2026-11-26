#pragma once
#include "Netlist.h"
#include "KLU.h"
#include "math.h"
#include <complex>
#include <string>
#include <vector>

namespace freyalab {

struct HarmonicBalanceOptions {
    double fundamentalHz = 1e9;   // f0 (Hz)
    int numHarmonics     = 7;     // K harmonics: 0 (DC), f0, 2*f0, ..., K*f0
    int maxNewtonIters   = 40;
    int gmresRestart     = 25;
    int maxGmresIters    = 80;
    double absTol        = 1e-7;
    double relTol        = 1e-4;
    double gmresTol      = 1e-3;
    bool exportCsv       = true;
    std::string csvPath  = "harmonic_balance_spectrum.csv";
};

struct HarmonicBalanceResult {
    bool converged = false;
    int newtonIterations = 0;
    double finalResidualNorm = 0.0;
    double fundamentalHz = 0.0;
    int numHarmonics = 0;

    // spectrum[harmonicIdx][mnaIdx] = complex Fourier coefficient X_k (peak phasor for k >= 1, DC for k == 0)
    std::vector<std::vector<std::complex<double>>> spectrum;

    // One-period reconstructed steady-state time-domain waveforms: timeWaveforms[sampleIdx][mnaIdx]
    std::vector<double> sampleTimes;
    std::vector<std::vector<double>> timeWaveforms;
};

class HarmonicBalanceSolver {
public:
    explicit HarmonicBalanceSolver(Netlist& netlist);

    HarmonicBalanceResult solve(const HarmonicBalanceOptions& opts);

    // Built-in zero-dependency Cooley-Tukey Radix-2 FFT & Inverse FFT
    static void fftRadix2(std::vector<std::complex<double>>& data, bool inverse);

private:
    Netlist& netlist;

    // Evaluates multi-harmonic residual R(X) via Alternating Frequency-Time (AFT)
    void evaluateResidualAFT(
        const std::vector<std::vector<std::complex<double>>>& X_harm,
        const std::vector<CsrMatrixComplex>& Y_lin,
        const std::vector<std::vector<std::complex<double>>>& B_src,
        int nFft,
        std::vector<std::vector<std::complex<double>>>& R_out,
        std::vector<std::vector<double>>* outTimeWaveforms = nullptr) const;
};

} // namespace freyalab

