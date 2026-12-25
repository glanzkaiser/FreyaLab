#pragma once
#include "Netlist.h"
#include "KLU.h"
#include "math.h"
#include <complex>
#include <string>
#include <vector>

namespace freyalab {

struct HarmonicBalanceOptions {
    double fundamentalHz = 1e9;   // f0 (Hz) for single-tone HB
    int numHarmonics     = 7;     // K harmonics: 0 (DC), f0, 2*f0, ..., K*f0

    // Optional Two-Tone Intermodulation (f1, f2) parameters (enabled when secondToneHz > 0)
    double secondToneHz  = 0.0;   // f2 (Hz); when > 0, fundamentalHz acts as f1
    int maxIntermodOrder = 3;     // Diamond truncation order |k1| + |k2| <= maxIntermodOrder (e.g., 3 or 5)

    int maxNewtonIters   = 40;
    int gmresRestart     = 25;
    int maxGmresIters    = 80;
    double absTol        = 1e-7;
    double relTol        = 1e-4;
    double gmresTol      = 1e-3;
    bool exportCsv       = true;
    std::string csvPath  = "harmonic_balance_spectrum.csv";
};

struct IntermodulationMetrics {
    double f1Hz = 0.0;
    double f2Hz = 0.0;
    double fIm3LowHz = 0.0;   // |2*f1 - f2|
    double fIm3HighHz = 0.0;  // 2*f2 - f1
    double pFund1Dbm = -300.0;
    double pFund2Dbm = -300.0;
    double pIm3LowDbm = -300.0;
    double pIm3HighDbm = -300.0;
    double oip3Dbm = -300.0;  // Output 3rd-Order Intercept Point (dBm into R_load)
};

struct HarmonicBalanceResult {
    bool converged = false;
    int newtonIterations = 0;
    double finalResidualNorm = 0.0;
    double fundamentalHz = 0.0;
    int numHarmonics = 0;

    // Exact frequency (Hz) corresponding to each active spectral line spectrum[lineIdx]
    std::vector<double> toneFrequenciesHz;

    // spectrum[lineIdx][mnaIdx] = complex Fourier coefficient X_k (peak phasor for f > 0, DC for f == 0)
    std::vector<std::vector<std::complex<double>>> spectrum;

    // One-period reconstructed steady-state time-domain waveforms: timeWaveforms[sampleIdx][mnaIdx]
    std::vector<double> sampleTimes;
    std::vector<std::vector<double>> timeWaveforms;

    // Helper to extract IM3 and OIP3 metrics at a given output node (default 50 Ohm load)
    IntermodulationMetrics computeIntermodMetrics(NetNode outNode, double zLoadOhm = 50.0) const;
};

class HarmonicBalanceSolver {
public:
    explicit HarmonicBalanceSolver(Netlist& netlist);

    HarmonicBalanceResult solve(const HarmonicBalanceOptions& opts);

    // Built-in zero-dependency Cooley-Tukey Radix-2 FFT & Inverse FFT
    static void fftRadix2(std::vector<std::complex<double>>& data, bool inverse);

private:
    Netlist& netlist;

    // Evaluates multi-harmonic / multi-tone residual R(X) via Alternating Frequency-Time (AFT)
    void evaluateResidualAFT(
        const std::vector<std::vector<std::complex<double>>>& X_harm,
        const std::vector<int>& fftBinMap,
        const std::vector<CsrMatrixComplex>& Y_lin,
        const std::vector<std::vector<std::complex<double>>>& B_src,
        int nFft,
        std::vector<std::vector<std::complex<double>>>& R_out,
        std::vector<std::vector<double>>* outTimeWaveforms = nullptr) const;
};

} // namespace freyalab

