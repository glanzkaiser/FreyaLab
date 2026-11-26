#pragma once
#include "Netlist.h"
#include "HarmonicBalance.h"
#include <complex>
#include <string>
#include <vector>

namespace freyalab {

struct PssOptions {
    double fundamentalHz   = 1e9;     // f0 = 1 / T0
    double tstab           = 0.0;     // Initial transient stabilization time before shooting
    int numTimeSamples     = 64;      // Power-of-2 trajectory samples per period T0
    int maxShootingIters   = 25;
    int gmresRestart       = 20;
    double absTol          = 1e-6;
    double relTol          = 1e-4;
    bool exportCsv         = true;
    std::string csvPath    = "pss_steady_waveform.csv";
};

struct PssResult {
    bool converged = false;
    int shootingIterations = 0;
    double finalShootingResidual = 0.0;
    double fundamentalHz = 0.0;
    double periodSec = 0.0;

    // Converged periodic trajectory over one period [0, T0)
    std::vector<double> sampleTimes;
    std::vector<std::vector<double>> periodicStates; // [sampleIdx][mnaIdx]

    // Fourier harmonic coefficients of periodic state: harmonics[k][mnaIdx]
    std::vector<std::vector<std::complex<double>>> stateHarmonics;
};

struct PnoiseOptions {
    NetNode outPos{0};
    NetNode outNeg{0};
    std::string scaleType   = "DEC";
    int points              = 50;
    double startOffsetHz    = 1e3;     // Offset frequency from carrier/clock (Hz)
    double stopOffsetHz     = 100e6;
    int maxSideband         = 5;       // M sidebands: -M .. +M
    bool exportCsv          = true;
    std::string csvPath     = "pnoise_spectrum.csv";
};

struct PnoiseResult {
    std::vector<double> offsetFrequenciesHz;
    std::vector<double> outputNoisePsdV2Hz;   // V^2 / Hz at base-band output
    std::vector<double> outputNoiseDensity;   // V / sqrt(Hz)
    std::vector<double> phaseNoiseDbcHz;      // Single-sideband phase noise L(f_off) in dBc/Hz
    double integratedRmsNoiseV = 0.0;
};

class PeriodicAnalyzer {
public:
    explicit PeriodicAnalyzer(Netlist& netlist);

    // .PSS Shooting Newton solver
    PssResult runPss(const PssOptions& opts);

    // .PNOISE Floquet harmonic conversion adjoint noise solver (requires converged PssResult)
    PnoiseResult runPnoise(const PssResult& pss, const PnoiseOptions& opts);

private:
    Netlist& netlist;

    // Integrates one exact period T0 starting from initState via TR-BDF2
    std::vector<double> integrateOnePeriod(
        const std::vector<double>& initState,
        double tStart,
        double periodSec,
        int numSamples,
        std::vector<double>* outTimes = nullptr,
        std::vector<std::vector<double>>* outTrajectory = nullptr);
};

} // namespace freyalab

