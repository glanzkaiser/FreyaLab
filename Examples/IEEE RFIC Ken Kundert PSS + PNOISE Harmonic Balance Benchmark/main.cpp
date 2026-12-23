// main_rfic_pnoise_hb.cpp
// Benchmark 2: IEEE RFIC / Kundert Periodic Steady-State (.PSS), Floquet Phase Noise (.PNOISE), & Harmonic Balance
#include "freyalab/SimulationWorkspace.h"
#include "freyalab/PeriodicAnalysis.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/HarmonicBalance.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

int main() {
    std::cout << "================================================================================\n";
    std::cout << "  PhD Benchmark 2: IEEE RFIC Periodic Steady-State (.PSS), .PNOISE & Harmonic Balance\n";
    std::cout << "================================================================================\n";

    // Canonical Ken Kundert RF Switched-Buffer / Mixer Phase-Noise & Distortion Benchmark (f0 = 1 GHz)
    const std::string rfDeck = R"(
* IEEE RFIC 1 GHz Clocked Nonlinear Buffer & Mixer Benchmark
.TEMP 27
VDD vdd 0 DC 1.2
VLO lo  0 PULSE(0 1.2 0 40p 40p 460p 1n)
MP out lo vdd vdd PMOS
MN out lo 0   0   NMOS
RL out 0 500
CL out 0 0.4p
.END
)";
    {
        std::ofstream f("temp_rfic_pss.cir");
        f << rfDeck;
    }

    SimulationWorkspace ws;
    std::string err;
    if (!ws.loadNetlistFromFile("temp_rfic_pss.cir", err)) {
        std::cerr << "Failed to load RF deck: " << err << "\n";
        return 1;
    }

    auto nl = ws.getNetlist();
    DCCircuit dcSolver(*nl);
    dcSolver.solveMna();


    // ------------------------------------------------------------------------
    // PART A: Shooting-Newton Periodic Steady-State (.PSS) @ f0 = 1.0 GHz
    // ------------------------------------------------------------------------
    freyalab::PssOptions pssOpts;
    pssOpts.fundamentalHz    = 1.0e9;
    pssOpts.tstab            = 2.0e-9; // 2 cycles initial stabilization
    pssOpts.numTimeSamples   = 64;
    pssOpts.maxShootingIters = 25;
    pssOpts.exportCsv        = true;
    pssOpts.csvPath          = "rfic_pss_waveform.csv";

    freyalab::PeriodicAnalyzer periodicSolver(*nl);
    auto pssRes = periodicSolver.runPss(pssOpts);

    std::cout << "\n=== 1. Shooting-Newton .PSS Results (f0 = 1.0 GHz) ===\n";
    std::cout << "  Converged:          " << (pssRes.converged ? "YES" : "NO") << "\n"
              << "  Shooting Iters:     " << pssRes.shootingIterations << "\n"
              << "  Final Residual:     " << std::scientific << std::setprecision(3) << pssRes.finalShootingResidual << "\n"
              << "  Period T0:          " << (pssRes.periodSec * 1e9) << " ns\n";

    // ------------------------------------------------------------------------
    // PART B: Floquet Harmonic Conversion .PNOISE (10 kHz -> 10 MHz offset)
    // ------------------------------------------------------------------------
    freyalab::PnoiseOptions pnoiseOpts;
    pnoiseOpts.outPos        = NetNode{3}; // 'out' node
    pnoiseOpts.outNeg        = NetNode{0};
    pnoiseOpts.startOffsetHz = 10.0e3;
    pnoiseOpts.stopOffsetHz  = 10.0e6;
    pnoiseOpts.points        = 16;
    pnoiseOpts.maxSideband   = 5;
    pnoiseOpts.exportCsv     = true;
    pnoiseOpts.csvPath       = "rfic_pnoise_spectrum.csv";

    auto pnoiseRes = periodicSolver.runPnoise(pssRes, pnoiseOpts);

    std::cout << "\n=== 2. Floquet .PNOISE Single-Sideband Phase Noise L(df) ===\n";
    std::cout << std::left << std::setw(18) << "Offset Freq (Hz)"
              << std::right << std::setw(18) << "Noise (V/rtHz)"
              << std::setw(20) << "Phase Noise (dBc/Hz)" << "\n";
    std::cout << std::string(56, '-') << "\n";

    for (size_t i = 0; i < pnoiseRes.offsetFrequenciesHz.size(); i += 3) {
        std::cout << std::scientific << std::setprecision(2)
                  << std::left  << std::setw(18) << pnoiseRes.offsetFrequenciesHz[i]
                  << std::right << std::setw(18) << pnoiseRes.outputNoiseDensity[i]
                  << std::fixed << std::setprecision(2)
                  << std::setw(20) << pnoiseRes.phaseNoiseDbcHz[i] << "\n";
    }
    std::cout << "  Integrated RMS Jitter/Noise Voltage: " << std::scientific << pnoiseRes.integratedRmsNoiseV << " V_rms\n";

    // ------------------------------------------------------------------------
    // PART C: Alternating Frequency-Time Harmonic Balance Spectrum
    // ------------------------------------------------------------------------
    freyalab::HarmonicBalanceOptions hbOpts;
    hbOpts.fundamentalHz = 1.0e9;
    hbOpts.numHarmonics  = 7;
    hbOpts.exportCsv     = true;
    hbOpts.csvPath       = "rfic_hb_spectrum.csv";

    freyalab::HarmonicBalanceSolver hbSolver(*nl);
    auto hbRes = hbSolver.solve(hbOpts);

    std::cout << "\n=== 3. Harmonic Balance Fourier Spectrum (k = 0..7) ===\n";
    if (hbRes.converged && !hbRes.spectrum.empty()) {
        for (int k = 0; k <= hbRes.numHarmonics; ++k) {
            double magV = (hbRes.spectrum[k].size() >= 3) ? std::abs(hbRes.spectrum[k][2]) : 0.0;
            std::cout << "  Harmonic k=" << k << " (" << k << " GHz): |V_out| = "
                      << std::fixed << std::setprecision(4) << magV << " V\n";
        }
    }

    return 0;
}
