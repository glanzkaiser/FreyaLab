// PiezoelectricMems.h
#pragma once

#include "freyalab/CircuitComponents.h"
#include "freyalab/Netlist.h"
#include <complex>
#include <string>
#include <utility>
#include <vector>

namespace freyalab {

// ============================================================================
// 1. SPICE 2-TERMINAL PIEZOELECTRIC RESONATOR (BVD + OVERTONES + TCF)
// ============================================================================
struct PiezoMotionalMode {
    double rm = 12.0;      // Motional resistance [Ohm]
    double lm = 2.5e-3;    // Motional inductance [H]
    double cm = 10.0e-15;  // Motional capacitance [F]
};

struct PiezoelectricResonatorParams {
    double c0 = 2.5e-12;   // Static shunt plate capacitance C0 [F]
    double tcf1 = 0.0;     // First-order temperature coefficient of frequency [1/K]
    double tcf2 = -3.5e-8; // Second-order parabolic TCF (e.g., AT-cut / MEMS Si) [1/K^2]
    std::vector<PiezoMotionalMode> modes = { PiezoMotionalMode{} };
};

class PiezoelectricResonator : public Component {
private:
    PiezoelectricResonatorParams params;

    // TR-BDF2 history for static capacitance C0 and per-mode motional (Im, Vcm)
    double ic0HistN = 0.0, ckIc0HistN = 0.0;
    std::vector<double> prevIm, midIm, prevDidt, ckPrevIm, ckMidIm, ckPrevDidt;
    std::vector<double> prevVcm, midVcm, prevDvdt, ckPrevVcm, ckMidVcm, ckPrevDvdt;

    double computeTempScale(double ambTempC) const;

public:
    PiezoelectricResonator(const std::string& name,
                           const std::vector<NetNode>& nodes,
                           const PiezoelectricResonatorParams& p = PiezoelectricResonatorParams{});

    // Factory helper from physical specs: f_series (Hz), Q_factor, k_eff^2, C0
    static PiezoelectricResonatorParams fromPhysicalSpecs(double fsHz,
                                                          double qFactor,
                                                          double keffSq,
                                                          double c0Farads);

    int getExtraRowRequirement() const override { return static_cast<int>(params.modes.size()); }
    void allocateRows(int& globalExtraRowCounter) override;

    void stamp(MnaMatrixContext& ctx) override;
    void updateHistory(const MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                 double omega, const std::vector<double>& dcState,
                 double ambientTempCelsius = 27.0) override;

    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx,
                            MnaIndex extraIdx = MnaIndex{}) const override;

    void resetState() override;
    void saveCheckpoint() override;
    void restoreCheckpoint() override;

    const PiezoelectricResonatorParams& getParameters() const { return params; }
    double getSeriesResonanceHz() const;
    double getParallelResonanceHz() const;
};

// ============================================================================
// 2. 2D ELECTROSTATIC / PIEZOELECTRIC MEMS TRANSDUCER SOLVER (Config+Result+Solver)
// ============================================================================
enum class MemsDevicePreset {
    RF_MEMS_SWITCH_BEAM = 0, // Clamped-clamped electrostatic RF switch beam
    ALN_FBAR_MEMBRANE   = 1, // AlN piezoelectric thin-film bulk acoustic membrane
    COMB_DRIVE_RESONATOR= 2  // Lateral/vertical capacitive MEMS accelerometer/resonator
};

struct PiezoelectricMemsConfig {
    MemsDevicePreset preset = MemsDevicePreset::RF_MEMS_SWITCH_BEAM;
    int nx = 32;
    int ny = 16;

    // Geometry & Material Properties
    double lengthUm      = 120.0;   // Beam / membrane length [um]
    double widthUm       = 30.0;    // Beam / membrane width [um]
    double thicknessUm   = 1.5;     // Structural thickness [um]
    double initialGapUm  = 1.2;     // Electrostatic air gap g0 [um]
    double youngModGpa   = 169.0;   // Polysilicon / AlN Young's modulus [GPa]
    double densityKgm3   = 2330.0;  // Mass density [kg/m^3]
    double piezoD31PmV   = 2.1;     // Piezoelectric strain coeff d31 [pm/V] (AlN ~ 2.1, PZT ~ 110)
    double qualityFactor = 120.0;   // Mechanical Q-factor

    // Electrical Drive & Coupled Netlist Node
    double appliedDcBiasV = 8.0;    // Static DC bias voltage [V]
    double acDriveAmpV    = 0.5;    // AC drive amplitude [V]
    int coupledDriveNodeId = -1;    // Optional Netlist node ID driving the MEMS actuator
};

struct PiezoelectricMemsResult {
    bool converged = false;
    bool pulledIn = false;

    double pullInVoltageV       = 0.0; // Analytical/numerical pull-in voltage V_PI [V]
    double resonanceFreqHz      = 0.0; // Biased fundamental mechanical frequency [Hz]
    double antiResonanceFreqHz  = 0.0; // Piezoelectric anti-resonance frequency [Hz]
    double maxDeflectionUm      = 0.0; // Peak static/steady deflection [um]
    double peakVonMisesStressMpa= 0.0; // Peak mechanical bending stress [MPa]
    double motionalCapacitanceF = 0.0; // Equivalent BVD Cm [F]
    double motionalInductanceH  = 0.0; // Equivalent BVD Lm [H]
    double motionalResistanceOhm= 0.0; // Equivalent BVD Rm [Ohm]

    // 2D Deflection Map [ny * nx] in micrometers (um)
    int nx = 0;
    int ny = 0;
    std::vector<double> deflectionGridUm;

    // Frequency impedance magnitude sweep around resonance
    std::vector<double> sweepFreqHz;
    std::vector<double> impedanceMagOhm;
    std::vector<double> impedancePhaseDeg;
};

class MemsTransducer2D {
private:
    PiezoelectricMemsConfig config;

public:
    explicit MemsTransducer2D(const PiezoelectricMemsConfig& cfg = PiezoelectricMemsConfig{});

    void setConfig(const PiezoelectricMemsConfig& cfg) { config = cfg; }
    const PiezoelectricMemsConfig& getConfig() const { return config; }

    // Solves coupled electromechanical equilibrium, pull-in stability, and RF impedance spectrum
    PiezoelectricMemsResult solve(const Netlist* coupledNetlist = nullptr) const;
};

} // namespace freyalab

