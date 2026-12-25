// OpticsPhotonics.h
#pragma once

#include "freyalab/CircuitComponents.h"
#include "freyalab/Netlist.h"
#include <complex>
#include <string>
#include <utility>
#include <vector>

namespace freyalab {

// ============================================================================
// 1. 2D SILICON-ON-INSULATOR (SOI) OPTICAL WAVEGUIDE EIGENMODE SOLVER
// ============================================================================
enum class WaveguideGeometryPreset {
    SOI_STRIP_450X220 = 0, // Standard 450 nm x 220 nm single-mode TE strip waveguide
    SOI_RIB_500X220   = 1, // 500 nm rib waveguide with 90 nm slab for PN modulator
    SIN_LOW_LOSS_800  = 2  // 800 nm x 400 nm Si3N4 ultra-low-loss routing waveguide
};

struct OpticalWaveguideConfig {
    WaveguideGeometryPreset preset = WaveguideGeometryPreset::SOI_STRIP_450X220;
    int nx = 40;
    int ny = 32;

    double wavelengthNm       = 1550.0; // Vacuum wavelength [nm] (C-band 1550 nm or O-band 1310 nm)
    double coreWidthNm        = 450.0;  // Waveguide core width [nm]
    double coreHeightNm       = 220.0;  // Waveguide core height [nm]
    double slabHeightNm       = 0.0;    // Slab thickness [nm] (0 for strip, >0 for rib)
    double waveguideLengthMm  = 1.5;    // Interaction length for thermo-optic phase [mm]
    double propagationLossDbCm= 1.5;    // Linear propagation loss [dB/cm]
    double temperatureK       = 300.15; // Local waveguide temperature [K]
};

struct OpticalWaveguideResult {
    bool converged = false;
    double effectiveIndexNeff   = 0.0; // Fundamental TE effective index n_eff
    double groupIndexNg         = 0.0; // Group index n_g = n_eff - lambda * dn_eff/dlambda
    double coreConfinementGamma = 0.0; // Optical power fraction inside core [0, 1]
    double thermoOpticPhaseRad  = 0.0; // Thermal phase shift dPhi = (2*pi*L/lambda)*(dn/dT)*dT [rad]
    double totalLossDb          = 0.0; // Propagation loss over waveguideLengthMm [dB]

    int nx = 0;
    int ny = 0;
    std::vector<double> refractiveIndexGrid; // [ny * nx]
    std::vector<double> modeIntensityGrid;   // Normalized |E(x,y)|^2 [ny * nx]
};

class OpticalWaveguideSolver {
private:
    OpticalWaveguideConfig config;

public:
    explicit OpticalWaveguideSolver(const OpticalWaveguideConfig& cfg = OpticalWaveguideConfig{});

    void setConfig(const OpticalWaveguideConfig& cfg) { config = cfg; }
    const OpticalWaveguideConfig& getConfig() const { return config; }

    OpticalWaveguideResult solve(double overrideTempK = -1.0) const;
};

// ============================================================================
// 2. ELECTRO-OPTIC MACH-ZEHNDER / RING MODULATOR (SPICE 4-TERMINAL COMPONENT)
//    Nodes: {V_drive+, V_drive-, V_opt_in, V_opt_out} (Optical power encoded as V = Watts)
// ============================================================================
struct ElectroOpticModulatorParams {
    double vPi           = 2.2;     // Half-wave switching voltage V_pi [V]
    double staticBiasRad = 1.5707963267948966; // Quadrature bias pi/2 [rad]
    double insertionLossDb = 2.8;   // On-state optical insertion loss [dB]
    double extinctionDb  = 22.0;    // Extinction ratio ER [dB]
    double armLengthMm   = 1.5;     // Phase-shifter active length [mm]
    double wavelengthNm  = 1550.0;  // Carrier wavelength [nm]
    double cJunctionF    = 0.35e-12;// PN depletion capacitance [F]
    double rSeriesOhm    = 18.0;    // RF electrode / diode series resistance [Ohm]
    double dnDt          = 1.86e-4; // Silicon thermo-optic coeff [1/K]
};

class ElectroOpticModulator : public Component {
private:
    ElectroOpticModulatorParams params;
    double icHistN = 0.0, ckIcHistN = 0.0;

    void evalTransfer(double vDrive, double ambTempC, double& transOut, double& dTransDvOut) const;

public:
    ElectroOpticModulator(const std::string& name,
                          const std::vector<NetNode>& nodes,
                          const ElectroOpticModulatorParams& p = ElectroOpticModulatorParams{});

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

    const ElectroOpticModulatorParams& getParameters() const { return params; }
};

// ============================================================================
// 3. HIGH-SPEED Ge-ON-Si PHOTODIODE COMPONENT (3-TERMINAL: {Anode, Cathode, V_opt_in})
// ============================================================================
struct PhotodiodeParams {
    double responsivityAW = 0.85;    // Optical responsivity R [A/W]
    double darkCurrentA   = 15.0e-9; // Room-temperature dark current [A]
    double apdGain        = 1.0;     // Avalanche multiplication gain M (1.0 for PIN)
    double cJunctionF     = 0.12e-12;// Junction capacitance [F]
    double rShuntOhm      = 1.0e8;   // Junction shunt resistance [Ohm]
};

class PhotodiodeComponent : public Component {
private:
    PhotodiodeParams params;
    double icHistN = 0.0, ckIcHistN = 0.0;

public:
    PhotodiodeComponent(const std::string& name,
                        const std::vector<NetNode>& nodes,
                        const PhotodiodeParams& p = PhotodiodeParams{});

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

    const PhotodiodeParams& getParameters() const { return params; }
};

} // namespace freyalab

