// EmergingDevices.h
#pragma once

#include "CircuitComponents.h"
#include "math.h"
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>

// ============================================================================
// 1. 2D MOLYBDENUM DISULFIDE (MoS2) FIELD-EFFECT TRANSISTOR
// ============================================================================
struct Mos2FetParams {
    bool isNChannel = true;
    double W = 1.0e-6;          // Channel width [m]
    double L = 15.0e-9;         // Channel length [m]
    double tox = 1.2e-9;        // Equivalent oxide thickness (EOT) [m]
    double vth0 = 0.25;         // Threshold voltage [V]
    double mu0 = 0.0045;        // 2D MoS2 carrier mobility [m^2 / (V*s)] (~45 cm^2/Vs)
    double vsat = 4.2e4;        // Carrier saturation velocity [m/s]
    double rContact = 180.0;    // Schottky S/D contact resistance [Ohm*um]
    double ssFactor = 1.15;     // Subthreshold ideality factor n
    double lambda = 0.08;       // Channel-length modulation [1/V]
};

class Mos2Fet : public Component {
private:
    Mos2FetParams params;
    double evalDrainCurrent(double vds, double vgs, double vt) const;

public:
    Mos2Fet(const std::string& name, const std::vector<NetNode>& nodes,
            const Mos2FetParams& p = Mos2FetParams{});

    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateCurrent(const SimulationContext& simCtx,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                 double omega, const std::vector<double>& dcState,
                 double ambientTempCelsius = 27.0) override;

    double getValue() const override { return params.vth0; }
    void setValue(double newVth) override { params.vth0 = newVth; }
    const Mos2FetParams& getParameters() const { return params; }
};

// ============================================================================
// 2. CARBON NANOTUBE FIELD-EFFECT TRANSISTOR (CNTFET - 1D BALLISTIC)
// ============================================================================
struct CntFetParams {
    bool isNChannel = true;
    int tubes = 8;              // Number of parallel CNTs under gate
    double diameter = 1.5e-9;   // CNT diameter d_CNT [m] (Eg ~ 0.84 eV / d_nm)
    double pitch = 4.0e-9;      // Inter-tube pitch [m] (screening factor)
    double L = 12.0e-9;         // Gate length [m]
    double tox = 1.5e-9;        // High-k gate dielectric thickness [m]
    double epsR = 16.0;         // High-k relative permittivity (HfO2)
    double ballisticEff = 0.85; // Ballistic transport efficiency [0, 1]
    double lambda = 0.05;       // Output conductance modulation [1/V]
};

class CntFet : public Component {
private:
    CntFetParams params;
    double evalDrainCurrent(double vds, double vgs, double vt) const;

public:
    CntFet(const std::string& name, const std::vector<NetNode>& nodes,
           const CntFetParams& p = CntFetParams{});

    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateCurrent(const SimulationContext& simCtx,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                 double omega, const std::vector<double>& dcState,
                 double ambientTempCelsius = 27.0) override;

    double getValue() const override { return static_cast<double>(params.tubes); }
    void setValue(double newTubes) override { params.tubes = std::max(1, static_cast<int>(std::round(newTubes))); }
    const CntFetParams& getParameters() const { return params; }
};

// ============================================================================
// 3. NEGATIVE-CAPACITANCE FET (NCFET - STEEP-SLOPE LANDAU-KHALATNIKOV GATE)
// ============================================================================
struct NcFetParams {
    bool isNChannel = true;
    double W = 0.5e-6;          // Effective channel width [m]
    double L = 14.0e-9;         // Gate length [m]
    double tFe = 5.0e-9;        // Ferroelectric HZO layer thickness [m]
    double alphaFe = -1.8e8;    // Landau negative stiffness [m/F]
    double betaFe = 1.2e10;     // Landau non-linear stiffness [m^5/(F*C^2)]
    double cMos = 1.8e-15;      // Underlying baseline MOS gate capacitance [F]
    double vth0 = 0.28;         // Baseline threshold voltage [V]
    double kGain = 1.6e-3;      // Transconductance factor [A/V^2]
    double lambda = 0.06;       // Channel-length modulation [1/V]
};

class NcFet : public Component {
private:
    NcFetParams params;
    double computeInternalGateVoltage(double vgs) const;
    double evalDrainCurrent(double vds, double vgs, double vt) const;

public:
    NcFet(const std::string& name, const std::vector<NetNode>& nodes,
          const NcFetParams& p = NcFetParams{});

    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateCurrent(const SimulationContext& simCtx,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                 double omega, const std::vector<double>& dcState,
                 double ambientTempCelsius = 27.0) override;

    double getValue() const override { return params.vth0; }
    void setValue(double newVth) override { params.vth0 = newVth; }
    const NcFetParams& getParameters() const { return params; }
};

// ============================================================================
// 4. STT-MRAM CELL (2-TERMINAL MAGNETIC TUNNEL JUNCTION FOR CiM)
// ============================================================================
struct MramParams {
    double rParallel = 2.5e3;   // Parallel (Low-Resistance State, LRS) [Ohm]
    double tmrRatio = 1.80;     // Tunnel Magnetoresistance ratio (R_AP = R_P * (1 + TMR))
    double vHalfTmr = 0.55;     // Half-bias TMR roll-off voltage [V]
    double ic0 = 45.0e-6;       // Critical STT switching current [A]
    double tauSwitch = 1.5e-9;  // Characteristic magnetization switching time [s]
    double initialMag = -1.0;   // Initial normalized magnetization m in [-1 (P), +1 (AP)]
};

class MramCell : public Component {
private:
    MramParams params;
    double magState = -1.0;         // Current normalized magnetization m in [-1, 1]
    double committedMagState = -1.0;// Converged magnetization at start of step
    double checkpointMagState = -1.0;

    double evalConductance(double vCell, double mVal) const;
    double advanceMagnetization(double vCell, double dt) const;

public:
    MramCell(const std::string& name, const std::vector<NetNode>& nodes,
             const MramParams& p = MramParams{});

    void stamp(MnaMatrixContext& ctx) override;
    void updateHistory(const MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateCurrent(const SimulationContext& simCtx,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                 double omega, const std::vector<double>& dcState,
                 double ambientTempCelsius = 27.0) override;

    void resetState() override;
    void saveCheckpoint() override;
    void restoreCheckpoint() override;

    double getMagnetization() const { return magState; }
    double getValue() const override { return magState; }
    void setValue(double newMag) override {
        magState = committedMagState = checkpointMagState = std::max(-1.0, std::min(1.0, newMag));
    }
};
// ============================================================================
// 5. ReRAM CELL (2-TERMINAL OXIDE CONDUCTIVE FILAMENT FOR CiM)
// ============================================================================
struct ReRamParams {
    double gMin = 0.2e-9;       // Minimum tunnel gap [m] (Low Resistance State ~ 3 kOhm)
    double gMax = 1.8e-9;       // Maximum tunnel gap [m] (High Resistance State ~ 120 kOhm)
    double g0 = 0.25e-9;        // Tunneling characteristic length [m]
    double i0 = 1.0e-3;         // Pre-exponential current scale [A]
    double v0 = 0.25;           // Tunneling voltage scale [V]
    double vSet = 0.90;         // SET threshold voltage [V]
    double vReset = -0.85;      // RESET threshold voltage [V]
    double vel0 = 15.0;         // Filament growth velocity prefactor [m/s]
    double initialGap = 1.5e-9; // Initial gap [m]
};

class ReRamCell : public Component {
private:
    ReRamParams params;
    double gapM = 1.5e-9;
    double committedGapM = 1.5e-9;
    double checkpointGapM = 1.5e-9;

    double evalCurrent(double vCell, double gapVal) const;
    double advanceGap(double vCell, double dt) const;

public:
    ReRamCell(const std::string& name, const std::vector<NetNode>& nodes,
              const ReRamParams& p = ReRamParams{});

    void stamp(MnaMatrixContext& ctx) override;
    void updateHistory(const MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateCurrent(const SimulationContext& simCtx,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                 double omega, const std::vector<double>& dcState,
                 double ambientTempCelsius = 27.0) override;

    void resetState() override;
    void saveCheckpoint() override;
    void restoreCheckpoint() override;

    double getGapMeters() const { return gapM; }
    double getValue() const override { return gapM; }
    void setValue(double newGap) override {
        gapM = committedGapM = checkpointGapM = std::max(params.gMin, std::min(params.gMax, newGap));
    }
};

// ============================================================================
// 6. FeFET CELL (4-TERMINAL HYSTERETIC FERROELECTRIC TRANSISTOR FOR CiM)
// ============================================================================
struct FeFetParams {
    bool isNChannel = true;
    double W = 0.4e-6;          // Channel width [m]
    double L = 20.0e-9;         // Gate length [m]
    double vthCenter = 0.45;    // Center threshold voltage [V]
    double memoryWindow = 0.65; // Full memory window Delta_Vth [V]
    double vCoercive = 1.15;    // Ferroelectric coercive gate voltage [V]
    double tauPol = 3.0e-9;     // Domain switching time constant [s]
    double kGain = 1.2e-3;      // Transconductance factor [A/V^2]
    double lambda = 0.05;       // Channel-length modulation [1/V]
    double initialPol = -1.0;   // Normalized remnant polarization P in [-1 (High-Vth), +1 (Low-Vth)]
};

class FeFetCell : public Component {
private:
    FeFetParams params;
    double polState = -1.0;
    double committedPolState = -1.0;
    double checkpointPolState = -1.0;

    double evalDrainCurrent(double vds, double vgs, double polVal, double vt) const;
    double advancePolarization(double vgs, double dt) const;

public:
    FeFetCell(const std::string& name, const std::vector<NetNode>& nodes,
              const FeFetParams& p = FeFetParams{});

    void stamp(MnaMatrixContext& ctx) override;
    void updateHistory(const MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateCurrent(const SimulationContext& simCtx,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                 double omega, const std::vector<double>& dcState,
                 double ambientTempCelsius = 27.0) override;

    void resetState() override;
    void saveCheckpoint() override;
    void restoreCheckpoint() override;

    double getPolarization() const { return polState; }
    double getEffectiveVth() const {
        return params.vthCenter - 0.5 * params.memoryWindow * polState;
    }
    double getValue() const override { return polState; }
    void setValue(double newPol) override {
        polState = committedPolState = checkpointPolState = std::max(-1.0, std::min(1.0, newPol));
    }
};

// ============================================================================
// 7. MEMRISTOR CELL (HP TiO2, VTEAM & YAKOPCIC THRESHOLD VARIANTS FOR AI CiM)
// ============================================================================
enum class MemristorModelKind {
    HP_LINEAR = 0, // Classic HP TiO2 linear/Biolek ion-drift
    VTEAM     = 1, // Kvatinsky VTEAM voltage-threshold adaptive memristor
    YAKOPCIC  = 2  // Yakopcic generalized hyperbolic-sine threshold memristor
};

struct MemristorParams {
    MemristorModelKind modelKind = MemristorModelKind::HP_LINEAR;

    // Shared & HP TiO2 parameters
    double rOn = 100.0;          // Low-resistance doped state R_ON [Ohm]
    double rOff = 16.0e3;        // High-resistance undoped state R_OFF [Ohm]
    double dFilm = 10.0e-9;      // TiO2 active film thickness D [m]
    double muV = 1.0e-14;        // Oxygen-vacancy dopant mobility mu_v [m^2 / (V*s)]
    int windowOrderP = 2;        // Joglekar/Biolek window exponent p
    bool useBiolekWindow = true; // True = Biolek current-direction-aware window
    double initialX = 0.15;      // Initial normalized state variable x in [0, 1]

    // VTEAM threshold parameters (Kvatinsky et al.)
    double vOn = 0.5;            // Positive SET threshold voltage (> 0) [V]
    double vOff = -0.5;          // Negative RESET threshold voltage (< 0) [V]
    double kOn = 5.0;            // SET rate coefficient [1/s] (positive -> increases x toward 1)
    double kOff = -5.0;          // RESET rate coefficient [1/s] (negative -> decreases x toward 0)
    double alphaOn = 2.0;        // SET overdrive nonlinearity exponent
    double alphaOff = 2.0;       // RESET overdrive nonlinearity exponent
    bool vteamExpIv = false;     // True = exponential R(x) = Ron * (Roff/Ron)^(1-x); False = linear

    // Yakopcic threshold parameters
    double a1 = 1.7e-4;          // Positive-bias sinh conductance prefactor [A]
    double a2 = 1.7e-4;          // Negative-bias sinh conductance prefactor [A]
    double bSinh = 1.5;          // Hyperbolic-sine voltage curvature [1/V]
    double vp = 0.6;             // Positive SET threshold Vp [V]
    double vn = 0.6;             // Negative RESET threshold magnitude Vn [V]
    double ap = 4000.0;          // Positive state velocity prefactor [1/s]
    double an = 4000.0;          // Negative state velocity prefactor [1/s]
    double xp = 0.3;             // Positive windowing onset threshold in (0, 1)
    double xn = 0.5;             // Negative windowing onset threshold in (0, 1)
    double alphap = 1.0;         // Positive window damping exponent
    double alphan = 5.0;         // Negative window damping exponent
};

class MemristorCell : public Component {
private:
    MemristorParams params;
    double stateX = 0.15;
    double committedStateX = 0.15;
    double checkpointStateX = 0.15;

    double evalResistance(double xVal) const;
    double evalCurrent(double vCell, double xVal) const;
    double evalWindow(double xVal, double iCell) const;
    double advanceStateX(double vCell, double dt) const;

public:
    MemristorCell(const std::string& name, const std::vector<NetNode>& nodes,
                  const MemristorParams& p = MemristorParams{});

    void stamp(MnaMatrixContext& ctx) override;
    void updateHistory(const MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateCurrent(const SimulationContext& simCtx,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                 double omega, const std::vector<double>& dcState,
                 double ambientTempCelsius = 27.0) override;

    void resetState() override;
    void saveCheckpoint() override;
    void restoreCheckpoint() override;

    double getStateX() const { return stateX; }
    double getMemristance() const { return evalResistance(stateX); }
    double getValue() const override { return stateX; }
    void setValue(double newX) override {
        stateX = committedStateX = checkpointStateX = std::max(0.0, std::min(1.0, newX));
    }
};


