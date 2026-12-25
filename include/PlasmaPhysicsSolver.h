// PlasmaPhysicsSolver.h
#pragma once

#include "freyalab/CircuitComponents.h"
#include "freyalab/FluidThermalCFD.h"
#include "freyalab/Netlist.h"
#include <string>
#include <vector>

namespace freyalab {

enum class PlasmaReactorType {
    CAPACITIVE_CCP_ETCHER = 0, // 13.56 MHz / 60 MHz Dual-Frequency Capacitively Coupled Plasma
    INDUCTIVE_ICP_SOURCE  = 1, // High-Density Inductively Coupled Plasma (ICP coil + wafer bias)
    ATMOSPHERIC_DBD_TORCH = 2  // Atmospheric-pressure Dielectric Barrier Discharge
};

enum class PlasmaGasSpecies {
    ARGON_AR       = 0, // Ar (M = 40 amu, E_iz = 15.76 eV)
    CF4_ETCH       = 1, // CF4 silicon/oxide etch chemistry (M = 88 amu, E_iz = 14.5 eV)
    OXYGEN_O2_ASH  = 2  // O2 photoresist ashing plasma (M = 32 amu, E_iz = 12.07 eV)
};

struct PlasmaPhysicsConfig {
    PlasmaReactorType reactorType = PlasmaReactorType::CAPACITIVE_CCP_ETCHER;
    PlasmaGasSpecies gasSpecies   = PlasmaGasSpecies::ARGON_AR;
    int nx = 40; // Radial / X chamber grid
    int ny = 24; // Axial / Y electrode gap grid

    double chamberRadiusMm  = 160.0; // Chamber radius (300 mm wafer + focus ring) [mm]
    double electrodeGapMm   = 35.0;  // Showerhead-to-chuck gap [mm]
    double pressureMtorr    = 45.0;  // Neutral gas pressure [mTorr]
    double gasTempK         = 330.0; // Neutral gas temperature [K]
    double rfFrequencyMhz   = 13.56; // RF generator frequency [MHz]
    double rfPowerWatts     = 450.0; // Absorbed RF power [W]
    double waferBiasVolt    = -120.0;// Self-bias / chuck DC bias voltage [V]
    int coupledRfNodeId     = -1;    // Optional Netlist RF node ID to derive RF power
};

struct PlasmaPhysicsResult {
    bool converged = false;

    double peakElectronDensityM3  = 0.0; // Max n_e [m^-3]
    double avgElectronTempEv      = 0.0; // Bulk electron temperature T_e [eV]
    double bulkPlasmaPotentialV   = 0.0; // Bulk plasma potential V_p [V]
    double sheathThicknessMm      = 0.0; // Powered electrode Debye/Child-Langmuir sheath [mm]
    double meanIonEnergyEv        = 0.0; // Wafer ion bombardment energy [eV]
    double meanEtchRateNmMin      = 0.0; // Average wafer etch/deposition rate [nm/min]
    double waferUniformityPct     = 0.0; // 1 - (max - min)/(2*avg) uniformity [%]

    int nx = 0;
    int ny = 0;
    std::vector<double> electronDensityFieldM3; // [ny * nx]
    std::vector<double> plasmaPotentialFieldV;  // [ny * nx]
    std::vector<double> electronTempFieldEv;    // [ny * nx]
    std::vector<double> waferIonFluxProfile;    // [nx] radial profile at wafer surface (iy = 0)
};

class PlasmaPhysicsSolver {
private:
    PlasmaPhysicsConfig config;

public:
    explicit PlasmaPhysicsSolver(const PlasmaPhysicsConfig& cfg = PlasmaPhysicsConfig{});

    void setConfig(const PlasmaPhysicsConfig& cfg) { config = cfg; }
    const PlasmaPhysicsConfig& getConfig() const { return config; }

    PlasmaPhysicsResult solve(const Netlist* coupledNetlist = nullptr,
                              const CfdSimulationResult* cfdFlow = nullptr) const;
};

// ============================================================================
// NONLINEAR RF PLASMA SHEATH COMPONENT (SPICE CARD: PLASMA <n+> <n-> [params])
// Stamps Child-Langmuir nonlinear sheath capacitance C_sh(V), Bohm ion
// rectification current, and bulk plasma ohmic resistance into MNA & HB!
// ============================================================================
struct PlasmaSheathParams {
    double cSheath0F      = 45e-12; // Zero-bias sheath capacitance [F]
    double rPlasmaOhm     = 12.0;   // Bulk plasma ohmic resistance [Ohm]
    double vRefVolt       = 15.0;   // Child-Langmuir sheath scale voltage [V]
    double ionSatCurrentA = 0.08;   // Bohm ion saturation current [A]
    double electronTempEv = 3.0;    // Electron temperature Te [eV]
};

class PlasmaSheathComponent : public Component {
private:
    PlasmaSheathParams params;
    double qHistN   = 0.0;
    double ckQHistN = 0.0;

    void evalSheathIVQ(double vSh, double& iSheath, double& gSheath,
                       double& qSheath, double& cSheath) const;

public:
    PlasmaSheathComponent(const std::string& name,
                          const std::vector<NetNode>& nodes,
                          const PlasmaSheathParams& p = PlasmaSheathParams{});

    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx = MnaIndex{}) const override;
    void updateHistory(const MnaMatrixContext& ctx) override;

    void stampAC(CsrMatrixComplex& A_c,
                 std::vector<std::complex<double>>& B_c,
                 double omega,
                 const std::vector<double>& dcState,
                 double ambientTempCelsius) override;

    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{-1}) const override;

    void resetState() override;
    void saveCheckpoint() override;
    void restoreCheckpoint() override;
};

} // namespace freyalab

