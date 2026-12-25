// ElectroChemicalSolver.h
#pragma once

#include "freyalab/ElectroThermal.h"
#include "freyalab/FluidThermalCFD.h"
#include "freyalab/Netlist.h"
#include <string>
#include <vector>

namespace freyalab {

// ============================================================================
// 1. DOYLE-FULLER-NEWMAN (DFN P2D) LITHIUM-ION BATTERY SOLVER
// ============================================================================
struct LithiumIonDfnConfig {
    int nxAnode      = 12;      // Anode spatial cells
    int nxSeparator  = 6;       // Separator spatial cells
    int nxCathode    = 12;      // Cathode spatial cells
    int nrParticle   = 8;       // Radial spherical particle shells

    double cellAreaM2        = 0.05;     // Active electrode area [m^2]
    double anodeThicknessM   = 75.0e-6;  // Graphite anode thickness [m]
    double sepThicknessM     = 20.0e-6;  // Polymer separator thickness [m]
    double cathodeThicknessM = 70.0e-6;  // NMC811 cathode thickness [m]
    double particleRadiusM   = 5.0e-6;   // Active particle radius Rs [m]

    double initialSoc        = 0.85;     // Initial State of Charge in [0, 1]
    double cRate             = 1.0;      // Discharge (+)/Charge (-) C-rate
    double nominalCapacityAh = 2.5;      // Cell capacity [Ah]
    double ambientTempK      = 300.15;   // Cell temperature [K]
    double durationSec       = 1800.0;   // Simulation duration [s]
    double dtSec             = 5.0;      // Time step [s]
    int coupledCurrentNodeId = -1;       // Optional Netlist node to read load current
};

struct LithiumIonDfnResult {
    bool converged = false;
    double finalTerminalVoltageV = 0.0;
    double finalSoc = 0.0;
    double totalHeatGeneratedW = 0.0;
    double maxOverpotentialV = 0.0;
    double minElectrolyteConcMolM3 = 0.0;
    double maxElectrolyteConcMolM3 = 0.0;

    std::vector<double> timeSec;
    std::vector<double> terminalVoltageV;
    std::vector<double> socHistory;
    std::vector<double> heatGenerationW;
    std::vector<double> electrolyteConcProfile; // Final c_e(x) across anode+sep+cathode [mol/m^3]
};

class LithiumIonDfnSolver {
private:
    LithiumIonDfnConfig config;
    static double evalAnodeOcpV(double theta);
    static double evalCathodeOcpV(double theta);

public:
    explicit LithiumIonDfnSolver(const LithiumIonDfnConfig& cfg = LithiumIonDfnConfig{});
    void setConfig(const LithiumIonDfnConfig& cfg) { config = cfg; }
    const LithiumIonDfnConfig& getConfig() const { return config; }

    LithiumIonDfnResult solve(const Netlist* coupledNetlist = nullptr,
                              double thermalTempK = -1.0) const;
};

// ============================================================================
// 2. ELECTROCHEMICAL MIGRATION (ECM) & DENDRITE GROWTH SOLVER
// ============================================================================
struct ElectrochemicalMigrationConfig {
    int nx = 32;
    int ny = 16;
    double traceBiasV         = 5.0;     // DC bias across adjacent conductors [V]
    double traceSpacingMm     = 0.15;    // Conductor gap [mm]
    double relativeHumidityPct= 85.0;    // Ambient RH [%]
    double temperatureK       = 338.15;  // Surface temperature [K] (65 C)
    double metalIonMobility   = 5.5e-8;  // Cu2+/Ag+ surface film mobility [m^2/(V*s)]
    double activationEnergyEv = 0.58;    // Arrhenius barrier [eV]
};

struct ElectrochemicalMigrationResult {
    bool converged = false;
    bool shortCircuitPredicted = false;
    double dendriteGrowthRateUmPerHr = 0.0;
    double meanTimeToShortHours      = 0.0;
    double peakIonicCurrentDensityAm2= 0.0;
    int nx = 0;
    int ny = 0;
    std::vector<double> ionConcentrationField; // Normalized Cu2+ concentration [ny * nx]
};

class ElectrochemicalMigrationSolver {
private:
    ElectrochemicalMigrationConfig config;

public:
    explicit ElectrochemicalMigrationSolver(const ElectrochemicalMigrationConfig& cfg = ElectrochemicalMigrationConfig{});
    void setConfig(const ElectrochemicalMigrationConfig& cfg) { config = cfg; }
    const ElectrochemicalMigrationConfig& getConfig() const { return config; }

    ElectrochemicalMigrationResult solve(double biasOverrideV = -1.0,
                                         double tempOverrideK = -1.0) const;
};

// ============================================================================
// 3. MULTI-SPECIES REACTING CFD FLOW SOLVER (ARRHENIUS KINETICS + CHT)
// ============================================================================
struct ReactingCfdConfig {
    int nx = 36;
    int ny = 18;
    double channelLengthMm  = 20.0;
    double channelHeightMm  = 2.0;
    double inletVelocityMs  = 1.5;
    double inletTempK       = 350.0;
    double inletFuelMassFrac= 0.08;
    double preExpFactor     = 2.5e7;   // Arrhenius A [1/s]
    double activationTempK  = 5200.0;  // Ea / R [K]
    double heatOfReactionJkg= 1.8e6;   // Exothermic enthalpy [J/kg]
};

struct ReactingCfdResult {
    bool converged = false;
    double outletConversionPct = 0.0;
    double peakFlameTempK      = 0.0;
    double totalChemicalHeatW  = 0.0;
    int nx = 0;
    int ny = 0;
    std::vector<double> temperatureFieldK; // [ny * nx]
    std::vector<double> fuelMassFracField; // [ny * nx]
    std::vector<double> reactionRateField; // [ny * nx]
};

class ReactingCfdSolver {
private:
    ReactingCfdConfig config;

public:
    explicit ReactingCfdSolver(const ReactingCfdConfig& cfg = ReactingCfdConfig{});
    void setConfig(const ReactingCfdConfig& cfg) { config = cfg; }
    const ReactingCfdConfig& getConfig() const { return config; }

    ReactingCfdResult solve(const CfdSimulationResult* baseCfd = nullptr) const;
};

} // namespace freyalab

