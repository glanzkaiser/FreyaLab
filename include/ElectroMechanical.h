// ElectroMechanical.h
#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

enum class ElectroMechCouplingMode {
    DIRECT_ELECTRIC_CONDUCTION = 0, // Method 1: Apply V/I boundary conditions directly to 3D conductors -> Joule heat -> Stress
    SYSTEM_CIRCUIT_COUPLING    = 1  // Method 2: SPICE Netlist transient/DC currents & power losses + EM Lorentz forces -> Stress
};

enum class MechanicalStructurePreset {
    ACTIVE_SCHEMATIC_BUSBAR = 0, // Derived from active schematic traces & power devices
    HIGH_CURRENT_BUSBAR     = 1, // U-shaped / straight heavy copper power busbar with bolted end anchors
    BGA_PACKAGE_WARPAGE     = 2  // Silicon die + solder bump array + FR4 substrate CTE mismatch bending
};

struct CircuitThermalMechLoad {
    std::string componentName;
    double normX = 0.5;
    double normY = 0.5;
    double powerLossWatts = 0.0;
    double currentAmps = 0.0;
    double magneticFluxTesla = 0.0;
};

struct ElectroMechanicalConfig {
    int nx = 24;
    int ny = 16;
    int nz = 4; // Z-layers: 0=Substrate/Base, 1=Dielectric/TIM, 2=Copper Trace/Busbar, 3=Top Package/Die

    ElectroMechCouplingMode mode = ElectroMechCouplingMode::DIRECT_ELECTRIC_CONDUCTION;
    MechanicalStructurePreset preset = MechanicalStructurePreset::HIGH_CURRENT_BUSBAR;

    // Method 1: Direct Electric Conduction Boundary Conditions
    double appliedVoltageV = 0.25;      // Terminal-to-terminal potential (V)
    double appliedCurrentA = 25.0;      // Or injected current (A) when useCurrentSourceBc = true
    bool useCurrentSourceBc = false;
    double appliedPressureMpa = 0.0;      // Uniform clamping / external mechanical pressure on top face (MPa)
    double externalMagneticFieldT = 0.15; // External B_z (Tesla) for Lorentz body force f = J x B

    // Ambient & Convection Boundary Conditions
    double ambientTempK = 300.15;       // Synced with Netlist .TEMP
    double convectiveCoeffWm2K = 25.0;  // Natural/forced air cooling on top surface

    // Physical Geometry (mm)
    double lengthMm = 40.0;
    double widthMm  = 24.0;
    double heightMm = 3.2;

    // Material Properties (Copper Conductor vs. FR4/Silicon Substrate)
    double copperSigmaSm      = 5.96e7; // Electrical conductivity (S/m)
    double copperKThermal     = 385.0;  // Thermal conductivity (W/mK)
    double copperYoungsGpa    = 117.0;  // Young's modulus E (GPa)
    double copperPoisson      = 0.34;   // Poisson's ratio nu
    double copperCtePpmK      = 16.5;   // Coefficient of thermal expansion (1e-6 / K)
    double copperDensityKgM3  = 8960.0; // Mass density (kg/m^3)
    double copperYieldMpa     = 210.0;  // Yield strength for safety factor (MPa)

    double subKThermal        = 1.4;    // FR4/Package thermal conductivity (W/mK)
    double subYoungsGpa       = 24.0;   // FR4/Package Young's modulus (GPa)
    double subPoisson         = 0.22;
    double subCtePpmK         = 14.0;   // Substrate CTE (1e-6 / K)
};

struct ElectroMechanicalResult {
    int nx = 0;
    int ny = 0;
    int nz = 0;
    int totalElements = 0;
    int totalNodes = 0;
    int solverIterations = 0;

    // 3D Volumetric Field Arrays (size = nx * ny * nz)
    std::vector<double> voltageV;
    std::vector<double> currentDensityAm2;
    std::vector<double> jouleHeatWm3;
    std::vector<double> temperatureK;
    std::vector<double> dispXMm;
    std::vector<double> dispYMm;
    std::vector<double> dispZMm;
    std::vector<double> totalDispMm;
    std::vector<double> vonMisesStressMpa;
    std::vector<double> lorentzForceNm3;
    std::vector<uint8_t> isConductorCell;
    std::vector<uint8_t> isClampedAnchor;

    // Summary Engineering Telemetry
    double totalCurrentA = 0.0;
    double totalJoulePowerW = 0.0;
    double peakTempK = 300.15;
    double maxTempRiseK = 0.0;
    double maxDisplacementMm = 0.0;
    double maxVonMisesMpa = 0.0;
    double maxLorentzForceNm3 = 0.0;
    double safetyFactor = 10.0;
    double firstVibrationModeHz = 0.0;
};

class ElectroMechanicalSolver {
public:
    explicit ElectroMechanicalSolver(const ElectroMechanicalConfig& cfg = ElectroMechanicalConfig{});

    void setConfig(const ElectroMechanicalConfig& cfg) { config = cfg; }
    const ElectroMechanicalConfig& getConfig() const { return config; }

    ElectroMechanicalResult solve(
        const std::vector<CircuitThermalMechLoad>& circuitLoads = {},
        const std::vector<double>& externalConductorMask2D = {});

    std::vector<double> extractLayerSlice(const std::vector<double>& field3D, int layerZ) const;

private:
    ElectroMechanicalConfig config;

    void buildConductorAndAnchorMasks(
        const std::vector<CircuitThermalMechLoad>& circuitLoads,
        const std::vector<double>& externalConductorMask2D,
        std::vector<uint8_t>& outCond,
        std::vector<uint8_t>& outAnchor) const;
};

