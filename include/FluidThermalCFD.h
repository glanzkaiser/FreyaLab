#pragma once

#include "freyalab/ElectroThermal.h"
#include "freyalab/KLU.h"
#include "freyalab/math.h"
#include <string>
#include <vector>

enum class CfdCoolingMedium {
    FORCED_AIR_HEATSINK,       // Air cooling across extruded aluminum fins (k = 0.026 W/mK)
    LIQUID_WATER_MICROCHANNEL, // Deionized water microchannels etched in Si/Cu (k = 0.606 W/mK)
    DIELECTRIC_FLUORINERT      // Two-phase/single-phase immersion dielectric fluid (FC-72)
};

struct CfdCoolingConfig {
    CfdCoolingMedium medium = CfdCoolingMedium::FORCED_AIR_HEATSINK;
    int nx = 28;                     // Streamwise X cells
    int ny = 20;                     // Spanwise Y cells
    int nz = 5;                      // Vertical Z channel cells (3D Navier-Stokes boundary layer)
    int maxSimpleIters = 18;         // Outer 3D SIMPLE pressure-velocity-energy coupling iterations
    double domainLengthMm = 20.0;    // Flow channel length X (mm)
    double domainWidthMm  = 16.0;    // Flow channel width Y (mm)
    double channelHeightMm = 1.5;    // Hydraulic channel gap Z (mm)
    double inletVelocityMs = 2.5;    // Inlet flow velocity U_in (m/s)
    double inletTempK = 300.15;      // Coolant inlet temperature (27 C)
    double finDensityFactor = 1.4;   // Fin/microchannel surface area & Darcy drag multiplier
    double packageThicknessMm = 0.85;// Effective Silicon + Cu heat-spreader thermal mass thickness (mm)
};

struct CfdStreamlinePoint {
    double u = 0.0;       // Normalized X
    double v = 0.0;       // Normalized Y
    double w = 0.25;      // Normalized Z channel elevation for 3D OpenGL viewport
    double tempK = 300.15;
    double speedMs = 0.0;
};

struct CfdSimulationResult {
    bool converged = false;
    int activeCells = 0;             // Total 3D fluid cells (nx * ny * nz)
    int simpleIterations = 0;        // Executed 3D Navier-Stokes SIMPLE iterations
    double continuityResidual = 0.0; // Final normalized mass conservation residual ||div(u)||
    double maxFluidTempK = 300.15;
    double outletAvgTempK = 300.15;
    double peakDieTempCooledK = 300.15;
    double avgConvectiveCoeffWm2K = 0.0;
    double pressureDropPa = 0.0;     // Solved 3D Navier-Stokes dP = P_in - P_out [Pa]
    double pumpingPowerMw = 0.0;
    double totalHeatRemovedW = 0.0;
    double thermalTimeConstantSec = 0.0; // Lumped package thermal time constant tau = C_th / (h * A)
    double cooldownTime95Sec = 0.0;      // Time required to reach 95% steady-state cooling (3 * tau)

    // Backward-compatible 2D depth-averaged / wall-adjacent slices [nx * ny]
    std::vector<double> fluidTempK;
    std::vector<double> velocityMagMs;
    std::vector<double> localConvCoeff;
    std::vector<double> cooledDieTempK;

    // Full 3D volumetric Navier-Stokes fields [nx * ny * nz] for 3D OpenGL FBO viewport
    std::vector<double> volumeFluidTempK;
    std::vector<double> volumeSpeedMs;
    std::vector<double> volumePressurePa;

    // Integrated 3D Navier-Stokes velocity-temperature streamlines (u, v, w)
    std::vector<std::vector<CfdStreamlinePoint>> streamlines;
};

class FluidThermalCfdSolver {
public:
    explicit FluidThermalCfdSolver(const CfdCoolingConfig& cfg = CfdCoolingConfig{});

    // Solves full 3D Incompressible Navier-Stokes (SIMPLE) + 3D CHT Energy coupled with die heat sources
    CfdSimulationResult solveConjugateHeatTransfer(const std::vector<ThermalHeatSource>& dieSources);

    const CfdCoolingConfig& getConfig() const { return config; }
    void setConfig(const CfdCoolingConfig& newCfg) { config = newCfg; }

private:
    CfdCoolingConfig config;

    struct FluidMaterialProps {
        double densityKgM3;
        double specificHeatJKgK;
        double thermalCondWmK;
        double dynamicViscosityPas;
        double prandtlNumber;
        double thermalExpansion1K;
    };

    FluidMaterialProps getMediumProperties() const;
};

