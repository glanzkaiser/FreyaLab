#pragma once
#include "Netlist.h"
#include "KLU.h"
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>

// Individual physical layer inside an N-layer 3D IC / Package stackup
struct ThermalStackupLayer {
    std::string name = "Silicon Die";
    double thicknessM = 100.0e-6;     // Layer Z-thickness [m]
    double kInPlaneWmK = 148.0;       // Lateral (X/Y) thermal conductivity [W / (m*K)]
    double kThroughPlaneWmK = 148.0;  // Vertical (Z) thermal conductivity [W / (m*K)] (anisotropic BEOL/underfill)
    double rhoCpJm3K = 1.63e6;        // Volumetric heat capacity [J / (m^3*K)]
    int zSubdivisions = 1;            // Number of FVM control-volume slices along Z in this layer
    bool isHeatsinkFinLayer = false;  // Applies fin-area convection multiplier on top/exposed boundaries
    double finAreaMultiplier = 1.0;   // Effective surface area enhancement factor (e.g., 4.8x for fin array)
};

struct ThermalGridConfig {
    int nx = 48;
    int ny = 32;
    int nz = 2;                  // Layer 0: Silicon Active Die, Layer 1: Package / Heat Spreader (or total Z slices when stackup is set)
    double dieWidthM = 2.0e-3;   // 2.0 mm
    double dieHeightM = 1.5e-3;  // 1.5 mm
    double layerThickM = 100e-6; // 100 um per layer (used when stackup is empty)
    double kSilicon = 148.0;     // Thermal conductivity of Si [W / (m*K)]
    double kPackage = 380.0;     // Thermal conductivity of Cu spreader [W / (m*K)]
    double rhoCpSilicon = 1.63e6;// Volumetric heat capacity of Si [J / (m^3*K)]
    double rhoCpPackage = 3.45e6;// Volumetric heat capacity of Cu [J / (m^3*K)]
    double hConvection = 2500.0; // Bottom/heatsink convection coefficient [W / (m^2*K)]
    double ambientTempK = 300.15;// Reference ambient temperature [K] (27 C)

    // Optional arbitrary N-layer 3D stackup (Silicon Die -> BEOL -> Micro-bumps/Underfill -> TIM -> Cu Lid -> Heatsink Fins)
    std::vector<ThermalStackupLayer> stackup;

    // Helper factory for a realistic 6-layer 2.5D/3D IC + Package + Heatsink stackup
    static std::vector<ThermalStackupLayer> createDefault3DIcStackup() {
        return {
            { "Layer 0: Silicon Active Die",      50.0e-6,  148.0, 148.0, 1.63e6, 1, false, 1.0 },
            { "Layer 1: BEOL Metallization",      12.0e-6,   35.0,   4.2, 2.10e6, 1, false, 1.0 },
            { "Layer 2: Micro-Bumps + Underfill", 45.0e-6,    1.8,   6.5, 1.85e6, 1, false, 1.0 },
            { "Layer 3: Thermal Interface (TIM)", 35.0e-6,    4.5,   4.5, 1.90e6, 1, false, 1.0 },
            { "Layer 4: Copper Lid / Spreader",  500.0e-6,  385.0, 385.0, 3.45e6, 1, false, 1.0 },
            { "Layer 5: Heatsink Base + Fins",  1200.0e-6,  205.0, 205.0, 2.42e6, 1, true,  4.8 }
        };
    }
};

struct ThermalHeatSource {
    std::string componentName;
    double normX;      // Normalized [0.0, 1.0] X position on floorplan
    double normY;      // Normalized [0.0, 1.0] Y position on floorplan
    double powerWatts; // Dissipated Joule / switching power [W]
    int layerIdx = 0;  // Default: Layer 0 (Silicon Active Device Layer)
};

class ElectroThermalSolver {
public:
    explicit ElectroThermalSolver(const ThermalGridConfig& cfg = ThermalGridConfig{});

    // Steady-state 3D FVM heat conduction: G_th * dT = P
    std::vector<double> solveSteadyStateThermal(const std::vector<ThermalHeatSource>& sources);

    // Transient 3D FVM thermal step (Backward-Euler): (G_th + C_th/dt) * dT_new = P + (C_th/dt) * dT_prev
    std::vector<double> stepTransientThermal(const std::vector<ThermalHeatSource>& sources, double dt);

    // Resets temperature field back to ambientTempK
    void resetToAmbient();

    const ThermalGridConfig& getConfig() const { return config; }
    void setConfig(const ThermalGridConfig& newCfg);

    const std::vector<double>& getTemperatureFieldK() const { return tempFieldK; }
    double getMaxTempK() const { return maxTempK; }
    double getMinTempK() const { return minTempK; }
    int getTotalSlicesZ() const { return totalSlicesZ; }

    // Helper: Extract 2D slice (nx * ny) for a given Z layer/slice (0 = Si die, 1 = next layer, ...)
    std::vector<double> getLayerSliceK(int layerZ) const;

    // Samples temperature at normalized (normX, normY) and layerZ
    double sampleTemperatureAtK(double normX, double normY, int layerZ = 0) const {
        int nzEff = std::max(1, totalSlicesZ);
        int ix = std::max(0, std::min(static_cast<int>(std::round(normX * (config.nx - 1))), config.nx - 1));
        int iy = std::max(0, std::min(static_cast<int>(std::round(normY * (config.ny - 1))), config.ny - 1));
        int iz = std::max(0, std::min(layerZ, nzEff - 1));
        int idx = (iz * config.ny + iy) * config.nx + ix;
        return (idx >= 0 && idx < static_cast<int>(tempFieldK.size())) ? tempFieldK[idx] : config.ambientTempK;
    }

private:
    ThermalGridConfig config;
    int totalSlicesZ = 2;
    std::vector<int> layerStartSliceZ; // Maps physical stackup layerIdx -> starting Z-slice index
    std::vector<double> tempFieldK;    // Current absolute temperature [K] per voxel (size nx*ny*totalSlicesZ)
    double minTempK = 300.15;
    double maxTempK = 300.15;

    // Cached 7-point FVM CSR pattern & KLU symbolic analysis for fast self-heating iterations
    bool patternCached = false;
    int cachedTotalCells = 0;
    CsrMatrix cachedPattern;
    KluSymbolicContext cachedKluSymbolic;

    void rebuildSliceMetadata();

    // Shared 7-point anisotropic FVM stencil builder & hybrid KLU (>=300) / CSR-LU (<300) linear solver
    std::vector<double> assembleAndSolveFvm(const std::vector<ThermalHeatSource>& sources, double dtTransient);
};

