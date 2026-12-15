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

// Moved above ThermalGridConfig so tileSourcesAcrossWaferGrid can use it
struct ThermalHeatSource {
    std::string componentName;
    double normX;      // Normalized [0.0, 1.0] X position on floorplan
    double normY;      // Normalized [0.0, 1.0] Y position on floorplan
    double powerWatts; // Dissipated Joule / switching power [W]
    int layerIdx = 0;  // Default: Layer 0 (Silicon Active Device Layer)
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

    // Helper factory for a multi-tier 3D-IC stacked die + package + heatsink stackup
    // Tier k active silicon die sits at layer index (3 * k)
    static std::vector<ThermalStackupLayer> createStackedMultiDie3DIcStackup(int numActiveTiers = 2) {
        int tiers = std::max(1, numActiveTiers);
        std::vector<ThermalStackupLayer> layers;
        layers.reserve(tiers * 3 + 3);

        for (int t = 0; t < tiers; ++t) {
            std::string prefix = "Tier " + std::to_string(t);
            layers.push_back({ prefix + " Active Silicon Die", 50.0e-6, 148.0, 148.0, 1.63e6, 1, false, 1.0 });
            layers.push_back({ prefix + " BEOL Metallization", 12.0e-6,  35.0,   4.2, 2.10e6, 1, false, 1.0 });
            if (t + 1 < tiers) {
                layers.push_back({ prefix + "->" + std::to_string(t + 1) + " TSV + Micro-Bumps", 35.0e-6, 2.4, 8.5, 1.85e6, 1, false, 1.0 });
            }
        }

        layers.push_back({ "Thermal Interface (TIM)",   35.0e-6,   4.5,   4.5, 1.90e6, 1, false, 1.0 });
        layers.push_back({ "Copper Lid / Spreader",    500.0e-6, 385.0, 385.0, 3.45e6, 1, false, 1.0 });
        layers.push_back({ "Heatsink Base + Fins",    1200.0e-6, 205.0, 205.0, 2.42e6, 1, true,  4.8 });
        return layers;
    }

    // Helper factory for Backside Power Delivery (BSPDN / Nano-TSV) + SoIC Hybrid-Bonded 3D-IC + CoWoS Interposer
    // Tier k active silicon die sits at layer index (3 + 3 * k)
    static std::vector<ThermalStackupLayer> createBspdnCowosSoicStackup(int numActiveTiers = 2) {
        int tiers = std::max(1, numActiveTiers);
        std::vector<ThermalStackupLayer> layers;
        layers.reserve(tiers * 3 + 6);

        // 2.5D CoWoS Silicon Interposer & Backside Power Delivery Network (BSPDN) beneath Tier 0
        layers.push_back({ "CoWoS Silicon Interposer + RDL",  65.0e-6, 110.0,  95.0, 1.75e6, 1, false, 1.0 });
        layers.push_back({ "CoWoS Micro-Bumps + Underfill",   45.0e-6,   1.8,   6.5, 1.85e6, 1, false, 1.0 });
        layers.push_back({ "BSPDN Backside PDN + Nano-TSVs",  14.0e-6, 220.0,  65.0, 2.95e6, 1, false, 1.0 });

        // Vertically stacked SoIC hybrid-bonded dies (thinned Tier 0 Logic -> Cu-Cu SoIC -> Tier 1+ Cache/Compute)
        for (int t = 0; t < tiers; ++t) {
            std::string prefix = "Tier " + std::to_string(t);
            double siThickM = (t == 0) ? 20.0e-6 : 45.0e-6; // Tier 0 thinned to 20 um for BSPDN nano-TSVs
            layers.push_back({ prefix + " Active Silicon (SoIC)", siThickM, 148.0, 148.0, 1.63e6, 1, false, 1.0 });
            layers.push_back({ prefix + " Frontside Signal BEOL", 10.0e-6,   38.0,   4.8, 2.10e6, 1, false, 1.0 });
            if (t + 1 < tiers) {
                layers.push_back({ prefix + "->" + std::to_string(t + 1) + " SoIC Cu-Cu Hybrid Bond", 4.0e-6, 120.0, 48.0, 2.80e6, 1, false, 1.0 });
            }
        }

        // Top Package TIM, Copper Lid & Heatsink
        layers.push_back({ "Thermal Interface (TIM)",   35.0e-6,   4.5,   4.5, 1.90e6, 1, false, 1.0 });
        layers.push_back({ "Copper Lid / Spreader",    500.0e-6, 385.0, 385.0, 3.45e6, 1, false, 1.0 });
        layers.push_back({ "Heatsink Base + Fins",    1200.0e-6, 205.0, 205.0, 2.42e6, 1, true,  4.8 });
        return layers;
    }

    // Helper factory for Wafer-Scale System-on-Wafer (SoW / InFO-SoW) Multi-Chiplet Grid + Direct Liquid Coldplate
    // Tier k active silicon die sits at layer index (3 + 3 * k)
    static std::vector<ThermalStackupLayer> createSystemOnWaferStackup(int numActiveTiers = 2) {
        int tiers = std::max(1, numActiveTiers);
        std::vector<ThermalStackupLayer> layers;
        layers.reserve(tiers * 3 + 6);

        // Wafer-Scale Carrier Substrate, High-Density InFO-SoW RDL & Wafer Backside Power Delivery
        layers.push_back({ "300mm SoW Carrier + Power Plane", 350.0e-6, 165.0, 120.0, 1.95e6, 1, false, 1.0 });
        layers.push_back({ "InFO-SoW Multi-Layer RDL + Molding", 28.0e-6,  18.0,   5.2, 1.85e6, 1, false, 1.0 });
        layers.push_back({ "SoW Backside PDN + Cu Pillars",     18.0e-6, 240.0,  78.0, 3.05e6, 1, false, 1.0 });

        // Vertically stacked SoW logic / HBM / AI compute chiplets across wafer reticle grid
        for (int t = 0; t < tiers; ++t) {
            std::string prefix = "SoW Tier " + std::to_string(t);
            double siThickM = (t == 0) ? 25.0e-6 : 50.0e-6;
            layers.push_back({ prefix + " Chiplet Array Silicon", siThickM, 148.0, 148.0, 1.63e6, 1, false, 1.0 });
            layers.push_back({ prefix + " Frontside Fine-Pitch BEOL", 10.0e-6, 42.0,  5.5, 2.10e6, 1, false, 1.0 });
            if (t + 1 < tiers) {
                layers.push_back({ prefix + "->" + std::to_string(t + 1) + " SoW Hybrid Bond / TSV", 5.0e-6, 130.0, 52.0, 2.85e6, 1, false, 1.0 });
            }
        }

        // Wafer-Scale Liquid-Metal TIM + Copper Coldplate + Microchannel Liquid Fins
        layers.push_back({ "Liquid-Metal TIM (Indium/Ga)",     25.0e-6,  28.0,  28.0, 2.35e6, 1, false, 1.0 });
        layers.push_back({ "Wafer Copper Coldplate Base",     800.0e-6, 395.0, 395.0, 3.45e6, 1, false, 1.0 });
        layers.push_back({ "SoW Microchannel Liquid Fins",   1500.0e-6, 395.0, 395.0, 3.45e6, 1, true,  6.5 });
        return layers;
    }

    // Replicates single-chiplet heat sources across an (reticlesX x reticlesY) System-on-Wafer grid
    static std::vector<ThermalHeatSource> tileSourcesAcrossWaferGrid(
        const std::vector<ThermalHeatSource>& unitSources,
        int reticlesX = 3,
        int reticlesY = 3,
        double kerfMarginNorm = 0.04)
    {
        int rx = std::max(1, reticlesX);
        int ry = std::max(1, reticlesY);
        if (rx == 1 && ry == 1) return unitSources;

        std::vector<ThermalHeatSource> tiled;
        tiled.reserve(unitSources.size() * static_cast<size_t>(rx * ry));

        double cellW = 1.0 / static_cast<double>(rx);
        double cellH = 1.0 / static_cast<double>(ry);
        double activeFrac = std::max(0.5, 1.0 - 2.0 * kerfMarginNorm);

        for (int gy = 0; gy < ry; ++gy) {
            for (int gx = 0; gx < rx; ++gx) {
                std::string suffix = "_R" + std::to_string(gx) + "_" + std::to_string(gy);
                for (const auto& src : unitSources) {
                    double mappedX = (gx + kerfMarginNorm + src.normX * activeFrac) * cellW;
                    double mappedY = (gy + kerfMarginNorm + src.normY * activeFrac) * cellH;
                    tiled.push_back({
                        src.componentName + suffix,
                        std::max(0.0, std::min(1.0, mappedX)),
                        std::max(0.0, std::min(1.0, mappedY)),
                        src.powerWatts,
                        src.layerIdx
                    });
                }
            }
        }
        return tiled;
    }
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

