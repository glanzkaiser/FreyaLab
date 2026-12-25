// SmartMaterialsCoupling.h
#pragma once

#include "freyalab/ElectromagneticSimulation.h"
#include "freyalab/Netlist.h"
#include <string>
#include <vector>

namespace freyalab {

enum class SmartMaterialType {
    PIEZO_PZT_5H        = 0, // Soft PZT-5H ceramic (d33 = 593 pm/V, d31 = -274 pm/V)
    PIEZO_ALN_THIN_FILM = 1, // CMOS-compatible AlN (d33 = 5.5 pm/V, d31 = -2.1 pm/V)
    MAGNETO_TERFENOL_D  = 2, // Giant magnetostrictive TbDyFe2 (lambda_s = 1600 ppm, B_sat = 0.8 T)
    MAGNETO_GALFENOL    = 3  // Ductile FeGa alloy (lambda_s = 350 ppm, B_sat = 0.5 T)
};

struct SmartMaterialsConfig {
    SmartMaterialType material = SmartMaterialType::PIEZO_PZT_5H;
    int nx = 20;
    int ny = 16;
    int nz = 8;

    double lengthMm         = 10.0;  // Block X length [mm]
    double widthMm          = 8.0;   // Block Y width [mm]
    double thicknessMm      = 1.2;   // Block Z height [mm]
    double appliedVoltageV  = 24.0;  // Top-to-bottom electrode voltage [V]
    double appliedBFieldT   = 0.25;  // External magnetic flux density B_z [T]
    double externalForceN   = 0.0;   // Top-face compressive/tensile mechanical load [N]
    int coupledNodeId       = -1;    // Optional Netlist node ID driving electrode voltage
};

struct SmartMaterialsResult {
    bool converged = false;

    double maxDisplacementUm     = 0.0; // Peak 3D displacement ||u|| [um]
    double tipDeflectionZUm      = 0.0; // Mean top-surface Z stroke [um]
    double peakVonMisesStressMpa = 0.0; // Peak 3D von Mises stress [MPa]
    double peakElectricFieldVmm  = 0.0; // Peak internal |E| [V/mm]
    double magnetostrictivePpm   = 0.0; // Induced magnetostrictive strain [ppm]
    double harvestedSenseVolt    = 0.0; // Direct piezo/Villari open-circuit sense voltage [V]
    double storedElasticEnergyMj = 0.0; // Total elastic + electromechanical strain energy [mJ]

    int nx = 0;
    int ny = 0;
    int nz = 0;
    std::vector<double> displacementMeters; // [nx * ny * nz * 3] (ux, uy, uz)
    std::vector<double> vonMisesStressMpa;  // [nx * ny * nz]
    std::vector<double> electricFieldVm;    // [nx * ny * nz]
};

class SmartMaterialsSolver {
private:
    SmartMaterialsConfig config;

public:
    explicit SmartMaterialsSolver(const SmartMaterialsConfig& cfg = SmartMaterialsConfig{});

    void setConfig(const SmartMaterialsConfig& cfg) { config = cfg; }
    const SmartMaterialsConfig& getConfig() const { return config; }

    SmartMaterialsResult solve(const Netlist* coupledNetlist = nullptr,
                               const EmSimulationResult* emRes = nullptr) const;
};

} // namespace freyalab


