#pragma once

#include "freyalab/ACCircuit.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/ElectroThermal.h"
#include "freyalab/ElectromagneticSimulation.h"
#include "freyalab/FileParser.h"
#include "freyalab/FluidThermalCFD.h"
#include "freyalab/LayoutGeometry.h"
#include "freyalab/MeasureEvaluator.h"
#include "freyalab/Netlist.h"
#include "freyalab/NoiseCircuit.h"
#include "freyalab/PulseCircuit.h"
#include "freyalab/StatisticalSweep.h"
#include "freyalab/PeriodicAnalysis.h"

#include <memory>
#include <string>
#include <utility>
#include <vector>

struct ComponentLayoutHint {
    std::string typeStr;
    float posX = 0.0f;
    float posY = 0.0f;
    float rotationAngle = 0.0f;
    std::vector<std::string> connectedNodes;
};

struct ElectroThermalUiSettings {
    int gridPresetIdx = 1;          // 0 = 12x8x6, 1 = 48x32x6, 2 = 64x48x6, 3 = 128x96x6 (73.7k BiCGSTAB)
    int selectedLayerZ = 0;         // 0..5 stackup layer
    float powerScaleMultiplier = 10.0f;
    bool autoSolve = true;
};

struct EmUiSettings {
    int structureIdx = 0;           // 0 = Active Schematic PCB, 1 = Imported Layout, 2..4 = Presets
    int meshPresetIdx = 0;          // 0 = Fast Preview (20x15x6), 1 = Standard (40x30x12), 2 = Fine (64x48x28)DOFs (64x48x28 BiCGSTAB)
    float freqGHz = 62.0f;
    float steerThetaDeg = 0.0f;
    bool backAnnotateToAc = false;
    int portPosNodeId = 1;
    int portNegNodeId = 0;
};

struct CfdUiSettings {
    int mediumIdx = 0;              // 0 = Forced Air, 1 = Water Microchannel, 2 = FC-72
    int flowStrengthIdx = 1;        // 0 = Weak, 1 = Medium, 2 = Strong, 3 = Custom
    int meshPresetIdx = 0;          // 0 = Standard (28x20x5), 1 = Fine 250k Cells (80x60x52 BiCGSTAB)
    float inletVelocityMs = 3.0f;
    float inletTempC = 27.0f;
    bool coolTab2Em = true;
};


class SimulationWorkspace {
public:
    SimulationWorkspace();

    // --- 1. Netlist Loading & Circuit Execution (Headless CLI + GUI) ---
    bool loadNetlistFromFile(const std::string& filepath, std::string& outError);
    void setNetlist(std::shared_ptr<Netlist> existingNetlist);
    std::shared_ptr<Netlist> getNetlist() const { return netlist; }

    // Runs DC operating point and any explicit .DC/.AC/.TRAN/.NOISE directives + .MEASURE evaluation
    void executeBatchDirectives();
    bool solveDcOperatingPoint();
    void runTransientSweep(const PulseSimulationOptions& opts,
                           const std::vector<std::pair<NetNode, NetNode>>& monitorPairs);
    void runAcSweep(double startFreqHz, double stopFreqHz, int points,
                    const std::vector<std::pair<NetNode, NetNode>>& monitorPairs);

    // --- 2. Synchronized 4-Way Multi-Physics Orchestration ---
    // Tab 1: 6-Layer 3D Electro-Thermal FVM + Two-Way SPICE Relaxation
    void updateElectroThermal(const std::map<std::string, ComponentLayoutHint>& layoutHints,
                              double stimulusV,
                              bool isAcStimulus);

    // Tab 3: 3D Incompressible Navier-Stokes SIMPLE CHT + Optional Thermal Override to Tab 2
    void updateFluidThermalCfd(const std::map<std::string, ComponentLayoutHint>& layoutHints);

    // Tab 2 & Tab 5: Pure 3D Vector Maxwell Edge-FEM + Closed 3D Huygens Radiation + S11->AC
    void updateElectromagnetics(const std::map<std::string, ComponentLayoutHint>& layoutHints,
                                double stimulusV,
                                bool isAcStimulus);
    void applyInstantBeamSteer(double steerDeg);

    // --- 3. Statistical .MC & .ALTER Sweeps ---
    StatisticalSweepReport runMonteCarloSweep(const std::string& deckPath, int numTrials, uint64_t seed);
    StatisticalSweepReport runAlterCornerSweep(const std::string& deckPath, uint64_t seed);

    // --- 4. CAD Layout Import/Export Helpers ---
    bool importCadLayout(const std::string& path, std::string& outStatus);
    void invalidateAllCaches();

    // --- Public State & Settings Accessed by CLI & GUI Viewports ---
    ElectroThermalUiSettings thermalSettings;
    EmUiSettings emSettings;
    CfdUiSettings cfdSettings;

    // Core 3D Physics Solvers & Latest Results
    ElectroThermalSolver thermalSolver;
    FluidThermalCfdSolver cfdSolver;
    ElectromagneticSimulator emSolver;

    CfdSimulationResult latestCfdResult;
    EmSimulationResult latestEmResult;
    bool hasCfdResult = false;
    bool hasEmResult = false;

    // Cross-Physics Coupling State (formerly static globals in Visualization.cpp)
    std::vector<ThermalHeatSource> activeHeatSources;
    std::vector<double> sharedDieTempSliceK;
    int sharedThermalNx = 48;
    int sharedThermalNy = 32;
    double sharedAmbientK = 300.15;
    double sharedThermalChecksum = 0.0;
    double totalDiePowerW = 0.0;

    bool cfdCoolingActive = false;
    std::string sharedCfdMediumLabel = "Forced Air";
    double sharedCfdAvgH = 0.0;

    // EM-SPICE Coupling & Inline Bode Telemetry
    double coupledZLoadOhms = 50.0;
    std::vector<float> acBodeFreqGhz;
    std::vector<float> acBodeMagDb;

    // External CAD Layout State
    LayoutDesign activeLayoutDesign;
    std::vector<double> importedCopperMask;

    // Statistical Report State (Tab 6)
    StatisticalSweepReport latestStatReport;
    bool hasStatReport = false;

private:
    std::shared_ptr<Netlist> netlist;
    freyalab::PssResult lastPssResult;
    double lastThermalSignature = -1.0;
    double lastCfdSignature = -1.0;
    double lastEmSignature = -1.0;
    std::vector<EmFarFieldSample> unsteeredFarFieldGrid;
    double unsteeredPeakGainDb = 0.0;


    void harvestHeatSourcesFromNetlist(const std::map<std::string, ComponentLayoutHint>& layoutHints,
                                       double powerGain);
    double computeThermalSignature() const;
    double computeCfdSignature() const;
    double computeEmSignature() const;
};

