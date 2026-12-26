// Netlist.h
#pragma once
#include "CircuitComponents.h"
#include "ElectromagneticSimulation.h"
#include "math.h"
#include "KLU.h"
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include <algorithm>
#include <cctype>

class BsimCmgFet;

struct EmPortBackAnnotation {
    bool enabled = false;
    NetNode portPos{0};
    NetNode portNeg{0};
    const ElectromagneticSimulator* emSolver = nullptr;
};

struct NetlistSimulationOptions {
    double startTime = 0.0;
    double stopTime = 1e-3;
    double initialDt = 1e-6;
    double minDt = 1e-9;
    double maxDt = 1e-5;
    double relTol = 1e-3;
    double absTol = 1e-6;
    int maxIterations = 20;
    bool useInitialConditions = false; // Preserve existing stateV/historicV without resetting DC OP
};

struct StepDirective {
    bool active = false;
    bool isTempSweep = false;     // true for .STEP TEMP, false for .STEP PARAM <name>
    std::string paramName;
    double startVal = 0.0;
    double stopVal  = 0.0;
    double stepVal  = 1.0;
};
struct MeasureDirective {
    enum class Domain { TRAN, AC, DC };
    enum class Func {
        TRIG_TARG, // Propagation delay & rise/fall slew: TRIG V(a) VAL=... RISE=1 TARG V(b) VAL=... FALL=1
        AVG,       // Time/sweep average: AVG V(out) FROM=1n TO=10n
        RMS,       // Root-mean-square: RMS I(Vdd) FROM=1n TO=10n
        MAX,       // Peak maximum: MAX V(out) [FROM=... TO=...]
        MIN,       // Peak minimum: MIN V(out) [FROM=... TO=...]
        PP,        // Peak-to-peak: MAX - MIN
        WHEN,      // Threshold crossing: WHEN VDB(out)=-3.0 (e.g., -3dB AC bandwidth)
        FIND_WHEN  // Conditional value: FIND V(out) WHEN V(clk)=0.9 RISE=1
    };

    Domain domain = Domain::TRAN;
    Func func = Func::TRIG_TARG;
    std::string measureName;     // e.g., "tpd_hl", "slew_rise", "p_avg", "bw_3db"

    // Target signal expression (e.g., "V(out)", "V(in,out)", "VDB(out)", "I(Vdd)")
    std::string targetExpr;
    NetNode targetPos{0};
    NetNode targetNeg{0};
    bool isCurrentMeasure = false;
    std::string currentSourceName;
    bool isDbMagnitude = false;

    // TRIG / TARG parameters (for delay & slew)
    std::string trigExpr;
    NetNode trigPos{0};
    NetNode trigNeg{0};
    double trigVal = 0.0;
    int trigEdge = 0;            // +1 = RISE, -1 = FALL, 0 = CROSS
    int trigOccurrence = 1;      // RISE=1, FALL=2, etc.

    std::string targExpr;
    NetNode targPos{0};
    NetNode targNeg{0};
    double targVal = 0.0;
    int targEdge = 0;
    int targOccurrence = 1;

    // Window & threshold parameters
    double fromVal = -1e30;
    double toVal   =  1e30;
    double whenVal =  0.0;
};

struct MeasureResult {
    std::string measureName;
    bool passed = false;
    double value = 0.0;
    double trigX = 0.0;
    double targX = 0.0;
    std::string unit;
    std::string summary;
};

struct AnalysisDirective {
    enum class Kind {
        DC_OP,
        DC_SWEEP,
        AC_SWEEP,
        TRANSIENT,
        NOISE,
        HB,
        PSS,
        PNOISE
    };

    Kind kind = Kind::DC_OP;

    // .DC sourceName start stop step
    std::string dcSourceName;
    double dcStart = 0.0;
    double dcStop  = 0.0;
    double dcStep  = 0.1;

    // .AC DEC|OCT|LIN points fstart fstop
    std::string acScaleType = "DEC";
    int acPoints = 100;
    double acStartFreq = 10.0;
    double acStopFreq  = 100e6;

    // .TRAN tstep tstop [tstart] [tmax] [UIC]
    double tranStep  = 1e-6;
    double tranStop  = 10e-3;
    double tranStart = 0.0;
    double tranMaxDt = 0.0;
    bool useInitialConditions = false; // True when .TRAN specifies UIC

    // .NOISE V(outPos [, outNeg]) inputSource DEC|OCT|LIN points fstart fstop
    NetNode noiseOutPos{0};
    NetNode noiseOutNeg{0};
    std::string noiseInputSource;

    // .HB f0 [nharm]
    double hbFundFreq = 1e9;
    int hbHarmonics   = 7;

    // .PSS f0 [tstab]
    double pssFundFreq = 1e9;
    double pssStabTime = 0.0;

    // .PNOISE V(outPos [, outNeg]) DEC|OCT|LIN points fstart fstop [maxsideband]
    int pnoiseMaxSideband = 5;
};


class Netlist {
private:
    std::vector<std::shared_ptr<Component>> components;
    std::vector<AnalysisDirective> analysisDirectives;
    int numNodes = 0;
    int numExtraRows = 0;
    int totalSize = 0;

    CsrMatrix G;
    std::vector<double> B;
    std::vector<double> stateV;     // Solved state vector v_{n+1}
    std::vector<double> historicV;  // Converged past step state vector v_n
    std::vector<double> midpointV;  // Converged TR midpoint step state vector v_{n+gamma}

    // Adaptive KLU sparse solver cache (activated when totalSize >= 300)
    KluSymbolicContext kluCache;
    bool useKluBackend = false;

    // Live Newton-Raphson convergence diagnostics
    int lastNrIterations = 0;
    double lastResidualNorm = 0.0;

    void analyzeTopology();

    std::map<NetNode, std::string> nodeNameMap;

    double ambientTempCelsius = 27.0; // Standard SPICE nominal temperature (300.15 K)
    
    EmPortBackAnnotation emBackAnnotation;
    StepDirective stepDirective;

    std::vector<MeasureDirective> measureDirectives;
    std::vector<MeasureResult> measureResults;

    // 3D-IC Vertical Die Stacking Maps
    std::map<std::string, int> componentTierMap;   // Maps component name -> Silicon Die Tier (0, 1, 2...)
    std::map<int, double> tierTemperatureCelsius;  // Maps Die Tier -> Solved FVM Junction Temp (C)

    // Pre-partitioned component pointers for zero-allocation OpenMP stamping
    std::vector<BsimCmgFet*> cachedOsdiFets;
    std::vector<Component*> cachedOtherComps;

public:
    Netlist() = default;
    Netlist(const Netlist&) = delete;
    Netlist& operator=(const Netlist&) = delete;
    Netlist(Netlist&&) = delete;
    Netlist& operator=(Netlist&&) = delete;

    void clear() {
        components.clear();
        analysisDirectives.clear();
        numNodes = 0;
        numExtraRows = 0;
        totalSize = 0;
        G = CsrMatrix{};
        B.clear();
        stateV.clear();
        historicV.clear();
        midpointV.clear();
        kluCache = KluSymbolicContext{};
        useKluBackend = false;
        lastNrIterations = 0;
        lastResidualNorm = 0.0;
        nodeNameMap.clear();
        ambientTempCelsius = 27.0;
        emBackAnnotation = EmPortBackAnnotation{};
        stepDirective = StepDirective{};
        measureDirectives.clear();
        measureResults.clear();
        componentTierMap.clear();
        tierTemperatureCelsius.clear();
        cachedOsdiFets.clear();
        cachedOtherComps.clear();
    }

    // --- 3D-IC Multi-Die Stacking & Thermal Coupling Helpers ---
    void setComponentTier(const std::string& compName, int tierIdx) {
        componentTierMap[compName] = std::max(0, tierIdx);
    }

    int getComponentTier(const std::string& compName) const {
        auto it = componentTierMap.find(compName);
        return (it != componentTierMap.end()) ? it->second : 0;
    }

    int getMaxDieTier() const {
        int maxTier = 0;
        for (const auto& kv : componentTierMap) {
            if (kv.second > maxTier) maxTier = kv.second;
        }
        return maxTier;
    }

    void setTierTemperatureCelsius(int tierIdx, double tempC) {
        tierTemperatureCelsius[tierIdx] = tempC;
    }

    double getTierTemperatureCelsius(int tierIdx) const {
        auto it = tierTemperatureCelsius.find(tierIdx);
        return (it != tierTemperatureCelsius.end()) ? it->second : ambientTempCelsius;
    }
    void setTemperatureCelsius(double tempC) {
        ambientTempCelsius = tempC;
    }

    double getTemperatureCelsius() const {
        return ambientTempCelsius;
    }

    double getTemperatureKelvin() const {
        return ambientTempCelsius + 273.15;
    }

    double getThermalVoltage() const {
        constexpr double K_BOLTZMANN = 1.380649e-23;
        constexpr double Q_ELECTRON  = 1.602176634e-19;
        return (K_BOLTZMANN * getTemperatureKelvin()) / Q_ELECTRON;
    }

    // --- Synchronized Multi-Physics Context & Component Lifecycle Helpers ---
    MnaMatrixContext makeMatrixContext(double time = 0.0, double dt = 1e-6, int orderStep = 0) {
        MnaMatrixContext ctx{ G, B };
        ctx.currentIterV       = &stateV;
        ctx.historicStepV      = &historicV;
        ctx.midpointStepV      = &midpointV;
        ctx.time               = time;
        ctx.dt                 = dt;
        ctx.orderStep          = orderStep;
        ctx.ambientTempCelsius = ambientTempCelsius;
        ctx.thermalVoltage     = getThermalVoltage();
        return ctx;
    }

    SimulationContext makeSimulationContext(const std::vector<double>& state,
                                            double dt = 0.0,
                                            int orderStep = 0,
                                            double time = 0.0) const {
        return SimulationContext{
            state,
            dt,
            orderStep,
            time,
            ambientTempCelsius,
            getThermalVoltage()
        };
    }

    void commitComponentHistories(MnaMatrixContext& ctx) {
        for (auto& comp : components) {
            if (comp) {
                ctx.assignedExtraIdx = comp->getAssignedExtraIdx();
                comp->updateHistory(ctx);
            }
        }
    }

    void saveAllComponentCheckpoints() {
        for (auto& comp : components) {
            if (comp) comp->saveCheckpoint();
        }
    }

    void restoreAllComponentCheckpoints() {
        for (auto& comp : components) {
            if (comp) comp->restoreCheckpoint();
        }
    }

    // Type-safe NetNode label registration and lookup
    void setNodeName(NetNode node, const std::string& name) {
        if (!node.isGround()) {
            nodeNameMap[node] = name;
        }
    }

    std::string getNodeName(NetNode node) const {
        if (node.isGround()) return "GND";
        auto it = nodeNameMap.find(node);
        if (it != nodeNameMap.end()) {
            return it->second;
        }
        return "Node_" + std::to_string(node.id);
    }

    // Case-insensitive node lookup ("0", "gnd", "GND", "pd_out", "PD_OUT" all work)
    NetNode findNodeByName(const std::string& name) const {
        std::string upper = name;
        std::transform(upper.begin(), upper.end(), upper.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        if (upper == "0" || upper == "GND") return NetNode{0};

        for (const auto& kv : nodeNameMap) {
            std::string storedUpper = kv.second;
            std::transform(storedUpper.begin(), storedUpper.end(), storedUpper.begin(),
                           [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
            if (storedUpper == upper) {
                return kv.first;
            }
        }
        return NetNode{-1};
    }

    void printComponentNodes() const;
    void printComponentInputOutputNodes() const;

    void addComponent(std::shared_ptr<Component> component);
    void buildSparsityPattern();
    bool runNewtonRaphson(MnaMatrixContext& ctx, int maxIter, double relTol, double absTol);
    double estimateLocalTruncationError(double dt, double gamma, double relTol, double absTol);
    void simulate(const NetlistSimulationOptions& options);

    void addAnalysisDirective(const AnalysisDirective& cmd) {
        analysisDirectives.push_back(cmd);
    }
    const std::vector<AnalysisDirective>& getAnalysisDirectives() const {
        return analysisDirectives;
    }

    // Public Accessor Infrastructure for Solver Bridges
    const std::vector<double>& getCurrentState() const { return stateV; }
    int getTotalSystemSize() const { return totalSize; }
    int getNumNodes() const { return numNodes; }

    int getLastNrIterations() const { return lastNrIterations; }
    double getLastResidualNorm() const { return lastResidualNorm; }

    const CsrMatrix& getGMatrix() const { return G; }
    CsrMatrix& getGMatrix() { return G; }

    // KLU backend accessors for ACCircuit & FreyaLabVisualizer
    bool isUsingKluBackend() const { return useKluBackend; }
    KluSymbolicContext& getKluCache() { return kluCache; }

    // References to vectors for pointer-based context mapping
    std::vector<double>& getStateV() { return stateV; }
    std::vector<double>& getHistoricV() { return historicV; }
    std::vector<double>& getMidpointV() { return midpointV; }
    std::vector<double>& getBVector() { return B; }

    void setEmBackAnnotation(NetNode pos, NetNode neg, const ElectromagneticSimulator* solver, bool enable = true) {
        emBackAnnotation = { enable, pos, neg, solver };
    }
    const EmPortBackAnnotation& getEmBackAnnotation() const { return emBackAnnotation; }

    void setStepDirective(const StepDirective& step) { stepDirective = step; }
    const StepDirective& getStepDirective() const { return stepDirective; }

    void addMeasureDirective(const MeasureDirective& m) { measureDirectives.push_back(m); }
    const std::vector<MeasureDirective>& getMeasureDirectives() const { return measureDirectives; }
    void setMeasureResults(std::vector<MeasureResult> res) { measureResults = std::move(res); }
    const std::vector<MeasureResult>& getMeasureResults() const { return measureResults; }

   
    // Type-Safe Topology Inspection Interfaces (passing MnaIndex for extra rows)
    void inspectComponents(std::function<void(const Component&, MnaIndex extraIdx)> callback) const;

    void inspectComponents(std::function<void(Component&, MnaIndex extraIdx)> callback) {
        for (const auto& comp : components) {
            if (comp) {
                callback(*comp, comp->getAssignedExtraIdx());
            }
        }
    }
};

