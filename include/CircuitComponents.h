// CircuitComponents.h
#pragma once
#include <cmath>
#include <string>
#include <vector>
#include <memory>
#include <utility>
#include <complex>
#include <limits>
#include <algorithm>

struct CsrMatrix; 
struct CsrMatrixComplex;

// Represents a 1-based netlist node (0 = Ground)
struct NetNode {
    int id = 0;
    bool isGround() const { return id <= 0; }
    bool operator==(const NetNode& other) const { return id == other.id; }
    bool operator!=(const NetNode& other) const { return id != other.id; }
    bool operator<(const NetNode& other) const { return id < other.id; }
};

// Represents a 0-based linear solver row/column (-1 = Ground / invalid)
struct MnaIndex {
    int idx = -1;
    bool isValid() const { return idx >= 0; }
    static MnaIndex fromNetNode(NetNode n) { return MnaIndex{ n.id - 1 }; }
    static MnaIndex fromExtraRow(int rawIdx) { return MnaIndex{ rawIdx }; }
    bool operator==(const MnaIndex& other) const { return idx == other.idx; }
    bool operator!=(const MnaIndex& other) const { return idx != other.idx; }
    bool operator<(const MnaIndex& other) const { return idx < other.idx; }
};

// Bounds-checked voltage lookup (converts 1-based NetNode to 0-based MnaIndex safely)
inline double getSafeVoltage(const std::vector<double>& state, NetNode node) {
    if (node.isGround()) return 0.0;
    MnaIndex m = MnaIndex::fromNetNode(node);
    if (!m.isValid() || static_cast<size_t>(m.idx) >= state.size()) return 0.0;
    return state[m.idx];
}

inline double getSafeVoltage(const std::vector<double>* state, NetNode node) {
    if (!state) return 0.0;
    return getSafeVoltage(*state, node);
}

// Bounds-checked RHS vector injection using 0-based MnaIndex
inline void addSafeRhs(std::vector<double>& B, MnaIndex row, double val) {
    if (row.isValid() && static_cast<size_t>(row.idx) < B.size()) {
        B[row.idx] += val;
    }
}

inline void addSafeRhs(std::vector<std::complex<double>>& B_c, MnaIndex row, std::complex<double> val) {
    if (row.isValid() && static_cast<size_t>(row.idx) < B_c.size()) {
        B_c[row.idx] += val;
    }
}

// Bounds-checked RHS vector assignment using 0-based MnaIndex
inline void setSafeRhs(std::vector<double>& B, MnaIndex row, double val) {
    if (row.isValid() && static_cast<size_t>(row.idx) < B.size()) {
        B[row.idx] = val;
    }
}
// Bounds-checked complex RHS vector assignment using 0-based MnaIndex
inline void setSafeRhs(std::vector<std::complex<double>>& B_c, MnaIndex row, std::complex<double> val) {
    if (row.isValid() && static_cast<size_t>(row.idx) < B_c.size()) {
        B_c[row.idx] = val;
    }
}

// Bounds-checked read helper for 0-based extra MNA rows (e.g., branch currents)
inline double getSafeExtraValue(const std::vector<double>& state, MnaIndex row) {
    if (!row.isValid() || static_cast<size_t>(row.idx) >= state.size()) return 0.0;
    return state[row.idx];
}

inline double getSafeExtraValue(const std::vector<double>* state, MnaIndex row) {
    if (!state) return 0.0;
    return getSafeExtraValue(*state, row);
}

enum class SourceType { DC, AC, PULSE, SIN, PWL, EXP, SFFM, AM };


// High-level MNA Primitive Categories
enum class ComponentType { 
    RESISTOR, VOLTAGE_SOURCE, CURRENT_SOURCE, CAPACITOR, INDUCTOR, 
    DIODE, BJT, MOSFET, IGBT, DARLINGTON, FINFET, RIBBONFET, GAA_FET, 
    MOS2_FET, CNTFET, NCFET,
    MRAM_CELL, RERAM_CELL, FEFET_CELL, MEMRISTOR_CELL,
    THYRISTOR_DEVICE, ANALOG_IC, DIGITAL_IC, AC_SOURCE_DEVICE, 
    PROTECTION_DEVICE, ELECTROMECHANICAL, PWM_CONTROLLER,
    VCVS, MUTUAL_INDUCTANCE,
    VCCS,
    BEHAVIORAL_SOURCE,
    TRANSMISSION_LINE,
    VOLTAGE_CONTROLLED_SWITCH,
    IDEAL_TRANSFORMER
};



// Specialized Groupings for physics and behavioral dispatch
enum class ThyristorType { SCR, TRIAC, DIAC };
enum class AnalogIcType { OPAMP, VOLTAGE_REGULATOR, INSTRUMENTATION_AMP, TIMER_555 };
enum class DigitalIcType { LOGIC_GATE, MICROCONTROLLER, MICROPROCESSOR, DSP, FPGA };
enum class AcSourceType { ALTERNATOR, SIGNAL_GENERATOR, CRYSTAL_OSCILLATOR };
enum class ProtectionType { FUSE, CIRCUIT_BREAKER, TVS_DIODE, GDT };
enum class ElectromechanicalType { SWITCH, RELAY, CONNECTOR, TERMINAL_BLOCK };
enum class TransformerType { STEP_UP, STEP_DOWN, ISOLATION, AUTOTRANSFORMER, TOROIDAL };
enum class DiodeApplication { RECTIFIER, SIGNAL, SCHOTTKY, VARACTOR, TUNNEL, PIN };
enum class JfetPolarity { NJFET, PJFET };
enum class GateType { AND, OR, NAND, NOR, XOR, XNOR, NOT };
enum class BatteryChemistry { LEAD_ACID, LITHIUM_ION, NIMH };
enum class SignalShape { SINE, SQUARE, TRIANGLE, SAWTOOTH, HARMONIC_PULSE };

// TR-BDF2 Integrated State Matrix Context (Type-Safe MnaIndex Layer)
struct MnaMatrixContext {
    CsrMatrix& G;
    std::vector<double>& B;
    const std::vector<double>* currentIterV = nullptr;   // v_{k} (Current Newton-Raphson Guess)
    const std::vector<double>* historicStepV = nullptr;  // v_{n} (Converged Solution from Past Step)
    const std::vector<double>* midpointStepV = nullptr;  // v_{n+gamma} (Trapezoidal Midpoint Substep)
    double time = 0.0;
    double dt = 1e-6;
    int orderStep = 0;                        // 0 = Static DC, 1 = TR Midpoint, 2 = BDF2 Step Phase
    MnaIndex assignedExtraIdx{};              // Default invalid (-1)

    // Global SPICE .TEMP registers (Default: 27.0 C = 300.15 K, VT ~ 25.85 mV)
    double ambientTempCelsius = 27.0;
    double thermalVoltage = 0.02586492;

    // True during Armijo line-search trial residual evaluations (suppresses NR history mutation)
    bool isTrialEvaluation = false;
};

struct SimulationContext {
    const std::vector<double>& state;
    double dt = 0.0;
    int orderStep = 0; // 0: DC Operating Point, 1: TR Midpoint, 2: BDF2 Step Phase
    double time = 0.0;

    // Global SPICE TEMP registers (Default: 27.0 C / 300.15 K, VT ~ 25.85 mV)
    double ambientTempCelsius = 27.0;
    double thermalVoltage = 0.02586492;
};

// Base Component Interface
class Component {
protected:
    std::string name;
    ComponentType type;
    std::vector<NetNode> nodes;
    MnaIndex assignedExtraRowIdx{};
    double localJunctionTempC = -1000.0; // < 0 means use global netlist ambient temperature
public:
    void setLocalJunctionTempC(double tempC) { localJunctionTempC = tempC; }
    void clearLocalJunctionTempC() { localJunctionTempC = -1000.0; }
    double getEffectiveTempC(double globalTempC) const {
        return (localJunctionTempC > -273.15) ? localJunctionTempC : globalTempC;
    }
    double getEffectiveThermalVoltage(double globalVt) const {
        if (localJunctionTempC <= -273.15) return globalVt;
        constexpr double kB = 1.380649e-23;
        constexpr double q  = 1.602176634e-19;
        return (kB * (localJunctionTempC + 273.15)) / q;
    }

    Component(const std::string& name, ComponentType type, const std::vector<NetNode>& nodes)
        : name(name), type(type), nodes(nodes) {}

    virtual ~Component() = default;

    std::string getName() const { return name; }
    ComponentType getType() const { return type; }
    const std::vector<NetNode>& getNodes() const { return nodes; }

    // Dynamic Extra MNA Row Topology Tracking
    virtual int getExtraRowRequirement() const { return 0; }
    virtual void allocateRows(int& globalExtraRowCounter) {
        int req = getExtraRowRequirement();
        if (req > 0) {
            assignedExtraRowIdx = MnaIndex::fromExtraRow(globalExtraRowCounter);
            globalExtraRowCounter += req;
        }
    }
    void setAssignedExtraIdx(MnaIndex idx) { assignedExtraRowIdx = idx; }
    MnaIndex getAssignedExtraIdx() const { return assignedExtraRowIdx; }

    // Numerical Solver Pipeline Hooks
    virtual void stamp(MnaMatrixContext& ctx) = 0;
    virtual void updateHistory(const MnaMatrixContext& ctx) {}
    virtual double getNextBreakpoint(double t) const {
        (void)t;
        return std::numeric_limits<double>::infinity();
    }

    virtual void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                                    MnaIndex extraIdx = MnaIndex{}) const = 0;
    virtual double calculateCurrent(const SimulationContext& simCtx,
                                    MnaIndex extraIdx = MnaIndex{}) const = 0;
    virtual double calculateVoltageDrop(const std::vector<double>& state) const = 0;

    // Phasor Domain Small Signal Multi Frequency Stamping Interface
    virtual void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                         double omega, const std::vector<double>& dcState,
                         double ambientTempCelsius = 27.0) {
        (void)A_c; (void)B_c; (void)omega; (void)dcState; (void)ambientTempCelsius;
    }

    // Checkpoint Rollback Pipeline Interfaces
    virtual void resetState() {}
    virtual void saveCheckpoint() {}
    virtual void restoreCheckpoint() {}

    virtual double getValue() const { return 0.0; }
    // Parametric Value Mutation Interface for DC Sweeps and Optimizers
    virtual void setValue(double newValue) { (void)newValue; }
};

class Resistor : public Component {
    double value;
    double tc1 = 0.0; // Linear temperature coefficient (1/K, e.g. 3.9e-3 for Cu interconnects)

public:
    Resistor(const std::string& name, const std::vector<NetNode>& nodes, double r);

    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{}) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c, double omega, const std::vector<double>& dcState, double ambientTempCelsius = 27.0) override;

    void setValue(double newValue) override { value = newValue; }
    double getValue() const override { return value; }
    void setTc1(double coeff) { tc1 = coeff; }
    double getTc1() const { return tc1; }
};

class Diode : public Component {
public:
    double Is = 1e-14;
    double N = 1.0;

private:
    // Small signal frequency domain AC depletion and carrier metrics
    double Cj0 = 2e-12; // Zero bias junction capacitance 2 pF
    double Vj = 0.7;    // Junction potential 0.7 V
    double M = 0.5;     // Grading coefficient 0.5 for abrupt junctions
    double tt = 1e-9;   // Transit time carrier lifetime 1 ns
    double fc = 0.5;    // Forward bias capacitance coefficient symmetry boundary

    // Newton-Raphson pnjlim iteration history
    double lastVd = 0.0;
    double ckLastVd = 0.0;
    bool hasNrHistory = false;
    bool ckHasNrHistory = false;

    // True 2nd-order TR-BDF2 junction charge & displacement current history
    double q_hist_n = 0.0;
    double q_hist_nc = 0.0;
    double icap_hist_n = 0.0;
    double ck_q_hist_n = 0.0;
    double ck_q_hist_nc = 0.0;
    double ck_icap_hist_n = 0.0;

public:
    Diode(const std::string& name, const std::vector<NetNode>& nodes);

    void stamp(MnaMatrixContext& ctx) override;
    void updateHistory(const MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx = MnaIndex{}) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c, double omega, const std::vector<double>& dcState, double ambientTempCelsius = 27.0) override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{}) const override;
    void resetState() override;
    void saveCheckpoint() override;
    void restoreCheckpoint() override;
};

class Capacitor : public Component {
    double capacitance;
    double q_hist_n = 0.0;
    double q_hist_nc = 0.0;
    double q_hist_n_checkpoint = 0.0;
    double q_hist_nc_checkpoint = 0.0;
    double last_dt = 1e-3;

public:
    Capacitor(const std::string& name, const std::vector<NetNode>& nodes, double c);

    void stamp(MnaMatrixContext& ctx) override;
    void updateHistory(const MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{}) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c, double omega, const std::vector<double>& dcState, double ambientTempCelsius = 27.0) override;

    double getValue() const override { return capacitance; }
    void resetState() override;
    void saveCheckpoint() override;
    void restoreCheckpoint() override;
};

class Inductor : public Component {
    double inductance;
    double i_hist_n = 0.0;
    double i_hist_nc = 0.0;
    double i_hist_n_checkpoint = 0.0;
    double i_hist_nc_checkpoint = 0.0;

public:
    Inductor(const std::string& name, const std::vector<NetNode>& nodes, double l);

    int getExtraRowRequirement() const override { return 1; }
    void allocateRows(int& globalExtraRowCounter) override;
    void stamp(MnaMatrixContext& ctx) override;
    void updateHistory(const MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{}) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c, double omega, const std::vector<double>& dcState, double ambientTempCelsius = 27.0) override;

    double getValue() const override { return inductance; }
    void resetState() override;
    void saveCheckpoint() override;
    void restoreCheckpoint() override;
};


// Shared SPICE Nonlinear PN-Junction Depletion Charge & Capacitance Evaluator
// Evaluates Cj(Vj) and Qj(Vj) with C1-continuous forward-bias linearization above fc * pb
inline void evaluateSpiceDepletionCap(double vj,
                                      double cj0,
                                      double pb,
                                      double mj,
                                      double fc,
                                      double& capOut,
                                      double& chargeOut) {
    if (cj0 <= 0.0) {
        capOut = 0.0;
        chargeOut = 0.0;
        return;
    }
    const double safePb = std::max(0.1, pb);
    const double safeFc = std::clamp(fc, 0.05, 0.95);
    const double vCrit  = safeFc * safePb;

    if (vj < vCrit) {
        const double arg  = std::max(1e-6, 1.0 - vj / safePb);
        const double sArg = std::pow(arg, -mj);
        capOut = cj0 * sArg;
        if (std::abs(1.0 - mj) > 1e-6) {
            chargeOut = (cj0 * safePb / (1.0 - mj)) * (1.0 - arg * sArg);
        } else {
            chargeOut = -cj0 * safePb * std::log(arg);
        }
    } else {
        const double f1 = (safePb / (1.0 - mj)) * (1.0 - std::pow(1.0 - safeFc, 1.0 - mj));
        const double f2 = std::pow(1.0 - safeFc, 1.0 + mj);
        const double f3 = 1.0 - safeFc * (1.0 + mj);
        const double dv = vj - vCrit;
        capOut    = (cj0 / f2) * (f3 + mj * (vj / safePb));
        chargeOut = cj0 * f1 + (cj0 / f2) * (f3 * dv + (mj / (2.0 * safePb)) * (vj * vj - vCrit * vCrit));
    }
}

struct MosfetJunctionParams {
    double cjd  = 0.0;  // Zero-bias Drain-Bulk bottom depletion capacitance (F)
    double cjs  = 0.0;  // Zero-bias Source-Bulk bottom depletion capacitance (F)
    double cjsw = 0.0;  // Zero-bias Sidewall depletion capacitance per junction (F)
    double pb   = 0.75; // Bulk junction built-in potential (V)
    double mj   = 0.5;  // Bottom-plate grading coefficient
    double mjsw = 0.33; // Sidewall grading coefficient
    double fc   = 0.5;  // Forward-bias depletion linearization coefficient
};

class Mosfet : public Component {
private:
    bool isNChannel;
    double vt0 = 0.7;
    double beta = 1e-3;
    double lambda = 0.02;

    // Small-signal frequency-domain AC intrinsic and overlap parasitics
    double Cgs0 = 1e-12;   // Zero-bias Gate-Source overlap capacitance (1 pF)
    double Cgd0 = 0.5e-12; // Zero-bias Gate-Drain overlap capacitance (0.5 pF)

    // Nonlinear Drain-Bulk & Source-Bulk depletion capacitance registers (CJD, CJS, CJSW)
    MosfetJunctionParams juncParams{};
    double qbd_hist_n = 0.0, qbd_hist_nc = 0.0, ibd_cap_hist_n = 0.0;
    double qbs_hist_n = 0.0, qbs_hist_nc = 0.0, ibs_cap_hist_n = 0.0;
    double ck_qbd_hist_n = 0.0, ck_qbd_hist_nc = 0.0, ck_ibd_cap_hist_n = 0.0;
    double ck_qbs_hist_n = 0.0, ck_qbs_hist_nc = 0.0, ck_ibs_cap_hist_n = 0.0;

    // True 2nd-order TR-BDF2 gate overlap displacement current history for Stage 1 Trapezoidal
    double igs_hist_n = 0.0;
    double igd_hist_n = 0.0;
    double ck_igs_hist_n = 0.0;
    double ck_igd_hist_n = 0.0;

    bool hasJunctionCaps() const {
        return nodes.size() >= 4 && (juncParams.cjd > 0.0 || juncParams.cjs > 0.0 || juncParams.cjsw > 0.0);
    }

public:
    Mosfet(const std::string& name, const std::vector<NetNode>& nodes, bool nChannel);

    void setJunctionParams(const MosfetJunctionParams& jp) { juncParams = jp; }
    const MosfetJunctionParams& getJunctionParams() const { return juncParams; }

    // Core Numerical Solver Pipeline Hooks
    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx = MnaIndex{}) const override;

    // Multi-Frequency Small-Signal Linearized Phasor Overrides
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c, double omega, const std::vector<double>& dcState, double ambientTempCelsius = 27.0) override;

    // Post-Facto Telemetry Probing and Waveform Trackers
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{}) const override;
    void updateHistory(const MnaMatrixContext& ctx) override;
    void resetState() override;
    void saveCheckpoint() override;
    void restoreCheckpoint() override;
};


class VbicBjtAdvanced : public Component {
private:
    bool isNpn;
    double Is = 1e-16;
    double Nf = 1.0;
    double Nr = 1.0;
    double Ikf = 0.01;

    // Small-signal frequency domain dynamic base charge parasitics
    double Cje0 = 5e-12;       // Zero-bias Base-Emitter capacitance (5 pF)
    double Vje = 0.75;         // Base-Emitter junction potential
    double Me = 0.33;          // Base-Emitter grading coefficient
    double tf = 0.1e-9;        // Forward transit time (100 ps)
    double Cjc0 = 2e-12;       // Zero-bias Base-Collector capacitance (2 pF)
    double Vjc = 0.65;         // Base-Collector junction potential
    double Mc = 0.5;           // Base-Collector grading coefficient
    double tr = 10e-9;         // Reverse transit time (10 ns)

    // Newton-Raphson iteration junction history for SPICE pnjlim
    double lastVbe = 0.0;
    double lastVbc = 0.0;
    double ckLastVbe = 0.0;
    double ckLastVbc = 0.0;
    bool hasNrHistory = false;
    bool ckHasNrHistory = false;

    // True 2nd-order TR-BDF2 junction charge & displacement current history
    double qbe_hist_n = 0.0;
    double qbc_hist_n = 0.0;
    double qbe_hist_nc = 0.0;
    double qbc_hist_nc = 0.0;
    double ibe_cap_hist_n = 0.0;
    double ibc_cap_hist_n = 0.0;

    double ck_qbe_hist_n = 0.0;
    double ck_qbc_hist_n = 0.0;
    double ck_qbe_hist_nc = 0.0;
    double ck_qbc_hist_nc = 0.0;
    double ck_ibe_cap_hist_n = 0.0;
    double ck_ibc_cap_hist_n = 0.0;

    double last_dt = 1e-6;
    double ck_last_dt = 1e-6;
public:
    VbicBjtAdvanced(const std::string& name, const std::vector<NetNode>& nodes, bool npnVariant);

    void resetState() override;
    void saveCheckpoint() override;
    void restoreCheckpoint() override;
    void updateHistory(const MnaMatrixContext& ctx) override;

    // Core Numerical Solver Pipeline Hooks
    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx = MnaIndex{}) const override;

    // Multi-Frequency Small-Signal Linearized Phasor Overrides
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c, double omega, const std::vector<double>& dcState, double ambientTempCelsius = 27.0) override;

    // Post-Facto Telemetry Probing and Waveform Trackers
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateBaseCurrent(const SimulationContext& simCtx) const;
};

class VoltageSource : public Component {
public:
    struct SinParams  { double vo = 0.0, va = 0.0, freq = 1e3, td = 0.0, theta = 0.0, phaseDeg = 0.0; };
    struct ExpParams  { double v1 = 0.0, v2 = 0.0, td1 = 0.0, tau1 = 1e-6, td2 = 1e-6, tau2 = 1e-6; };
    struct SffmParams { double vo = 0.0, va = 0.0, fc = 1e6, mdi = 0.0, fs = 1e3; };
    struct AmParams   { double sa = 0.0, oc = 0.0, fm = 1e3, fc = 1e6, td = 0.0; };

private:
    double value;
    double acMagnitude = 1.0;
    double acPhase = 0.0;

    // Transient PULSE(V1 V2 TD TR TF PW PER) waveform registers
    double pulseV1 = 0.0;
    double pulseV2 = 0.0;
    double pulseTd = 0.0;
    double pulseTr = 1e-12;
    double pulseTf = 1e-12;
    double pulsePw = 10e-6;
    double pulsePer = 20e-6;

    // Transient SIN, EXP, SFFM, AM, and PWL registers
    SinParams sin{};
    ExpParams exp{};
    SffmParams sffm{};
    AmParams am{};
    std::vector<std::pair<double, double>> pwlPoints; // sorted (time, voltage) pairs

public:
    SourceType sourceType = SourceType::DC;
    bool isPulse = false; // Kept for backward compatibility

    VoltageSource(const std::string& name, const std::vector<NetNode>& nodes, double v);

    int getExtraRowRequirement() const override { return 1; }
    void allocateRows(int& globalExtraRowCounter) override;
    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{}) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c, double omega, const std::vector<double>& dcState, double ambientTempCelsius = 27.0) override;

    double evaluateVoltageAtTime(double t, bool isDcOperatingPoint = false) const;
    double getNextBreakpoint(double t) const override;
    double getValue() const override { return value; }
    SourceType getSourceType() const { return isPulse ? SourceType::PULSE : sourceType; }

    void setAcParameters(double mag, double phase);
    double getAcMagnitude() const { return acMagnitude; }
    double getAcPhase() const { return acPhase; }

    // PULSE getters & setter
    double getPulseV1() const { return pulseV1; }
    double getPulseV2() const { return pulseV2; }
    double getPulseTd() const { return pulseTd; }
    double getPulseTr() const { return pulseTr; }
    double getPulseTf() const { return pulseTf; }
    double getPulsePw() const { return pulsePw; }
    double getPulsePer() const { return pulsePer; }

    void setPulseParameters(double v1, double v2, double td, double tr, double tf, double pw, double per) {
        sourceType = SourceType::PULSE;
        isPulse = true;
        pulseV1 = v1;
        pulseV2 = v2;
        pulseTd = td;
        pulseTr = (tr > 1e-15) ? tr : 1e-15;
        pulseTf = (tf > 1e-15) ? tf : 1e-15;
        pulsePw = pw;
        pulsePer = (per > 1e-15) ? per : 1e-15;
    }

    // SIN(VO VA FREQ TD THETA PHASE)
    const SinParams& getSinParameters() const { return sin; }
    void setSineParameters(double vo, double va, double freq, double td = 0.0, double theta = 0.0, double phaseDeg = 0.0) {
        sourceType = SourceType::SIN;
        isPulse = false;
        sin = SinParams{ vo, va, (freq >= 0.0) ? freq : 0.0, (td >= 0.0) ? td : 0.0, theta, phaseDeg };
        if (value == 0.0) {
            value = vo + va * std::sin(phaseDeg * (3.14159265358979323846 / 180.0));
        }
    }

    // EXP(V1 V2 TD1 TAU1 TD2 TAU2)
    const ExpParams& getExpParameters() const { return exp; }
    void setExpParameters(double v1, double v2, double td1 = 0.0, double tau1 = 1e-6, double td2 = 1e-6, double tau2 = 1e-6) {
        sourceType = SourceType::EXP;
        isPulse = false;
        exp = ExpParams{
            v1, v2,
            (td1 >= 0.0) ? td1 : 0.0,
            (tau1 > 1e-15) ? tau1 : 1e-15,
            (td2 >= 0.0) ? td2 : 0.0,
            (tau2 > 1e-15) ? tau2 : 1e-15
        };
    }

    // SFFM(VO VA FC MDI FS)
    const SffmParams& getSffmParameters() const { return sffm; }
    void setSffmParameters(double vo, double va, double fc, double mdi = 0.0, double fs = 0.0) {
        sourceType = SourceType::SFFM;
        isPulse = false;
        sffm = SffmParams{ vo, va, (fc >= 0.0) ? fc : 0.0, mdi, (fs >= 0.0) ? fs : 0.0 };
    }

    // AM(SA OC FM FC TD)
    const AmParams& getAmParameters() const { return am; }
    void setAmParameters(double sa, double oc, double fm, double fc, double td = 0.0) {
        sourceType = SourceType::AM;
        isPulse = false;
        am = AmParams{ sa, oc, (fm >= 0.0) ? fm : 0.0, (fc >= 0.0) ? fc : 0.0, (td >= 0.0) ? td : 0.0 };
    }

    // PWL(t1 v1 t2 v2 ...)
    const std::vector<std::pair<double, double>>& getPwlPoints() const { return pwlPoints; }
    void setPwlPoints(std::vector<std::pair<double, double>> points);

    void setValue(double newValue) override { value = newValue; }
};

class CurrentSource : public Component {
public:
    using SinParams  = VoltageSource::SinParams;
    using ExpParams  = VoltageSource::ExpParams;
    using SffmParams = VoltageSource::SffmParams;
    using AmParams   = VoltageSource::AmParams;

private:
    double value;
    double acMagnitude = 0.0;
    double acPhase = 0.0;

    // Transient PULSE(I1 I2 TD TR TF PW PER) waveform registers
    double pulseI1 = 0.0;
    double pulseI2 = 0.0;
    double pulseTd = 0.0;
    double pulseTr = 1e-12;
    double pulseTf = 1e-12;
    double pulsePw = 10e-6;
    double pulsePer = 20e-6;

    // Transient SIN, EXP, SFFM, AM, and PWL registers
    SinParams sin{};
    ExpParams exp{};
    SffmParams sffm{};
    AmParams am{};
    std::vector<std::pair<double, double>> pwlPoints;

public:
    SourceType sourceType = SourceType::DC;
    bool isPulse = false;

    CurrentSource(const std::string& name, const std::vector<NetNode>& nodes, double i);

    int getExtraRowRequirement() const override { return 0; }
    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                 double omega, const std::vector<double>& dcState,
                 double ambientTempCelsius = 27.0) override;

    double evaluateCurrentAtTime(double t, bool isDcOperatingPoint = false) const;
    double getNextBreakpoint(double t) const override;
    double getValue() const override { return value; }
    SourceType getSourceType() const { return isPulse ? SourceType::PULSE : sourceType; }

    void setAcParameters(double mag, double phase);
    double getAcMagnitude() const { return acMagnitude; }
    double getAcPhase() const { return acPhase; }

    // PULSE getters & setter
    double getPulseI1() const { return pulseI1; }
    double getPulseI2() const { return pulseI2; }
    double getPulseTd() const { return pulseTd; }
    double getPulseTr() const { return pulseTr; }
    double getPulseTf() const { return pulseTf; }
    double getPulsePw() const { return pulsePw; }
    double getPulsePer() const { return pulsePer; }

    void setPulseParameters(double i1, double i2, double td, double tr, double tf, double pw, double per) {
        sourceType = SourceType::PULSE;
        isPulse = true;
        pulseI1 = i1;
        pulseI2 = i2;
        pulseTd = td;
        pulseTr = (tr > 1e-15) ? tr : 1e-15;
        pulseTf = (tf > 1e-15) ? tf : 1e-15;
        pulsePw = pw;
        pulsePer = (per > 1e-15) ? per : 1e-15;
    }

    // SIN(IO VA FREQ TD THETA PHASE)
    const SinParams& getSinParameters() const { return sin; }
    void setSineParameters(double io, double ia, double freq, double td = 0.0, double theta = 0.0, double phaseDeg = 0.0) {
        sourceType = SourceType::SIN;
        isPulse = false;
        sin = SinParams{ io, ia, (freq >= 0.0) ? freq : 0.0, (td >= 0.0) ? td : 0.0, theta, phaseDeg };
        if (value == 0.0) {
            value = io + ia * std::sin(phaseDeg * (3.14159265358979323846 / 180.0));
        }
    }

    // EXP(I1 I2 TD1 TAU1 TD2 TAU2)
    const ExpParams& getExpParameters() const { return exp; }
    void setExpParameters(double i1, double i2, double td1 = 0.0, double tau1 = 1e-6, double td2 = 1e-6, double tau2 = 1e-6) {
        sourceType = SourceType::EXP;
        isPulse = false;
        exp = ExpParams{
            i1, i2,
            (td1 >= 0.0) ? td1 : 0.0,
            (tau1 > 1e-15) ? tau1 : 1e-15,
            (td2 >= 0.0) ? td2 : 0.0,
            (tau2 > 1e-15) ? tau2 : 1e-15
        };
    }

    // SFFM(IO VA FC MDI FS)
    const SffmParams& getSffmParameters() const { return sffm; }
    void setSffmParameters(double io, double ia, double fc, double mdi = 0.0, double fs = 0.0) {
        sourceType = SourceType::SFFM;
        isPulse = false;
        sffm = SffmParams{ io, ia, (fc >= 0.0) ? fc : 0.0, mdi, (fs >= 0.0) ? fs : 0.0 };
    }

    // AM(SA OC FM FC TD)
    const AmParams& getAmParameters() const { return am; }
    void setAmParameters(double sa, double oc, double fm, double fc, double td = 0.0) {
        sourceType = SourceType::AM;
        isPulse = false;
        am = AmParams{ sa, oc, (fm >= 0.0) ? fm : 0.0, (fc >= 0.0) ? fc : 0.0, (td >= 0.0) ? td : 0.0 };
    }

    // PWL(t1 i1 t2 i2 ...)
    const std::vector<std::pair<double, double>>& getPwlPoints() const { return pwlPoints; }
    void setPwlPoints(std::vector<std::pair<double, double>> points);

    void setValue(double newValue) override { value = newValue; }
};


class BehaviorLogicGateComponent : public Component {
private:
    GateType gate;
    double thresholdVoltage;
    double outputHighV;
    double outputLowV;
    double outputResistance;
    NetNode supplyNode{}; // Live VDD supply rail node (invalid/ground = fixed static rails)
    double lastIterVa = std::numeric_limits<double>::quiet_NaN();
    double lastIterVb = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> prevIterInputs;
    double prevIterSupply = std::numeric_limits<double>::quiet_NaN();

public:
    BehaviorLogicGateComponent(
        const std::string& name,
        const std::vector<NetNode>& nodes,
        GateType gateType,
        double vThresh = -1.0,
        double vHigh = -1.0,
        double vLow = 0.0,
        double rOut = 10.0);

    void setSupplyNode(NetNode railNode) { supplyNode = railNode; }
    NetNode getSupplyNode() const { return supplyNode; }

    bool hasAutoLevels() const { return outputHighV < 0.0 || thresholdVoltage < 0.0; }
    void resolveAutoLevels(double supplyV, NetNode railNode = NetNode{}) {
        if (outputHighV < 0.0) outputHighV = supplyV;
        if (thresholdVoltage < 0.0) thresholdVoltage = 0.5 * (outputHighV + outputLowV);
        if (!railNode.isGround()) supplyNode = railNode;
    }

    void resetState() override {
        lastIterVa = std::numeric_limits<double>::quiet_NaN();
        lastIterVb = std::numeric_limits<double>::quiet_NaN();
        prevIterInputs.clear();
        prevIterSupply = std::numeric_limits<double>::quiet_NaN();
    }

    void saveCheckpoint() override {
        prevIterInputs.clear();
        prevIterSupply = std::numeric_limits<double>::quiet_NaN();
    }

    void restoreCheckpoint() override {
        prevIterInputs.clear();
        prevIterSupply = std::numeric_limits<double>::quiet_NaN();
    }

    int getExtraRowRequirement() const override { return 1; }
    void allocateRows(int& globalExtraRowCounter) override;
    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{}) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c, double omega, const std::vector<double>& dcState, double ambientTempCelsius = 27.0) override;

    GateType getGateType() const { return gate; }
};



class MutualInductance : public Component {
private:
    Inductor* ind1 = nullptr;
    Inductor* ind2 = nullptr;
    double couplingK = 0.0;
    double mutualM = 0.0;

    // TR-BDF2 history & checkpoint state for coupled branch currents I_1, I_2
    double prevI1 = 0.0, prevI2 = 0.0;
    double prevDidt1 = 0.0, prevDidt2 = 0.0;
    double midI1 = 0.0, midI2 = 0.0;

    double ckPrevI1 = 0.0, ckPrevI2 = 0.0;
    double ckPrevDidt1 = 0.0, ckPrevDidt2 = 0.0;
    double ckMidI1 = 0.0, ckMidI2 = 0.0;
public:
    MutualInductance(const std::string& name, Inductor* l1, Inductor* l2, double k);

    double getMutualInductance() const noexcept { return mutualM; }
    double getCouplingFactor() const noexcept { return couplingK; }

    void allocateRows(int& globalExtraRowCounter) override { (void)globalExtraRowCounter; } // Reuses L1 & L2 rows
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx = MnaIndex{}) const override;
    void stamp(MnaMatrixContext& ctx) override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c, double omega, const std::vector<double>& dcState, double ambientTempCelsius = 27.0) override;
    void updateHistory(const MnaMatrixContext& ctx) override;
    void resetState() override;
    void saveCheckpoint() override;
    void restoreCheckpoint() override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
};

// Voltage-Controlled Switch (SPICE S-card):
//   Sname N+ N- NC+ NC- [ModelName] [RON=...] [ROFF=...] [VT=...] [VH=...]
class VoltageControlledSwitch : public Component {
private:
    double rOn     = 1.0;   // On-state resistance (Ohm)
    double rOff    = 1e6;   // Off-state resistance (Ohm)
    double vThresh = 0.5;   // Switching threshold voltage VT (V)
    double vHyst   = 0.05;  // Smooth transition half-width VH (V, > 0)

    void evaluateChannel(double vc, double& gOut, double& dgDvcOut) const;

public:
    VoltageControlledSwitch(const std::string& name,
                            const std::vector<NetNode>& nodes,
                            double ron = 1.0,
                            double roff = 1e6,
                            double vt = 0.5,
                            double vh = 0.05);

    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{}) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c, double omega, const std::vector<double>& dcState, double ambientTempCelsius = 27.0) override;

    double getRon() const { return rOn; }
    double getRoff() const { return rOff; }
    double getVt() const { return vThresh; }
    double getVh() const { return vHyst; }
};

// Ideal 4-Terminal Transformer (1:N turns ratio):
//   Primary (P1+, P1-) to Secondary (P2+, P2-): V2 = N * V1, I1 = -N * I2
class IdealTransformer : public Component {
private:
    double turnsRatio = 1.0; // N = V_secondary / V_primary

public:
    IdealTransformer(const std::string& name, const std::vector<NetNode>& nodes, double nRatio = 1.0);

    int getExtraRowRequirement() const override { return 1; }
    void allocateRows(int& globalExtraRowCounter) override;
    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    double calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx = MnaIndex{}) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c, double omega, const std::vector<double>& dcState, double ambientTempCelsius = 27.0) override;

    double getTurnsRatio() const { return turnsRatio; }
    void setValue(double newValue) override { turnsRatio = newValue; }
    double getValue() const override { return turnsRatio; }
};


