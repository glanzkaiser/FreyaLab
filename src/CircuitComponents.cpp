#include "freyalab/CircuitComponents.h"
#include "freyalab/math.h"
#include "freyalab/LogicGates.h"
#include <cmath>
#include <algorithm>
#include <vector>
#include <complex>
#include <iostream>
#include <limits>
#include <array>

constexpr double K_BOLTZMANN    = 1.380649e-23; // J/K (exact SI)
constexpr double Q_ELECTRON     = 1.602176634e-19; // C (exact SI)
constexpr double T_NOMINAL_K    = 300.15; // 27.0 °C
constexpr double V_THERMAL_300K = (K_BOLTZMANN * T_NOMINAL_K) / Q_ELECTRON; // ~0.02586492 V

namespace {
constexpr double PI = 3.14159265358979323846;
}

// ============================================================================
// 1. RESISTOR PRIMITIVE
// ============================================================================

Resistor::Resistor(const std::string& name, const std::vector<NetNode>& nodes, double r)
    : Component(name, ComponentType::RESISTOR, nodes), value(r) {}

void Resistor::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 2) return;

    // 1. Local Electro-Thermal resistance scaling R(T) = R0 * [1 + TC1 * (T - T0)]
    constexpr double T0 = 300.15;
    double T = getEffectiveTempC(ctx.ambientTempCelsius) + 273.15;
    double tempFactor = std::max(0.1, 1.0 + tc1 * (T - T0));
    double rEff = value * tempFactor;

    // 2. Division-by-zero safety clamping factor
    double safe_value = (std::abs(rEff) > 1e-20) ? rEff : 1e-20;
    double g = 1.0 / safe_value;

    // 3. Translate 1-based NetNodes into 0-based MnaIndices (Ground automatically becomes invalid)
    MnaIndex m1 = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex m2 = MnaIndex::fromNetNode(nodes[1]);

    // 4. Inject conductance stencil with compile-time type safety
    if (m1.isValid()) ctx.G.addValue(m1.idx, m1.idx,  g);
    if (m2.isValid()) ctx.G.addValue(m2.idx, m2.idx,  g);

    if (m1.isValid() && m2.isValid()) {
        ctx.G.addValue(m1.idx, m2.idx, -g);
        ctx.G.addValue(m2.idx, m1.idx, -g);
    }
}
void Resistor::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                       double omega, const std::vector<double>& dcState,
                       double ambientTempCelsius) {
    (void)B_c;
    (void)omega;
    (void)dcState;

    if (nodes.size() < 2) return;

    // 1. Local Electro-Thermal resistance scaling R(T) = R0 * [1 + TC1 * (T - T0)]
    constexpr double T0 = 300.15;
    double T = getEffectiveTempC(ambientTempCelsius) + 273.15;
    double tempFactor = std::max(0.1, 1.0 + tc1 * (T - T0));
    double rEff = value * tempFactor;

    // 2. Division-by-zero safety clamping factor
    double safe_value = (std::abs(rEff) > 1e-20) ? rEff : 1e-20;
    double g = 1.0 / safe_value;
    std::complex<double> g_complex(g, 0.0);

    // 3. Translate 1-based NetNodes into 0-based MnaIndices
    MnaIndex m1 = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex m2 = MnaIndex::fromNetNode(nodes[1]);

    // 4. Inject complex admittance stencil
    if (m1.isValid()) A_c.addValue(m1.idx, m1.idx,  g_complex);
    if (m2.isValid()) A_c.addValue(m2.idx, m2.idx,  g_complex);

    if (m1.isValid() && m2.isValid()) {
        A_c.addValue(m1.idx, m2.idx, -g_complex);
        A_c.addValue(m2.idx, m1.idx, -g_complex);
    }
}

void Resistor::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx) const {
    (void)extraIdx;

    if (nodes.size() < 2) return;

    MnaIndex m1 = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex m2 = MnaIndex::fromNetNode(nodes[1]);

    if (m1.isValid()) {
        patterns.push_back({m1, m1});
    }
    if (m2.isValid()) {
        patterns.push_back({m2, m2});
    }
    if (m1.isValid() && m2.isValid()) {
        patterns.push_back({m1, m2});
        patterns.push_back({m2, m1});
    }
}

double Resistor::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 2) return 0.0;
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
}

double Resistor::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    if (simCtx.state.empty()) {
        return 0.0;
    }

    // 1. Primary Path: Direct extraction via MNA assigned extra row index if pre-allocated
    MnaIndex idx = extraIdx.isValid() ? extraIdx : this->assignedExtraRowIdx;
    if (idx.isValid() && static_cast<size_t>(idx.idx) < simCtx.state.size()) {
        return getSafeExtraValue(simCtx.state, idx);
    }

    // 2. Spatial Algebraic Path: Calculate instantaneously via Ohm's Law (I = V_drop / R(T))
    constexpr double T0 = 300.15;
    double T = getEffectiveTempC(simCtx.ambientTempCelsius) + 273.15;
    double tempFactor = std::max(0.1, 1.0 + tc1 * (T - T0));
    double rEff = value * tempFactor;

    double safeValue = (std::abs(rEff) > 1e-20) ? rEff : 1e-20;
    double v_drop = calculateVoltageDrop(simCtx.state);
    return v_drop / safeValue;
}

// ============================================================================
// 2. DIODE MODEL
// ============================================================================
Diode::Diode(const std::string& name, const std::vector<NetNode>& nodes)
    : Component(name, ComponentType::DIODE, nodes) {}

void Diode::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 2) return;

    NetNode n1 = nodes[0]; // Anode
    NetNode n2 = nodes[1]; // Cathode

    // 1. Resolve current iteration voltage drop & previous Newton-Raphson guess for pnjlim
    double vd_true = 0.0;
    if (ctx.currentIterV) {
        vd_true = getSafeVoltage(ctx.currentIterV, n1) - getSafeVoltage(ctx.currentIterV, n2);
    }

    double vold = 0.0;
    if (hasNrHistory) {
        vold = lastVd;
    } else if (ctx.orderStep == 2 && ctx.midpointStepV) {
        vold = getSafeVoltage(ctx.midpointStepV, n1) - getSafeVoltage(ctx.midpointStepV, n2);
    } else if (ctx.historicStepV) {
        vold = getSafeVoltage(ctx.historicStepV, n1) - getSafeVoltage(ctx.historicStepV, n2);
    }

    // 2. Local Electro-Thermal temperature scaling for thermal voltage (kT/q) and saturation current Is(T)
    constexpr double T0 = 300.15;       // Nominal 27°C in Kelvin
    constexpr double EG_SI = 1.11;      // Silicon bandgap energy (eV)
    constexpr double XTI = 3.0;         // Saturation current temperature exponent

    double globalVt = (ctx.thermalVoltage > 1e-6) ? ctx.thermalVoltage : V_THERMAL_300K;
    double vtBase = getEffectiveThermalVoltage(globalVt);
    double T = getEffectiveTempC(ctx.ambientTempCelsius) + 273.15;
    double tempRatio = std::max(T / T0, 0.1);

    double isTemp = Is * std::pow(tempRatio, XTI / N) *
                    std::exp((EG_SI / (N * V_THERMAL_300K)) - (EG_SI / (N * vtBase)));

    double safeIs = std::max(isTemp, 1e-20);
    double vt = N * vtBase;
    double vcrit = vt * std::log(vt / (std::sqrt(2.0) * safeIs));

    // 3. Compute limited voltage drop for exponential overflow safety and save NR history (committed steps only)
    double vd_lim = CircuitMath::pnjlim(vd_true, vold, vt, vcrit);
    if (!ctx.isTrialEvaluation) {
        lastVd = vd_lim;
        hasNrHistory = true;
    }

    // 4. Compute Shockley static conduction equations + gmin shunt consistently at vd_lim
    constexpr double gmin = 1e-12;
    double expTerm = std::exp(std::min(vd_lim / vt, 40.0));
    double id_static = safeIs * (expTerm - 1.0) + gmin * vd_lim;
    double gd_static = (safeIs / vt) * expTerm + gmin;

    double gTotal = gd_static;
    double iTotal = id_static;

    // 5. Dynamic Transient Junction Charge & Displacement Current (TR-BDF2)
    if (ctx.dt > 1e-18 && ctx.orderStep > 0) {
        double safeVj = std::max(Vj, 0.1);
        double safeFc = std::clamp(fc, 0.05, 0.95);
        double fcp = safeFc * safeVj;

        // Depletion charge Q_depl(vd_lim) & depletion capacitance C_depl(vd_lim)
        double qDepl = 0.0;
        double cDepl = 0.0;
        if (vd_lim < fcp) {
            double arg = std::max(1.0 - vd_lim / safeVj, 1e-6);
            cDepl = Cj0 * std::pow(arg, -M);
            if (std::abs(1.0 - M) > 1e-6) {
                qDepl = (Cj0 * safeVj / (1.0 - M)) * (1.0 - std::pow(arg, 1.0 - M));
            } else {
                qDepl = -Cj0 * safeVj * std::log(arg);
            }
        } else {
            double f1 = (safeVj / (1.0 - M)) * (1.0 - std::pow(1.0 - safeFc, 1.0 - M));
            double f2 = std::pow(1.0 - safeFc, 1.0 + M);
            double f3 = 1.0 - safeFc * (1.0 + M);
            double dv = vd_lim - fcp;
            cDepl = (Cj0 / f2) * (f3 + M * (vd_lim / safeVj));
            qDepl = Cj0 * f1 + (Cj0 / f2) * (f3 * dv + (M / (2.0 * safeVj)) * dv * dv);
        }

        // Diffusion charge Q_diff = tt * Id_ideal & diffusion capacitance C_diff = tt * gd_ideal
        double idIdeal = safeIs * (expTerm - 1.0);
        double gdIdeal = (safeIs / vt) * expTerm;
        double qDiff = tt * idIdeal;
        double cDiff = tt * gdIdeal;

        double qTotal = qDepl + qDiff;
        double cTotal = cDepl + cDiff;

        constexpr double gamma = 2.0 - std::sqrt(2); // ~0.585786437626905
        double icap = 0.0;
        double gCap = 0.0;

        if (ctx.orderStep == 1) {
            // Stage 1: Trapezoidal Midpoint Substep [t_n -> t_n + gamma * dt]
            double h1 = gamma * ctx.dt;
            gCap = (2.0 / h1) * cTotal;
            icap = (2.0 / h1) * (qTotal - q_hist_n) - icap_hist_n;
        } else if (ctx.orderStep == 2) {
            // Stage 2: 2nd-Order BDF2 Step [t_n + gamma * dt -> t_{n+1}]
            double a0 = (2.0 - gamma) / ((1.0 - gamma) * ctx.dt);
            double a1 = -1.0 / (gamma * (1.0 - gamma) * ctx.dt);
            double a2 = (1.0 - gamma) / (gamma * ctx.dt);
            gCap = a0 * cTotal;
            icap = a0 * qTotal + a1 * q_hist_nc + a2 * q_hist_n;
        }

        gTotal += gCap;
        iTotal += icap;
    }

    // 6. Formulate Norton equivalent current anchored at vd_lim
    double ieq = iTotal - gTotal * vd_lim;

    // 7. Translate 1-based NetNodes to 0-based MnaIndices (trapping Ground automatically)
    MnaIndex m1 = MnaIndex::fromNetNode(n1);
    MnaIndex m2 = MnaIndex::fromNetNode(n2);

    // 8. Conductance Matrix G Stamping
    if (m1.isValid()) ctx.G.addValue(m1.idx, m1.idx,  gTotal);
    if (m2.isValid()) ctx.G.addValue(m2.idx, m2.idx,  gTotal);
    if (m1.isValid() && m2.isValid()) {
        ctx.G.addValue(m1.idx, m2.idx, -gTotal);
        ctx.G.addValue(m2.idx, m1.idx, -gTotal);
    }

    // 9. Bounds-Checked Source Vector B Stamping
    addSafeRhs(ctx.B, m1, -ieq);
    addSafeRhs(ctx.B, m2,  ieq);
}

void Diode::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                    double omega, const std::vector<double>& dcState,
                    double ambientTempCelsius) {
    (void)B_c;

    if (nodes.size() < 2) return;

    NetNode n1 = nodes[0]; // Anode terminal
    NetNode n2 = nodes[1]; // Cathode terminal

    // 1. Local Electro-Thermal scaling matching Diode::stamp() identically
    constexpr double T0             = 300.15;     // Nominal 27°C in Kelvin
    constexpr double EG_SI          = 1.11;       // Silicon bandgap energy (eV)
    constexpr double XTI            = 3.0;        // Saturation current temperature exponent
    constexpr double kB             = 1.380649e-23;
    constexpr double q              = 1.602176634e-19;

    double globalVt = (kB * (ambientTempCelsius + 273.15)) / q;
    double vtBase   = getEffectiveThermalVoltage(globalVt);
    double T        = getEffectiveTempC(ambientTempCelsius) + 273.15;
    double tempRatio = std::max(T / T0, 0.1);

    double isTemp = Is * std::pow(tempRatio, XTI / N) *
                    std::exp((EG_SI / (N * V_THERMAL_300K)) - (EG_SI / (N * vtBase)));

    double safeIs = std::max(isTemp, 1e-20);
    double vt     = N * vtBase;

    // 2. Extract linearized small-signal conductance at the converged DC Operating Point
    double v_dc    = calculateVoltageDrop(dcState);
    double expTerm = std::exp(std::min(v_dc / vt, 40.0));
    double gdIdeal = (safeIs / vt) * expTerm;

    constexpr double gmin = 1e-12;
    double gd = gdIdeal + gmin;

    // 3. Compute Small-Signal Dynamic Junction Capacitance (C_total = C_diffusion + C_depletion)
    double c_diffusion = tt * gdIdeal;
    double c_depletion = 0.0;

    double safeVj  = std::max(Vj, 0.1);
    double v_break = fc * safeVj;
    if (v_dc < v_break) {
        double base = std::max(1.0 - v_dc / safeVj, 1e-3);
        c_depletion = Cj0 * std::pow(base, -M);
    } else {
        double c_factor = std::pow(1.0 - fc, -M);
        double slope    = (Cj0 * M * std::pow(1.0 - fc, -(M + 1.0))) / safeVj;
        c_depletion     = Cj0 * c_factor + slope * (v_dc - v_break);
    }

    double c_total = std::max(c_diffusion + c_depletion, 1e-20);

    // 4. Transform Admittance into Complex Phasor Representation: Y = gd + j * omega * C_total
    std::complex<double> y_complex(gd, omega * c_total);

    // 5. Translate 1-based NetNodes to 0-based MnaIndices
    MnaIndex m1 = MnaIndex::fromNetNode(n1);
    MnaIndex m2 = MnaIndex::fromNetNode(n2);

    if (m1.isValid()) A_c.addValue(m1.idx, m1.idx,  y_complex);
    if (m2.isValid()) A_c.addValue(m2.idx, m2.idx,  y_complex);

    if (m1.isValid() && m2.isValid()) {
        A_c.addValue(m1.idx, m2.idx, -y_complex);
        A_c.addValue(m2.idx, m1.idx, -y_complex);
    }
}


void Diode::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx) const {
    (void)extraIdx; // Diodes are non-linear 2-terminal devices and do not request extra rows

    if (nodes.size() < 2) return;

    MnaIndex m1 = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex m2 = MnaIndex::fromNetNode(nodes[1]);

    if (m1.isValid()) patterns.push_back({m1, m1});
    if (m2.isValid()) patterns.push_back({m2, m2});

    if (m1.isValid() && m2.isValid()) {
        patterns.push_back({m1, m2});
        patterns.push_back({m2, m1});
    }
}

double Diode::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 2) return 0.0;
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
}

double Diode::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    (void)extraIdx;
    if (simCtx.state.empty() || nodes.size() < 2) {
        return 0.0;
    }

    double vd = calculateVoltageDrop(simCtx.state);

    // 1. Local Electro-Thermal temperature scaling matching Diode::stamp() dynamically
    constexpr double T0             = 300.15;     // Nominal SPICE parameter extraction temp (27°C)
    constexpr double EG_SI          = 1.11;       // Silicon bandgap energy (eV)
    constexpr double XTI            = 3.0;        // Saturation current temperature exponent

    double globalVt  = (simCtx.thermalVoltage > 1e-6) ? simCtx.thermalVoltage : V_THERMAL_300K;
    double vtBase    = getEffectiveThermalVoltage(globalVt);
    double T         = getEffectiveTempC(simCtx.ambientTempCelsius) + 273.15;
    double tempRatio = std::max(T / T0, 0.1);

    double isTemp = Is * std::pow(tempRatio, XTI / N) *
                    std::exp((EG_SI / (N * V_THERMAL_300K)) - (EG_SI / (N * vtBase)));

    double safeIs = std::max(isTemp, 1e-20);
    double vt     = N * vtBase;

    // 2. Core Shockley Equation evaluation with exponent bounding (matches Diode::stamp at convergence)
    double expTerm = std::exp(std::min(vd / vt, 40.0));
    double idIdeal = safeIs * (expTerm - 1.0);

    constexpr double gmin = 1e-12;
    double idTotal = idIdeal + gmin * vd;

    // 3. Include dynamic junction displacement current during transient TR-BDF2 steps
    if (simCtx.dt > 1e-18 && simCtx.orderStep > 0) {
        double safeVj = std::max(Vj, 0.1);
        double safeFc = std::clamp(fc, 0.05, 0.95);
        double fcp    = safeFc * safeVj;

        double qDepl = 0.0;
        if (vd < fcp) {
            double arg = std::max(1.0 - vd / safeVj, 1e-6);
            if (std::abs(1.0 - M) > 1e-6) {
                qDepl = (Cj0 * safeVj / (1.0 - M)) * (1.0 - std::pow(arg, 1.0 - M));
            } else {
                qDepl = -Cj0 * safeVj * std::log(arg);
            }
        } else {
            double f1 = (safeVj / (1.0 - M)) * (1.0 - std::pow(1.0 - safeFc, 1.0 - M));
            double f2 = std::pow(1.0 - safeFc, 1.0 + M);
            double f3 = 1.0 - safeFc * (1.0 + M);
            double dv = vd - fcp;
            qDepl = Cj0 * f1 + (Cj0 / f2) * (f3 * dv + (M / (2.0 * safeVj)) * dv * dv);
        }

        double qTotal = qDepl + (tt * idIdeal);
        constexpr double gamma = 2.0 - std::sqrt(2);

        if (simCtx.orderStep == 1) {
            double h1 = gamma * simCtx.dt;
            idTotal += (2.0 / h1) * (qTotal - q_hist_n) - icap_hist_n;
        } else if (simCtx.orderStep == 2) {
            double a0 = (2.0 - gamma) / ((1.0 - gamma) * simCtx.dt);
            double a1 = -1.0 / (gamma * (1.0 - gamma) * simCtx.dt);
            double a2 = (1.0 - gamma) / (gamma * simCtx.dt);
            idTotal += a0 * qTotal + a1 * q_hist_nc + a2 * q_hist_n;
        }
    }

    return idTotal;
}

void Diode::updateHistory(const MnaMatrixContext& ctx) {
    // Selalu reset riwayat iterasi Newton-Raphson setelah sub-langkah/langkah waktu konvergen
    hasNrHistory = false;

    if (nodes.size() < 2 || !ctx.currentIterV) return;

    // 1. Hitung tegangan sambungan konvergen pada akhir tahap ini
    double vd = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);

    // 2. Penskalaan suhu dinamis agar Q_diff(vd, T) identik dengan stamp()
    constexpr double T0             = 300.15;
    constexpr double EG_SI          = 1.11;
    constexpr double XTI            = 3.0;

    double globalVt  = (ctx.thermalVoltage > 1e-6) ? ctx.thermalVoltage : V_THERMAL_300K;
    double vtBase    = getEffectiveThermalVoltage(globalVt);
    double T         = getEffectiveTempC(ctx.ambientTempCelsius) + 273.15;
    double tempRatio = std::max(T / T0, 0.1);

    double isTemp = Is * std::pow(tempRatio, XTI / N) *
                    std::exp((EG_SI / (N * V_THERMAL_300K)) - (EG_SI / (N * vtBase)));
    double safeIs = std::max(isTemp, 1e-20);
    double vt     = N * vtBase;

    // 3. Evaluasi muatan total sambungan Q_total = Q_depl + Q_diff
    double safeVj = std::max(Vj, 0.1);
    double safeFc = std::clamp(fc, 0.05, 0.95);
    double fcp    = safeFc * safeVj;

    double qDepl = 0.0;
    if (vd < fcp) {
        double arg = std::max(1.0 - vd / safeVj, 1e-6);
        if (std::abs(1.0 - M) > 1e-6) {
            qDepl = (Cj0 * safeVj / (1.0 - M)) * (1.0 - std::pow(arg, 1.0 - M));
        } else {
            qDepl = -Cj0 * safeVj * std::log(arg);
        }
    } else {
        double f1 = (safeVj / (1.0 - M)) * (1.0 - std::pow(1.0 - safeFc, 1.0 - M));
        double f2 = std::pow(1.0 - safeFc, 1.0 + M);
        double f3 = 1.0 - safeFc * (1.0 + M);
        double dv = vd - fcp;
        qDepl = Cj0 * f1 + (Cj0 / f2) * (f3 * dv + (M / (2.0 * safeVj)) * dv * dv);
    }

    double idIdeal = safeIs * (std::exp(std::min(vd / vt, 40.0)) - 1.0);
    double qTotal  = qDepl + (tt * idIdeal);

    // 4. Perbarui register state TR-BDF2 sesuai fase integrasi
    constexpr double gamma = 2.0 - std::sqrt(2);

    if (ctx.orderStep == 0 || ctx.dt <= 1e-18) {
        // Titik kerja DC awal: inisialisasi muatan tunak tanpa arus perpindahan
        q_hist_n    = qTotal;
        q_hist_nc   = qTotal;
        icap_hist_n = 0.0;
    } else if (ctx.orderStep == 1) {
        // Selesai Tahap 1 (TR Midpoint): simpan q_{n+gamma} & arus perpindahan tengah
        double h1   = gamma * ctx.dt;
        double icap = (2.0 / h1) * (qTotal - q_hist_n) - icap_hist_n;
        q_hist_nc   = qTotal;
        icap_hist_n = icap;
    } else if (ctx.orderStep == 2) {
        // Selesai Tahap 2 (BDF2): simpan q_{n+1} sebagai q_n untuk langkah berikutnya
        double a0   = (2.0 - gamma) / ((1.0 - gamma) * ctx.dt);
        double a1   = -1.0 / (gamma * (1.0 - gamma) * ctx.dt);
        double a2   = (1.0 - gamma) / (gamma * ctx.dt);
        double icap = a0 * qTotal + a1 * q_hist_nc + a2 * q_hist_n;

        q_hist_n    = qTotal;
        q_hist_nc   = qTotal;
        icap_hist_n = icap;
    }
}

void Diode::resetState() {
    lastVd = 0.0;
    ckLastVd = 0.0;
    hasNrHistory = false;
    ckHasNrHistory = false;

    q_hist_n = 0.0;
    q_hist_nc = 0.0;
    icap_hist_n = 0.0;
    ck_q_hist_n = 0.0;
    ck_q_hist_nc = 0.0;
    ck_icap_hist_n = 0.0;
}

void Diode::saveCheckpoint() {
    ckLastVd = lastVd;
    ckHasNrHistory = hasNrHistory;

    ck_q_hist_n = q_hist_n;
    ck_q_hist_nc = q_hist_nc;
    ck_icap_hist_n = icap_hist_n;
}

void Diode::restoreCheckpoint() {
    lastVd = ckLastVd;
    hasNrHistory = ckHasNrHistory;

    q_hist_n = ck_q_hist_n;
    q_hist_nc = ck_q_hist_nc;
    icap_hist_n = ck_icap_hist_n;
}

// ============================================================================
// 3. CAPACITOR
// ============================================================================

Capacitor::Capacitor(const std::string& name, const std::vector<NetNode>& nodes, double c)
    : Component(name, ComponentType::CAPACITOR, nodes), capacitance(c) {}
// mathematically correct, good and robust and no structural bugs 
void Capacitor::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 2) return;

    NetNode n1 = nodes[0];
    NetNode n2 = nodes[1];

    MnaIndex m1 = MnaIndex::fromNetNode(n1);
    MnaIndex m2 = MnaIndex::fromNetNode(n2);

    // TR-BDF2 optimal step fractional spacing constant: gamma = 2.0 - sqrt(2.0)
    const double gamma = 2.0 - std::sqrt(2.0);
    double geq = 0.0;
    double ieq = 0.0;

    // 1. DC Operating Point Analysis (Order 0): Capacitors act as open circuits with Gmin shunt
    if (ctx.orderStep == 0 || ctx.dt <= 0.0) {
        constexpr double gmin = 1e-12;
        if (m1.isValid()) ctx.G.addValue(m1.idx, m1.idx,  gmin);
        if (m2.isValid()) ctx.G.addValue(m2.idx, m2.idx,  gmin);
        if (m1.isValid() && m2.isValid()) {
            ctx.G.addValue(m1.idx, m2.idx, -gmin);
            ctx.G.addValue(m2.idx, m1.idx, -gmin);
        }
        return;
    }

    // 2. Transient Integration Companion Model Evaluation with bounds-checked NetNode lookups
    if (ctx.orderStep == 1) {
    	// TR Stage Companion Model: geq = 2C / (gamma * dt)
    	geq = (2.0 * capacitance) / (gamma * ctx.dt);

    	double v_n = 0.0;
    	if (ctx.historicStepV) {
		v_n = getSafeVoltage(ctx.historicStepV, n1) - getSafeVoltage(ctx.historicStepV, n2);
	    }
	// True Trapezoidal Norton companion source: ieq = -geq * v_n - i_n
	// (Here q_hist_n holds the previous step capacitor current i_n)
	ieq = -geq * v_n - q_hist_n;
    } else if (ctx.orderStep == 2) {
        // BDF2 Composite Stage Companion Model: Variable multi-step spacing coefficients
        double c1 = (2.0 - gamma) / (1.0 - gamma);
        double c2 = 1.0 / (gamma * (1.0 - gamma));
        geq = c1 * capacitance / ctx.dt;

        double v_n = 0.0;
        double v_nc = 0.0;
        if (ctx.historicStepV) {
            v_n = getSafeVoltage(ctx.historicStepV, n1) - getSafeVoltage(ctx.historicStepV, n2);
        }
        if (ctx.midpointStepV) {
            v_nc = getSafeVoltage(ctx.midpointStepV, n1) - getSafeVoltage(ctx.midpointStepV, n2);
        }
        // Exact discrete multi-step history integration mapping
        ieq = -capacitance * (c2 * v_nc - (c2 - c1) * v_n) / ctx.dt;
    }

    // 3. Conductance Admittance Matrix Stamps using validated 0-based MnaIndices
    if (m1.isValid()) ctx.G.addValue(m1.idx, m1.idx,  geq);
    if (m2.isValid()) ctx.G.addValue(m2.idx, m2.idx,  geq);

    if (m1.isValid() && m2.isValid()) {
        ctx.G.addValue(m1.idx, m2.idx, -geq);
        ctx.G.addValue(m2.idx, m1.idx, -geq);
    }

    // 4. Bounds-checked RHS injection (current exits positive terminal, enters negative terminal)
    addSafeRhs(ctx.B, m1, -ieq);
    addSafeRhs(ctx.B, m2,  ieq);
}

void Capacitor::updateHistory(const MnaMatrixContext& ctx) {
    if (nodes.size() < 2 || !ctx.currentIterV) return;

    if (ctx.orderStep == 0) {
        // At DC operating point, capacitor current is 0
        q_hist_n = 0.0;
        q_hist_nc = 0.0;
        return;
    }

    const double gamma = 2.0 - std::sqrt(2.0);
    double v_curr = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);

    if (ctx.orderStep == 1) {
        double v_n = ctx.historicStepV
            ? (getSafeVoltage(ctx.historicStepV, nodes[0]) - getSafeVoltage(ctx.historicStepV, nodes[1]))
            : v_curr;
        double geq = (2.0 * capacitance) / (gamma * ctx.dt);
        // i_{n+gamma} = geq * (v_{n+gamma} - v_n) - i_n
        q_hist_nc = geq * (v_curr - v_n) - q_hist_n;
    } else if (ctx.orderStep == 2) {
        double c1 = (2.0 - gamma) / (1.0 - gamma);
        double c2 = 1.0 / (gamma * (1.0 - gamma));
        double v_n = ctx.historicStepV
            ? (getSafeVoltage(ctx.historicStepV, nodes[0]) - getSafeVoltage(ctx.historicStepV, nodes[1]))
            : v_curr;
        double v_nc = ctx.midpointStepV
            ? (getSafeVoltage(ctx.midpointStepV, nodes[0]) - getSafeVoltage(ctx.midpointStepV, nodes[1]))
            : v_curr;
        // i_{n+1} = (C / dt) * (c1 * v_{n+1} - c2 * v_{n+gamma} + (c2 - c1) * v_n)
        q_hist_n = (capacitance / ctx.dt) * (c1 * v_curr - c2 * v_nc + (c2 - c1) * v_n);
    }
}


void Capacitor::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx) const {
    (void)extraIdx; // Passive two-terminal components do not request extra rows
    if (nodes.size() < 2) return;

    MnaIndex m1 = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex m2 = MnaIndex::fromNetNode(nodes[1]);

    if (m1.isValid()) patterns.push_back({m1, m1});
    if (m2.isValid()) patterns.push_back({m2, m2});

    if (m1.isValid() && m2.isValid()) {
        patterns.push_back({m1, m2});
        patterns.push_back({m2, m1});
    }
}

double Capacitor::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 2) return 0.0;
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
}

double Capacitor::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    (void)extraIdx;
    if (simCtx.state.empty() || nodes.size() < 2) {
        return 0.0;
    }

    // During pure static DC Operating Point analysis (Order 0), only the Gmin shunt conducts
    if (simCtx.orderStep == 0 || simCtx.dt <= 0.0) {
        constexpr double gmin = 1e-12;
        return gmin * calculateVoltageDrop(simCtx.state);
    }

    // Extract natively solved branch current if assigned to an MNA extra row
    MnaIndex idx = this->assignedExtraRowIdx;
    if (idx.isValid() && static_cast<size_t>(idx.idx) < simCtx.state.size()) {
        return simCtx.state[idx.idx];
    }

    // Return the exact TR-BDF2 companion current recorded in updateHistory()
    return (simCtx.orderStep == 1) ? q_hist_nc : q_hist_n;
}

void Capacitor::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                        double omega, const std::vector<double>& dcState,
                        double ambientTempCelsius) {
    (void)B_c;
    (void)dcState; // Ideal linear capacitors do not modulate over the DC operating point state
    (void)ambientTempCelsius;

    if (nodes.size() < 2) {
        return;
    }

    // 1. Translate 1-based NetNodes into 0-based MnaIndices (Ground automatically becomes invalid)
    MnaIndex m1 = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex m2 = MnaIndex::fromNetNode(nodes[1]);

    // 2. Compute Admittance Complex Phasor Representation: Y = 0 + j * omega * C
    std::complex<double> j_omega_c(0.0, omega * capacitance);

    // Enforce Gmin shunt baseline at near-DC or zero frequency to prevent singular matrices
    if (std::abs(omega) < 1e-20) {
        constexpr double gmin = 1e-12;
        j_omega_c = std::complex<double>(gmin, 0.0);
    }

    // 3. Inject complex admittance stencil using validated 0-based MnaIndices
    if (m1.isValid()) {
        A_c.addValue(m1.idx, m1.idx,  j_omega_c);
    }
    if (m2.isValid()) {
        A_c.addValue(m2.idx, m2.idx,  j_omega_c);
    }

    if (m1.isValid() && m2.isValid()) {
        A_c.addValue(m1.idx, m2.idx, -j_omega_c);
        A_c.addValue(m2.idx, m1.idx, -j_omega_c);
    }
}

void Capacitor::resetState() {
    q_hist_n = 0.0;
    q_hist_nc = 0.0;
    q_hist_n_checkpoint = 0.0;
    q_hist_nc_checkpoint = 0.0;
    last_dt = 1e-3;
}

void Capacitor::saveCheckpoint() {
    q_hist_n_checkpoint = q_hist_n;
    q_hist_nc_checkpoint = q_hist_nc;
}

void Capacitor::restoreCheckpoint() {
    q_hist_n = q_hist_n_checkpoint;
    q_hist_nc = q_hist_nc_checkpoint;
}


// ============================================================================
// 4. INDUCTOR
// ============================================================================
Inductor::Inductor(const std::string& name, const std::vector<NetNode>& nodes, double l)
    : Component(name, ComponentType::INDUCTOR, nodes), inductance(l) {}

void Inductor::stamp(MnaMatrixContext& ctx) {
    // 1. Structural Layer Guards: Ensure nodes and extra row references are safely allocated
    if (nodes.size() < 2) return;

    MnaIndex idx = ctx.assignedExtraIdx.isValid() ? ctx.assignedExtraIdx : this->assignedExtraRowIdx;
    if (!idx.isValid() || static_cast<size_t>(idx.idx) >= ctx.B.size()) return;

    NetNode n1 = nodes[0]; // Positive terminal
    NetNode n2 = nodes[1]; // Negative terminal

    MnaIndex m1 = MnaIndex::fromNetNode(n1);
    MnaIndex m2 = MnaIndex::fromNetNode(n2);

    // TR-BDF2 optimal step fractional spacing constant: gamma = 2.0 - sqrt(2.0)
    const double gamma = 2.0 - std::sqrt(2.0);

    // 2. Nodal Interconnection Matrix Stamps using validated 0-based MnaIndices
    if (m1.isValid()) {
        ctx.G.addValue(m1.idx, idx.idx,  1.0);
        ctx.G.addValue(idx.idx, m1.idx,  1.0);
    }
    if (m2.isValid()) {
        ctx.G.addValue(m2.idx, idx.idx, -1.0);
        ctx.G.addValue(idx.idx, m2.idx, -1.0);
    }

    // 3. DC Operating Point Analysis (Order 0): Inductors act as pure structural short circuits
    if (ctx.orderStep == 0 || ctx.dt <= 0.0) {
        ctx.G.addValue(idx.idx, idx.idx, 0.0);
        setSafeRhs(ctx.B, idx, 0.0);
        return;
    }

    // 4. Transient Integration Companion Model Evaluation with synchronized signs
    if (ctx.orderStep == 1) {
        // TR Stage Companion Model: Req = 2L / (gamma * dt)
        double req = (2.0 * inductance) / (gamma * ctx.dt);
        ctx.G.addValue(idx.idx, idx.idx, -req);

        // Extract historical voltage drop across terminals via bounds-checked NetNode helper
        double v_past = 0.0;
        if (ctx.historicStepV) {
            v_past = getSafeVoltage(ctx.historicStepV, n1) - getSafeVoltage(ctx.historicStepV, n2);
        }
        // Thévenin RHS injection: B[idx] = -v_n - Req * i_n
        setSafeRhs(ctx.B, idx, -v_past - req * i_hist_n);

    } else if (ctx.orderStep == 2) {
        // BDF2 Composite Stage Companion Model: Multi-step time grid integration coefficients
        double c_factor = (2.0 - gamma) / (1.0 - gamma);
        double c2 = 1.0 / (gamma * (1.0 - gamma));
        double req = c_factor * inductance / ctx.dt;
        ctx.G.addValue(idx.idx, idx.idx, -req);

        // Compute discrete multi-step history current injection tracking framework
        double i_hist_term = (c2 * i_hist_nc - (c2 - c_factor) * i_hist_n);
        // Thévenin RHS injection: B[idx] = - (L / dt) * [c2 * i_{n+gamma} - (c2 - c_factor) * i_n]
        setSafeRhs(ctx.B, idx, -(inductance / ctx.dt) * i_hist_term);
    }
}

void Inductor::updateHistory(const MnaMatrixContext& ctx) {
    MnaIndex idx = ctx.assignedExtraIdx.isValid() ? ctx.assignedExtraIdx : this->assignedExtraRowIdx;
    if (!idx.isValid() || !ctx.currentIterV || static_cast<size_t>(idx.idx) >= ctx.currentIterV->size()) {
        return;
    }

    // Safely sample the solved branch current from the MNA state vector
    double current = getSafeExtraValue(ctx.currentIterV, idx);

    if (ctx.orderStep == 0 || ctx.dt <= 0.0) {
        // Initialize steady-state DC branch current so transient starts smoothly at t = 0+
        i_hist_n = current;
        i_hist_nc = current;
    } else if (ctx.orderStep == 1) {
        // Store intermediate TR stage branch current integration state point (i_{n+gamma})
        i_hist_nc = current;
    } else if (ctx.orderStep == 2) {
        // Commit final full BDF2 time step branch current state point (i_{n+1})
        i_hist_n = current;
    }

}

void Inductor::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx) const {
    if (nodes.size() < 2) return;

    MnaIndex brRow = extraIdx.isValid() ? extraIdx : this->assignedExtraRowIdx;
    if (!brRow.isValid()) return;

    // Self-inductance internal structural matrix grid point allocation
    patterns.push_back({brRow, brRow});

    MnaIndex m1 = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex m2 = MnaIndex::fromNetNode(nodes[1]);

    // Build the static branch coupling pattern maps using validated 0-based MnaIndices
    if (m1.isValid()) {
        patterns.push_back({m1, brRow});
        patterns.push_back({brRow, m1});
    }
    if (m2.isValid()) {
        patterns.push_back({m2, brRow});
        patterns.push_back({brRow, m2});
    }
}

double Inductor::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    MnaIndex targetIdx = extraIdx.isValid() ? extraIdx : this->assignedExtraRowIdx;

    // Direct Optimal Path: Read natively solved branch current variable from MNA solution state
    if (targetIdx.isValid() && static_cast<size_t>(targetIdx.idx) < simCtx.state.size()) {
        return getSafeExtraValue(simCtx.state, targetIdx);
    }

    // Algebraic Fallback: Used when probing parameters outside the synchronized solver loop context
    if (simCtx.state.empty()) {
        return 0.0;
    }
    if (simCtx.orderStep == 0 || simCtx.dt <= 0.0) {
        return i_hist_n;
    }

    double safeInductance = (std::abs(inductance) > 1e-24) ? inductance : 1e-24;
    const double gamma = 2.0 - std::sqrt(2.0);
    double v_now = calculateVoltageDrop(simCtx.state);

    if (simCtx.orderStep == 1) { // TR Companion Fallback Equation
        return i_hist_n + (v_now * (gamma * simCtx.dt) / (2.0 * safeInductance));
    } else if (simCtx.orderStep == 2) { // BDF2 Companion Fallback Equation
        double c_factor = (2.0 - gamma) / (1.0 - gamma);
        double c2 = 1.0 / (gamma * (1.0 - gamma));
        double ieq = (c2 * i_hist_nc - (c2 - c_factor) * i_hist_n);
        return ieq + (v_now * simCtx.dt / (c_factor * safeInductance));
    }
    return 0.0;
}

double Inductor::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 2) return 0.0;
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
}

void Inductor::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                       double omega, const std::vector<double>& dcState,
                       double ambientTempCelsius) {
    (void)B_c;
    (void)dcState; // Linear ideal inductors do not modulate over the DC operating point state
    (void)ambientTempCelsius;

    // 1. Structural Layer Guards: Ensure nodes and extra row references are safely allocated
    if (nodes.size() < 2) return;

    MnaIndex idx = getAssignedExtraIdx(); // 0-based branch current MnaIndex
    if (!idx.isValid()) return;

    MnaIndex m1 = MnaIndex::fromNetNode(nodes[0]); // Positive terminal
    MnaIndex m2 = MnaIndex::fromNetNode(nodes[1]); // Negative terminal

    // 2. Compute Complex Impedance of the Inductor: Z = 0 + j * omega * L
    std::complex<double> j_omega_l(0.0, omega * inductance);

    // Enforce numerical stability baseline series resistance at near-DC or zero frequency
    if (std::abs(omega) < 1e-20) {
        constexpr double rmin = 1e-12;
        j_omega_l = std::complex<double>(rmin, 0.0);
    }

    // 3. Inject branch-current coupling entries using validated 0-based MnaIndices
    if (m1.isValid()) {
        A_c.addValue(m1.idx,  idx.idx,  1.0);
        A_c.addValue(idx.idx, m1.idx,   1.0);
    }
    if (m2.isValid()) {
        A_c.addValue(m2.idx,  idx.idx, -1.0);
        A_c.addValue(idx.idx, m2.idx,  -1.0);
    }

    // Branch constitutive equation: V_{m1} - V_{m2} - (j * omega * L) * I_branch = 0
    A_c.addValue(idx.idx, idx.idx, -j_omega_l);
}

void Inductor::allocateRows(int& globalExtraRowCounter) {
    Component::allocateRows(globalExtraRowCounter);
}

void Inductor::resetState() {
    i_hist_n = 0.0;
    i_hist_nc = 0.0;
    i_hist_n_checkpoint = 0.0;
    i_hist_nc_checkpoint = 0.0;
}

void Inductor::saveCheckpoint() {
    i_hist_n_checkpoint = i_hist_n;
    i_hist_nc_checkpoint = i_hist_nc;
}

void Inductor::restoreCheckpoint() {
    i_hist_n = i_hist_n_checkpoint;
    i_hist_nc = i_hist_nc_checkpoint;
}


// ============================================================================
// 5. MOSFET
// ============================================================================
Mosfet::Mosfet(const std::string& name, const std::vector<NetNode>& nodes, bool nChannel)
    : Component(name, ComponentType::MOSFET, nodes), isNChannel(nChannel) {}

void Mosfet::stamp(MnaMatrixContext& ctx) {
    // 1. Structural Layer Guard: Ensure all 3 multi-terminal pins are present
    if (nodes.size() < 3) return;

    const NetNode nD_phys = nodes[0]; // Physical Drain NetNode
    const NetNode nG_phys = nodes[1]; // Physical Gate NetNode
    const NetNode nS_phys = nodes[2]; // Physical Source NetNode

    NetNode nD_working = nD_phys;
    NetNode nG_working = nG_phys;
    NetNode nS_working = nS_phys;

    // 2. Safely sample contemporary absolute node voltages via bounds-checked NetNode helper
    double vD = 0.0;
    double vG = 0.0;
    double vS = 0.0;

    if (ctx.currentIterV) {
        vD = getSafeVoltage(ctx.currentIterV, nD_phys);
        vG = getSafeVoltage(ctx.currentIterV, nG_phys);
        vS = getSafeVoltage(ctx.currentIterV, nS_phys);
    }

    // 3. Polarity Normalization (+1 for NMOS, -1 for PMOS)
    const double pol = isNChannel ? 1.0 : -1.0;
    vD *= pol;
    vG *= pol;
    vS *= pol;

    // 4. Temperature scaling for mobility beta(T) and threshold voltage vt0(T)
    constexpr double T0  = 300.15;      // Nominal 27°C in Kelvin
    constexpr double TCV = -1.5e-3;     // Threshold temperature coefficient (-1.5 mV/K)
    constexpr double BEX = -1.5;        // Mobility temperature exponent

    double T = getEffectiveTempC(ctx.ambientTempCelsius) + 273.15;
    double tempRatio = std::max(T / T0, 0.1);
    double betaTemp  = beta * std::pow(tempRatio, BEX);
    double vt0Temp   = std::max(0.05, vt0 + TCV * (T - T0));

    // 5. Handle Bidirectional Operating Modes (Symmetric Drain-Source Swapping)
    double vds = vD - vS;
    if (vds < 0.0) {
        std::swap(nD_working, nS_working);
        std::swap(vD, vS);
        vds = -vds;
    }

    // Compute gate overdrive voltage in the normalized working frame
    double vgs = vG - vS;
    double vov = vgs - vt0Temp;

    constexpr double gmin = 1e-12; // Minimum floor conductance for matrix conditioning
    double ids = 0.0;
    double gm  = 0.0;
    double gds = 0.0;

    // 6. Piecewise Evaluation of the Shichman-Hodges Square-Law Model
    if (vov > 0.0) {
        double lambdaTerm = 1.0 + lambda * vds;
        if (vds < vov) {
            // Linear / Triode Operating Region
            ids = betaTemp * (vov * vds - 0.5 * vds * vds) * lambdaTerm;
            gm  = betaTemp * vds * lambdaTerm;
            gds = betaTemp * (vov - vds) * lambdaTerm + betaTemp * (vov * vds - 0.5 * vds * vds) * lambda;
        } else {
            // Saturation / Active Pinch-Off Operating Region
            ids = 0.5 * betaTemp * vov * vov * lambdaTerm;
            gm  = betaTemp * vov * lambdaTerm;
            gds = 0.5 * betaTemp * vov * vov * lambda;
        }
    }

    // Add physical gmin drain-source leakage shunt consistently so gds == d(ids)/d(vds)
    ids += gmin * vds;
    gds += gmin;

    // Norton equivalent compensation current converted back to physical terminal polarity
    double ieq = pol * (ids - gm * vgs - gds * vds);

    // 7. Translate working NetNodes into 0-based MnaIndices for channel conduction
    MnaIndex mD = MnaIndex::fromNetNode(nD_working);
    MnaIndex mG = MnaIndex::fromNetNode(nG_working);
    MnaIndex mS = MnaIndex::fromNetNode(nS_working);

    // 8. Multi-Terminal Jacobian Conductance & Bounds-Checked RHS Injection
    if (mD.isValid()) {
        ctx.G.addValue(mD.idx, mD.idx,  gds);
        if (mG.isValid()) ctx.G.addValue(mD.idx, mG.idx,  gm);
        if (mS.isValid()) ctx.G.addValue(mD.idx, mS.idx, -(gm + gds));
        addSafeRhs(ctx.B, mD, -ieq); // Current leaving working Drain
    }

    if (mS.isValid()) {
        ctx.G.addValue(mS.idx, mS.idx,  (gm + gds));
        if (mD.isValid()) ctx.G.addValue(mS.idx, mD.idx, -gds);
        if (mG.isValid()) ctx.G.addValue(mS.idx, mG.idx, -gm);
        addSafeRhs(ctx.B, mS, ieq);   // Current entering working Source
    }

    // 9. Transient Gate Overlap Capacitances (Cgs0, Cgd0) via TR-BDF2 on physical terminals
    if (ctx.dt > 1e-18 && ctx.orderStep > 0) {
        const double gamma = 2.0 - std::sqrt(2.0);
        MnaIndex pD = MnaIndex::fromNetNode(nD_phys);
        MnaIndex pG = MnaIndex::fromNetNode(nG_phys);
        MnaIndex pS = MnaIndex::fromNetNode(nS_phys);

        // 9a. Gate-Source Overlap Capacitance (Cgs0)
        if (Cgs0 > 0.0) {
            double geq_gs = 0.0;
            double ieq_gs = 0.0;

            if (ctx.orderStep == 1) {
                geq_gs = (2.0 * Cgs0) / (gamma * ctx.dt);
                double vgs_n = ctx.historicStepV
                    ? (getSafeVoltage(ctx.historicStepV, nG_phys) - getSafeVoltage(ctx.historicStepV, nS_phys))
                    : 0.0;
                ieq_gs = -geq_gs * vgs_n - igs_hist_n;
            } else if (ctx.orderStep == 2) {
                double c1 = (2.0 - gamma) / (1.0 - gamma);
                double c2 = 1.0 / (gamma * (1.0 - gamma));
                geq_gs = c1 * Cgs0 / ctx.dt;
                double vgs_n = ctx.historicStepV
                    ? (getSafeVoltage(ctx.historicStepV, nG_phys) - getSafeVoltage(ctx.historicStepV, nS_phys))
                    : 0.0;
                double vgs_nc = ctx.midpointStepV
                    ? (getSafeVoltage(ctx.midpointStepV, nG_phys) - getSafeVoltage(ctx.midpointStepV, nS_phys))
                    : 0.0;
                ieq_gs = -Cgs0 * (c2 * vgs_nc - (c2 - c1) * vgs_n) / ctx.dt;
            }

            if (pG.isValid()) ctx.G.addValue(pG.idx, pG.idx,  geq_gs);
            if (pS.isValid()) ctx.G.addValue(pS.idx, pS.idx,  geq_gs);
            if (pG.isValid() && pS.isValid()) {
                ctx.G.addValue(pG.idx, pS.idx, -geq_gs);
                ctx.G.addValue(pS.idx, pG.idx, -geq_gs);
            }
            addSafeRhs(ctx.B, pG, -ieq_gs);
            addSafeRhs(ctx.B, pS,  ieq_gs);
        }

        // 9b. Gate-Drain Overlap Capacitance (Cgd0)
        if (Cgd0 > 0.0) {
            double geq_gd = 0.0;
            double ieq_gd = 0.0;

            if (ctx.orderStep == 1) {
                geq_gd = (2.0 * Cgd0) / (gamma * ctx.dt);
                double vgd_n = ctx.historicStepV
                    ? (getSafeVoltage(ctx.historicStepV, nG_phys) - getSafeVoltage(ctx.historicStepV, nD_phys))
                    : 0.0;
                ieq_gd = -geq_gd * vgd_n - igd_hist_n;
            } else if (ctx.orderStep == 2) {
                double c1 = (2.0 - gamma) / (1.0 - gamma);
                double c2 = 1.0 / (gamma * (1.0 - gamma));
                geq_gd = c1 * Cgd0 / ctx.dt;
                double vgd_n = ctx.historicStepV
                    ? (getSafeVoltage(ctx.historicStepV, nG_phys) - getSafeVoltage(ctx.historicStepV, nD_phys))
                    : 0.0;
                double vgd_nc = ctx.midpointStepV
                    ? (getSafeVoltage(ctx.midpointStepV, nG_phys) - getSafeVoltage(ctx.midpointStepV, nD_phys))
                    : 0.0;
                ieq_gd = -Cgd0 * (c2 * vgd_nc - (c2 - c1) * vgd_n) / ctx.dt;
            }

            if (pG.isValid()) ctx.G.addValue(pG.idx, pG.idx,  geq_gd);
            if (pD.isValid()) ctx.G.addValue(pD.idx, pD.idx,  geq_gd);
            if (pG.isValid() && pD.isValid()) {
                ctx.G.addValue(pG.idx, pD.idx, -geq_gd);
                ctx.G.addValue(pD.idx, pG.idx, -geq_gd);
            }
            addSafeRhs(ctx.B, pG, -ieq_gd);
            addSafeRhs(ctx.B, pD,  ieq_gd);
        }

        // 9c. Nonlinear Bulk Junction Depletion Capacitances (CJD, CJS, CJSW)
        if (hasJunctionCaps()) {
            const NetNode nB_phys = nodes[3];
            MnaIndex pB = MnaIndex::fromNetNode(nB_phys);

            auto stampNonlinearJunction = [&](NetNode nTerm, MnaIndex pTerm,
                                              double cBottom, double cSidewall,
                                              double qHistN, double qHistNc, double iCapHistN) {
                if ((cBottom <= 0.0 && cSidewall <= 0.0) || (!pTerm.isValid() && !pB.isValid())) return;

                // Reverse-biased when vJunc = pol * (V_B - V_Term) < 0
                double vTerm = getSafeVoltage(ctx.currentIterV, nTerm);
                double vBulk = getSafeVoltage(ctx.currentIterV, nB_phys);
                double vJunc = pol * (vBulk - vTerm);

                double cBot = 0.0, qBot = 0.0, cSw = 0.0, qSw = 0.0;
                evaluateSpiceDepletionCap(vJunc, cBottom,   juncParams.pb, juncParams.mj,   juncParams.fc, cBot, qBot);
                evaluateSpiceDepletionCap(vJunc, cSidewall, juncParams.pb, juncParams.mjsw, juncParams.fc, cSw,  qSw);

                double cTot = cBot + cSw;
                double qTot = qBot + qSw;

                double alpha = 0.0;
                double iCap  = 0.0;
                if (ctx.orderStep == 1) {
                    alpha = 2.0 / (gamma * ctx.dt);
                    iCap  = alpha * (qTot - qHistN) - iCapHistN;
                } else if (ctx.orderStep == 2) {
                    double c1   = (2.0 - gamma) / (1.0 - gamma);
                    double w_nc = 1.0 / (gamma * (2.0 - gamma));
                    double w_n  = ((1.0 - gamma) * (1.0 - gamma)) / (gamma * (2.0 - gamma));
                    alpha = c1 / ctx.dt;
                    iCap  = alpha * (qTot - w_nc * qHistNc + w_n * qHistN);
                }

                double geq = alpha * cTot;
                // Linearized current from Bulk to Term: I_B->Term = pol * (iCap - geq * vJunc)
                double ieq = pol * iCap - geq * (vBulk - vTerm);

                if (pB.isValid())    ctx.G.addValue(pB.idx,    pB.idx,     geq);
                if (pTerm.isValid()) ctx.G.addValue(pTerm.idx, pTerm.idx,  geq);
                if (pB.isValid() && pTerm.isValid()) {
                    ctx.G.addValue(pB.idx,    pTerm.idx, -geq);
                    ctx.G.addValue(pTerm.idx, pB.idx,    -geq);
                }
                addSafeRhs(ctx.B, pB,    -ieq);
                addSafeRhs(ctx.B, pTerm,  ieq);
            };

            stampNonlinearJunction(nD_phys, pD, juncParams.cjd, juncParams.cjsw, qbd_hist_n, qbd_hist_nc, ibd_cap_hist_n);
            stampNonlinearJunction(nS_phys, pS, juncParams.cjs, juncParams.cjsw, qbs_hist_n, qbs_hist_nc, ibs_cap_hist_n);
        }
    }
}

void Mosfet::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                     double omega, const std::vector<double>& dcState,
                     double ambientTempCelsius) {
    (void)B_c; // Nonlinear devices do not load independent phasor source inputs

    // 1. Structural Layer Guard: Ensure the device contains all 3 hardware terminals
    if (nodes.size() < 3) return;

    const NetNode nD_phys = nodes[0];
    const NetNode nG_phys = nodes[1];
    const NetNode nS_phys = nodes[2];

    // 2. Safely resolve absolute node potentials from DC operating point via NetNode helper
    double vD_val = getSafeVoltage(dcState, nD_phys);
    double vG_val = getSafeVoltage(dcState, nG_phys);
    double vS_val = getSafeVoltage(dcState, nS_phys);

    // 3. Polarity normalization (+1 for NMOS, -1 for PMOS) & channel inversion check
    const double pol = isNChannel ? 1.0 : -1.0;
    double vD = pol * vD_val;
    double vG = pol * vG_val;
    double vS = pol * vS_val;

    bool is_swapped = false;
    double vds_internal = vD - vS;
    if (vds_internal < 0.0) {
        std::swap(vD, vS);
        vds_internal = -vds_internal;
        is_swapped = true;
    }
    double vgs_internal = vG - vS;

    // 4. Local Electro-Thermal scaling matching Mosfet::stamp() identically
    constexpr double T0  = 300.15;      // Nominal 27°C in Kelvin
    constexpr double TCV = -1.5e-3;     // Threshold temperature coefficient (-1.5 mV/K)
    constexpr double BEX = -1.5;        // Mobility temperature exponent

    double T = getEffectiveTempC(ambientTempCelsius) + 273.15;
    double tempRatio = std::max(T / T0, 0.1);
    double betaTemp  = beta * std::pow(tempRatio, BEX);
    double vt0Temp   = std::max(0.05, vt0 + TCV * (T - T0));

    // 5. Compute linearized small-signal parameters matching the exact baseline of stamp()
    constexpr double gmin = 1e-12;
    double vov = vgs_internal - vt0Temp;
    double gm  = 0.0;
    double gds = 0.0;

    if (vov > 0.0) {
        double lambdaTerm = 1.0 + lambda * vds_internal;
        if (vds_internal < vov) { // Linear / Triode Operating Region
            gm  = betaTemp * vds_internal * lambdaTerm;
            gds = betaTemp * (vov - vds_internal) * lambdaTerm + betaTemp * (vov * vds_internal - 0.5 * vds_internal * vds_internal) * lambda;
        } else { // Saturation / Active Pinch-Off Operating Region
            gm  = betaTemp * vov * lambdaTerm;
            gds = 0.5 * betaTemp * vov * vov * lambda;
        }
    }
    gds += gmin;

    // 6. Compute Small-Signal Parasitic Overlap Admittance Components
    std::complex<double> y_gs(0.0, omega * Cgs0);
    std::complex<double> y_gd(0.0, omega * Cgd0);

    // If channel inversion occurs, parasitic overlap capacitors switch orientations geometrically
    if (is_swapped) {
        std::swap(y_gs, y_gd);
    }

    // Determine effective NetNode mapping tags for proper geometric KCL routing
    NetNode nD_eff = is_swapped ? nS_phys : nD_phys;
    NetNode nS_eff = is_swapped ? nD_phys : nS_phys;

    // 7. Translate effective NetNodes into 0-based MnaIndices (trapping Ground automatically)
    MnaIndex mD_eff  = MnaIndex::fromNetNode(nD_eff);
    MnaIndex mG_phys = MnaIndex::fromNetNode(nG_phys);
    MnaIndex mS_eff  = MnaIndex::fromNetNode(nS_eff);

    // 8. Inject Complex Nodal Admittance Stencils using validated 0-based MnaIndices
    if (mD_eff.isValid()) {
        A_c.addValue(mD_eff.idx, mD_eff.idx, std::complex<double>(gds, 0.0) + y_gd);
        if (mG_phys.isValid()) A_c.addValue(mD_eff.idx, mG_phys.idx, std::complex<double>(gm, 0.0) - y_gd);
        if (mS_eff.isValid())  A_c.addValue(mD_eff.idx, mS_eff.idx,  std::complex<double>(-(gm + gds), 0.0));
    }

    if (mG_phys.isValid()) {
        A_c.addValue(mG_phys.idx, mG_phys.idx, y_gs + y_gd);
        if (mD_eff.isValid())  A_c.addValue(mG_phys.idx, mD_eff.idx,  -y_gd);
        if (mS_eff.isValid())  A_c.addValue(mG_phys.idx, mS_eff.idx,  -y_gs);
    }

    if (mS_eff.isValid()) {
        A_c.addValue(mS_eff.idx, mS_eff.idx, std::complex<double>(gm + gds, 0.0) + y_gs);
        if (mD_eff.isValid())  A_c.addValue(mS_eff.idx, mD_eff.idx,  std::complex<double>(-gds, 0.0));
        if (mG_phys.isValid()) A_c.addValue(mS_eff.idx, mG_phys.idx, std::complex<double>(-gm, 0.0) - y_gs);
    }

    // 9. Small-Signal Nonlinear Bulk Depletion Capacitances (CJD, CJS, CJSW)
    if (hasJunctionCaps()) {
        const NetNode nB_phys = nodes[3];
        MnaIndex pD = MnaIndex::fromNetNode(nD_phys);
        MnaIndex pS = MnaIndex::fromNetNode(nS_phys);
        MnaIndex pB = MnaIndex::fromNetNode(nB_phys);

        double vB_val = getSafeVoltage(dcState, nB_phys);
        double vbd = pol * (vB_val - vD_val);
        double vbs = pol * (vB_val - vS_val);

        double cBdBot = 0.0, qDummy = 0.0, cBdSw = 0.0;
        evaluateSpiceDepletionCap(vbd, juncParams.cjd,  juncParams.pb, juncParams.mj,   juncParams.fc, cBdBot, qDummy);
        evaluateSpiceDepletionCap(vbd, juncParams.cjsw, juncParams.pb, juncParams.mjsw, juncParams.fc, cBdSw,  qDummy);

        double cBsBot = 0.0, cBsSw = 0.0;
        evaluateSpiceDepletionCap(vbs, juncParams.cjs,  juncParams.pb, juncParams.mj,   juncParams.fc, cBsBot, qDummy);
        evaluateSpiceDepletionCap(vbs, juncParams.cjsw, juncParams.pb, juncParams.mjsw, juncParams.fc, cBsSw,  qDummy);

        std::complex<double> y_bd(0.0, omega * (cBdBot + cBdSw));
        std::complex<double> y_bs(0.0, omega * (cBsBot + cBsSw));

        if (pB.isValid()) A_c.addValue(pB.idx, pB.idx, y_bd + y_bs);
        if (pD.isValid()) A_c.addValue(pD.idx, pD.idx, y_bd);
        if (pS.isValid()) A_c.addValue(pS.idx, pS.idx, y_bs);
        if (pB.isValid() && pD.isValid()) {
            A_c.addValue(pB.idx, pD.idx, -y_bd);
            A_c.addValue(pD.idx, pB.idx, -y_bd);
        }
        if (pB.isValid() && pS.isValid()) {
            A_c.addValue(pB.idx, pS.idx, -y_bs);
            A_c.addValue(pS.idx, pB.idx, -y_bs);
        }
    }
}


double Mosfet::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    (void)extraIdx;
    if (simCtx.state.empty() || nodes.size() < 3) {
        return 0.0;
    }

    // 1. Safe extraction of raw absolute node potentials via NetNode helper
    double vD = getSafeVoltage(simCtx.state, nodes[0]);
    double vG = getSafeVoltage(simCtx.state, nodes[1]);
    double vS = getSafeVoltage(simCtx.state, nodes[2]);

    // 2. Polarity normalization (+1 for NMOS, -1 for PMOS)
    const double pol = isNChannel ? 1.0 : -1.0;
    vD *= pol;
    vG *= pol;
    vS *= pol;

    // 3. Local Electro-Thermal scaling matching Mosfet::stamp() dynamically
    constexpr double T0  = 300.15;      // Nominal 27°C in Kelvin
    constexpr double TCV = -1.5e-3;     // Threshold temperature coefficient (-1.5 mV/K)
    constexpr double BEX = -1.5;        // Mobility temperature exponent

    double T = getEffectiveTempC(simCtx.ambientTempCelsius) + 273.15;
    double tempRatio = std::max(T / T0, 0.1);
    double betaTemp  = beta * std::pow(tempRatio, BEX);
    double vt0Temp   = std::max(0.05, vt0 + TCV * (T - T0));

    bool reversedCurrent = !isNChannel;

    // 4. Handle symmetric bidirectional drain-source swapping
    if ((vD - vS) < 0.0) {
        std::swap(vD, vS);
        reversedCurrent = !reversedCurrent;
    }
    // 5. Compute localized Shichman-Hodges operating parameters using temperature-scaled vt0Temp & betaTemp
    double vgs = vG - vS;
    double vds = vD - vS;
    double vov = vgs - vt0Temp;

    constexpr double gmin = 1e-12;
    double ids = gmin * vds;

    if (vov > 0.0) {
        double lambdaTerm = 1.0 + lambda * vds;
        if (vds < vov) {
            ids += betaTemp * (vov * vds - 0.5 * vds * vds) * lambdaTerm;
        } else {
            ids += 0.5 * betaTemp * vov * vov * lambdaTerm;
        }
    }

    return reversedCurrent ? -ids : ids;

}

double Mosfet::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 3) return 0.0;
    // Vds = V_drain - V_source -> nodes[0] - nodes[2]
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[2]);
}

void Mosfet::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx) const {
    (void)extraIdx; // MOSFETs are non-linear three-terminal devices and do not request extra rows

    // Structural Netlist Validation Guard: Ensure the parser has populated all 3 mandatory terminals
    if (nodes.size() < 3) {
        return;
    }

    // Loop through the 3x3 internal device connectivity matrix stencil mappings
    // 0 = Drain, 1 = Gate, 2 = Source
    for (int i : {0, 1, 2}) {
        MnaIndex mi = MnaIndex::fromNetNode(nodes[i]);
        if (!mi.isValid()) continue;

        for (int j : {0, 1, 2}) {
            MnaIndex mj = MnaIndex::fromNetNode(nodes[j]);
            if (mj.isValid()) {
                patterns.push_back({mi, mj});
            }
        }
    }

    // Add Bulk-Drain and Bulk-Source entries only when opt-in junction caps are active
    if (hasJunctionCaps()) {
        MnaIndex mD = MnaIndex::fromNetNode(nodes[0]);
        MnaIndex mS = MnaIndex::fromNetNode(nodes[2]);
        MnaIndex mB = MnaIndex::fromNetNode(nodes[3]);
        if (mB.isValid()) {
            patterns.push_back({mB, mB});
            if (mD.isValid()) { patterns.push_back({mB, mD}); patterns.push_back({mD, mB}); }
            if (mS.isValid()) { patterns.push_back({mB, mS}); patterns.push_back({mS, mB}); }
        }
    }
}


void Mosfet::updateHistory(const MnaMatrixContext& ctx) {
    if (nodes.size() < 3 || !ctx.currentIterV) return;

    if (ctx.orderStep == 0 || ctx.dt <= 1e-18) {
        igs_hist_n = 0.0;
        igd_hist_n = 0.0;
        return;
    }

    const NetNode nD_phys = nodes[0];
    const NetNode nG_phys = nodes[1];
    const NetNode nS_phys = nodes[2];

    const double gamma = 2.0 - std::sqrt(2.0);

    double vG_curr = getSafeVoltage(ctx.currentIterV, nG_phys);
    double vS_curr = getSafeVoltage(ctx.currentIterV, nS_phys);
    double vD_curr = getSafeVoltage(ctx.currentIterV, nD_phys);

    double vgs_curr = vG_curr - vS_curr;
    double vgd_curr = vG_curr - vD_curr;

    double vgs_n = ctx.historicStepV
        ? (getSafeVoltage(ctx.historicStepV, nG_phys) - getSafeVoltage(ctx.historicStepV, nS_phys))
        : vgs_curr;
    double vgd_n = ctx.historicStepV
        ? (getSafeVoltage(ctx.historicStepV, nG_phys) - getSafeVoltage(ctx.historicStepV, nD_phys))
        : vgd_curr;

    if (ctx.orderStep == 1) {
        double geq_gs = (2.0 * Cgs0) / (gamma * ctx.dt);
        double geq_gd = (2.0 * Cgd0) / (gamma * ctx.dt);

        igs_hist_n = geq_gs * (vgs_curr - vgs_n) - igs_hist_n;
        igd_hist_n = geq_gd * (vgd_curr - vgd_n) - igd_hist_n;
    } else if (ctx.orderStep == 2) {
        double c1 = (2.0 - gamma) / (1.0 - gamma);
        double c2 = 1.0 / (gamma * (1.0 - gamma));

        double vgs_nc = ctx.midpointStepV
            ? (getSafeVoltage(ctx.midpointStepV, nG_phys) - getSafeVoltage(ctx.midpointStepV, nS_phys))
            : vgs_curr;
        double vgd_nc = ctx.midpointStepV
            ? (getSafeVoltage(ctx.midpointStepV, nG_phys) - getSafeVoltage(ctx.midpointStepV, nD_phys))
            : vgd_curr;

        igs_hist_n = (Cgs0 / ctx.dt) * (c1 * vgs_curr - c2 * vgs_nc + (c2 - c1) * vgs_n);
        igd_hist_n = (Cgd0 / ctx.dt) * (c1 * vgd_curr - c2 * vgd_nc + (c2 - c1) * vgd_n);
    }

    if (hasJunctionCaps()) {
        const double pol = isNChannel ? 1.0 : -1.0;
        double vB_curr = getSafeVoltage(ctx.currentIterV, nodes[3]);
        double vbd_curr = pol * (vB_curr - vD_curr);
        double vbs_curr = pol * (vB_curr - vS_curr);

        double cDummy = 0.0, qBdBot = 0.0, qBdSw = 0.0, qBsBot = 0.0, qBsSw = 0.0;
        evaluateSpiceDepletionCap(vbd_curr, juncParams.cjd,  juncParams.pb, juncParams.mj,   juncParams.fc, cDummy, qBdBot);
        evaluateSpiceDepletionCap(vbd_curr, juncParams.cjsw, juncParams.pb, juncParams.mjsw, juncParams.fc, cDummy, qBdSw);
        evaluateSpiceDepletionCap(vbs_curr, juncParams.cjs,  juncParams.pb, juncParams.mj,   juncParams.fc, cDummy, qBsBot);
        evaluateSpiceDepletionCap(vbs_curr, juncParams.cjsw, juncParams.pb, juncParams.mjsw, juncParams.fc, cDummy, qBsSw);

        double qBdTot = qBdBot + qBdSw;
        double qBsTot = qBsBot + qBsSw;

        if (ctx.orderStep == 1) {
            qbd_hist_nc = qBdTot;
            qbs_hist_nc = qBsTot;
        } else if (ctx.orderStep == 2) {
            const double dt2   = std::max((1.0 - gamma) * ctx.dt, 1e-18);
            const double alpha = (2.0 - gamma) / dt2;
            const double w_nc  = 1.0 / (gamma * (2.0 - gamma));
            const double w_n   = ((1.0 - gamma) * (1.0 - gamma)) / (gamma * (2.0 - gamma));

            ibd_cap_hist_n = alpha * (qBdTot - w_nc * qbd_hist_nc + w_n * qbd_hist_n);
            ibs_cap_hist_n = alpha * (qBsTot - w_nc * qbs_hist_nc + w_n * qbs_hist_n);
            qbd_hist_n = qBdTot;
            qbs_hist_n = qBsTot;
        }
    }
}

void Mosfet::resetState() {
    igs_hist_n = 0.0;
    igd_hist_n = 0.0;
    ck_igs_hist_n = 0.0;
    ck_igd_hist_n = 0.0;
    qbd_hist_n = qbd_hist_nc = ibd_cap_hist_n = 0.0;
    qbs_hist_n = qbs_hist_nc = ibs_cap_hist_n = 0.0;
    ck_qbd_hist_n = ck_qbd_hist_nc = ck_ibd_cap_hist_n = 0.0;
    ck_qbs_hist_n = ck_qbs_hist_nc = ck_ibs_cap_hist_n = 0.0;
}

void Mosfet::saveCheckpoint() {
    ck_igs_hist_n = igs_hist_n;
    ck_igd_hist_n = igd_hist_n;
    ck_qbd_hist_n = qbd_hist_n; ck_qbd_hist_nc = qbd_hist_nc; ck_ibd_cap_hist_n = ibd_cap_hist_n;
    ck_qbs_hist_n = qbs_hist_n; ck_qbs_hist_nc = qbs_hist_nc; ck_ibs_cap_hist_n = ibs_cap_hist_n;
}

void Mosfet::restoreCheckpoint() {
    igs_hist_n = ck_igs_hist_n;
    igd_hist_n = ck_igd_hist_n;
    qbd_hist_n = ck_qbd_hist_n; qbd_hist_nc = ck_qbd_hist_nc; ibd_cap_hist_n = ck_ibd_cap_hist_n;
    qbs_hist_n = ck_qbs_hist_n; qbs_hist_nc = ck_qbs_hist_nc; ibs_cap_hist_n = ck_ibs_cap_hist_n;
}

// ============================================================================
// 6. ADVANCED BJT
// ============================================================================

VbicBjtAdvanced::VbicBjtAdvanced(const std::string& name, const std::vector<NetNode>& nodes, bool npnVariant)
    : Component(name, ComponentType::BJT, nodes), isNpn(npnVariant) {}

void VbicBjtAdvanced::stamp(MnaMatrixContext& ctx) {
    // 1. Structural Layer Guard: Ensure the device possesses all 3 mandatory terminals
    if (nodes.size() < 3) return;

    const NetNode nC = nodes[0]; // Physical Collector NetNode
    const NetNode nB = nodes[1]; // Physical Base NetNode
    const NetNode nE = nodes[2]; // Physical Emitter NetNode

    // 2. Safely resolve node potentials via bounds-checked NetNode helpers
    double vC = 0.0, vB = 0.0, vE = 0.0;
    if (ctx.currentIterV) {
        vC = getSafeVoltage(ctx.currentIterV, nC);
        vB = getSafeVoltage(ctx.currentIterV, nB);
        vE = getSafeVoltage(ctx.currentIterV, nE);
    }

    // 3. Polarity Isolation Layer & Temperature Scaling (.TEMP)
    double sig = isNpn ? 1.0 : -1.0;
    double vbe = sig * (vB - vE);
    double vbc = sig * (vB - vC);

    // Seed vold from previous Newton-Raphson iteration (or historicStepV if first pass)
    double vold_be = lastVbe;
    double vold_bc = lastVbc;
    if (!hasNrHistory && ctx.historicStepV) {
        double hC = getSafeVoltage(ctx.historicStepV, nC);
        double hB = getSafeVoltage(ctx.historicStepV, nB);
        double hE = getSafeVoltage(ctx.historicStepV, nE);
        vold_be = sig * (hB - hE);
        vold_bc = sig * (hB - hC);
    }

    constexpr double T0    = 300.15;      // Nominal 27°C in Kelvin
    constexpr double EG_SI = 1.11;        // Silicon bandgap energy (eV)
    constexpr double XTI   = 3.0;         // Saturation current temperature exponent
    constexpr double XTB   = 1.5;         // Forward/reverse beta temperature exponent

    double globalVt = (ctx.thermalVoltage > 1e-6) ? ctx.thermalVoltage : V_THERMAL_300K;
    double vtBase = getEffectiveThermalVoltage(globalVt);
    double T = getEffectiveTempC(ctx.ambientTempCelsius) + 273.15;
    double tempRatio = std::max(T / T0, 0.1);

    double isTemp = Is * std::pow(tempRatio, XTI) *
                    std::exp((EG_SI / V_THERMAL_300K) - (EG_SI / vtBase));
    double bfTemp = 100.0 * std::pow(tempRatio, XTB);
    double brTemp = 50.0  * std::pow(tempRatio, XTB);

    double vt = Nf * vtBase;
    double vtr = Nr * vtBase;
    double safe_Is = std::max(isTemp, 1e-20);

    // 4. SPICE Voltage Limiting Loop
    double vcrit_f = vt * std::log(vt / (std::sqrt(2.0) * safe_Is));
    double vcrit_r = vtr * std::log(vtr / (std::sqrt(2.0) * safe_Is));
    double vbe_lim = CircuitMath::pnjlim(vbe, vold_be, vt, vcrit_f);
    double vbc_lim = CircuitMath::pnjlim(vbc, vold_bc, vtr, vcrit_r);

    // Update NR history for the next Newton iteration (committed steps only)
    if (!ctx.isTrialEvaluation) {
        lastVbe = vbe_lim;
        lastVbc = vbc_lim;
        hasNrHistory = true;
    }

    // 5. Physical Carrier Transport Calculations with safe exponent bounding
    double exp_vbe = std::exp(std::min(vbe_lim / vt, 40.0));
    double exp_vbc = std::exp(std::min(vbc_lim / vtr, 40.0));

    double ibf = safe_Is * (exp_vbe - 1.0);
    double ibr = safe_Is * (exp_vbc - 1.0);

    double dibf_dvbe = (safe_Is / vt) * exp_vbe;
    double dibr_dvbc = (safe_Is / vtr) * exp_vbc;

    // High-current Knee Charge Calculations
    double qb = 1.0;
    double dqb_dvbe = 0.0;
    if (Ikf > 0.0) {
        double safe_ibf = std::max(0.0, ibf);
        double arg_q2 = 1.0 + 4.0 * (safe_ibf / Ikf);
        if (arg_q2 > 0.0) {
            double sqrt_q2 = std::sqrt(arg_q2);
            qb = 0.5 * (1.0 + sqrt_q2);
            dqb_dvbe = 2.0 * dibf_dvbe / (Ikf * sqrt_q2);
        }
    }

    // Smooth numerical floor block to prevent divide-by-zero anomaly
    if (qb < 1e-3) {
        double delta = 1e-3 - qb;
        double sqrt_val = std::sqrt(delta * delta + 1e-6);
        qb = 1e-3 + 0.5 * (sqrt_val - delta);
        dqb_dvbe *= 0.5 * (1.0 + (delta / sqrt_val));
    }

    double itz = (ibf - ibr) / qb;
    double ditz_dvbe = (dibf_dvbe / qb) - (itz / qb) * dqb_dvbe;
    double ditz_dvbc = -(dibr_dvbc / qb);

    constexpr double gmin = 1e-12;
    double ice = itz + gmin * (vbe_lim - vbc_lim);
    double ibe = (ibf / bfTemp) + gmin * vbe_lim; // Temperature-scaled forward beta
    double ibc = (ibr / brTemp) + gmin * vbc_lim; // Temperature-scaled reverse beta

    double g_ice_vbe = ditz_dvbe + gmin;
    double g_ice_vbc = ditz_dvbc - gmin;
    double g_ibe_vbe = (dibf_dvbe / bfTemp) + gmin;
    double g_ibc_vbc = (dibr_dvbc / brTemp) + gmin;

    // 6. Absolute Oriented Node Conductance Mapping (KCL Multi-Terminal Jacobian)
    double final_gCC = g_ibc_vbc - g_ice_vbc;
    double final_gCB = g_ice_vbe + g_ice_vbc - g_ibc_vbc;
    double final_gCE = -g_ice_vbe;

    double final_gBC = -g_ibc_vbc;
    double final_gBB = g_ibe_vbe + g_ibc_vbc;
    double final_gBE = -g_ibe_vbe;

    double final_gEC = g_ice_vbc;
    double final_gEB = -g_ibe_vbe - g_ice_vbe - g_ice_vbc;
    double final_gEE = g_ibe_vbe + g_ice_vbe;

    // True External Currents
    double ic_ext = sig * (ice - ibc);
    double ib_ext = sig * (ibe + ibc);
    double ie_ext = -(ic_ext + ib_ext);

    // Convert clamped junction potentials back to signed terminal differences (vB - vE, vB - vC)
    // Because each row of final_g** sums to 0 (final_gXC + final_gXB + final_gXE == 0),
    // final_gXC*vC + final_gXB*vB + final_gXE*vE == -final_gXC*(vB - vC) - final_gXE*(vB - vE).
    // Using vbe_lim and vbc_lim ensures the RHS matches the exact operating point where
    // ic_ext and final_g** were evaluated even when pnjlim clamps a large Newton step.
    double vbe_eff = sig * vbe_lim;
    double vbc_eff = sig * vbc_lim;

    double ieq_c = -ic_ext + (-final_gCC * vbc_eff - final_gCE * vbe_eff);
    double ieq_b = -ib_ext + (-final_gBC * vbc_eff - final_gBE * vbe_eff);
    double ieq_e = -ie_ext + (-final_gEC * vbc_eff - final_gEE * vbe_eff);

    // 7. Translate 1-based NetNodes into 0-based MnaIndices (trapping Ground automatically)
    MnaIndex mC = MnaIndex::fromNetNode(nC);
    MnaIndex mB = MnaIndex::fromNetNode(nB);
    MnaIndex mE = MnaIndex::fromNetNode(nE);

    // 8. Multi-Terminal Jacobian Matrix & Bounds-Checked RHS Stamping Pipeline
    if (mC.isValid()) {
        ctx.G.addValue(mC.idx, mC.idx, final_gCC);
        if (mB.isValid()) ctx.G.addValue(mC.idx, mB.idx, final_gCB);
        if (mE.isValid()) ctx.G.addValue(mC.idx, mE.idx, final_gCE);
        addSafeRhs(ctx.B, mC, ieq_c);
    }
    if (mB.isValid()) {
        if (mC.isValid()) ctx.G.addValue(mB.idx, mC.idx, final_gBC);
        ctx.G.addValue(mB.idx, mB.idx, final_gBB);
        if (mE.isValid()) ctx.G.addValue(mB.idx, mE.idx, final_gBE);
        addSafeRhs(ctx.B, mB, ieq_b);
    }
    if (mE.isValid()) {
        if (mC.isValid()) ctx.G.addValue(mE.idx, mC.idx, final_gEC);
        if (mB.isValid()) ctx.G.addValue(mE.idx, mB.idx, final_gEB);
        ctx.G.addValue(mE.idx, mE.idx, final_gEE);
        addSafeRhs(ctx.B, mE, ieq_e);
    }
}

void VbicBjtAdvanced::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                              double omega, const std::vector<double>& dcState,
                              double ambientTempCelsius) {
    (void)B_c; // Small-signal independent AC elements handle B_c vector modifications

    // 1. Structural Layer Guard: Ensure the device possesses all 3 mandatory terminals
    if (nodes.size() < 3) return;

    const NetNode nC = nodes[0];
    const NetNode nB = nodes[1];
    const NetNode nE = nodes[2];

    // 2. Safely resolve absolute node potentials from DC operating point via NetNode helper
    double vC_val = getSafeVoltage(dcState, nC);
    double vB_val = getSafeVoltage(dcState, nB);
    double vE_val = getSafeVoltage(dcState, nE);

    // 3. Determine intrinsic internal voltage orientations (PNP inversion mapping)
    double sig = isNpn ? 1.0 : -1.0;

    double vbe = sig * (vB_val - vE_val);
    double vbc = sig * (vB_val - vC_val);

    constexpr double T0             = 300.15;     // Nominal 27°C in Kelvin
    constexpr double EG_SI          = 1.11;       // Silicon bandgap energy (eV)
    constexpr double XTI            = 3.0;        // Saturation current temperature exponent
    constexpr double XTB            = 1.5;        // Forward/reverse beta temperature exponent
    constexpr double kB             = 1.380649e-23;
    constexpr double q              = 1.602176634e-19;

    double globalVt  = (kB * (ambientTempCelsius + 273.15)) / q;
    double vtBase    = getEffectiveThermalVoltage(globalVt);
    double T         = getEffectiveTempC(ambientTempCelsius) + 273.15;
    double tempRatio = std::max(T / T0, 0.1);

    double isTemp = Is * std::pow(tempRatio, XTI) *
                    std::exp((EG_SI / V_THERMAL_300K) - (EG_SI / vtBase));
    double bfTemp = 100.0 * std::pow(tempRatio, XTB);
    double brTemp = 50.0  * std::pow(tempRatio, XTB);

    double vt      = Nf * vtBase;
    double vtr     = Nr * vtBase;
    double safe_Is = std::max(isTemp, 1e-20);

    // 4. DC Operating Point Formulations & Safe Exponential Clamping
    double exp_vbe = std::exp(std::min(vbe / vt, 40.0));
    double exp_vbc = std::exp(std::min(vbc / vtr, 40.0));

    double ibf = safe_Is * (exp_vbe - 1.0);
    double ibr = safe_Is * (exp_vbc - 1.0);
    double qb = 1.0;
    double dqb_dvbe = 0.0;

    double dibf_dvbe = (safe_Is / vt) * exp_vbe;
    double dibr_dvbc = (safe_Is / vtr) * exp_vbc;

    // Guard Gummel Knee square root parameter to eliminate NaN anomalies
    if (Ikf > 0.0) {
        double safe_ibf = std::max(0.0, ibf);
        double arg_q2 = 1.0 + 4.0 * (safe_ibf / Ikf);
        if (arg_q2 > 0.0) {
            double sqrt_arg = std::sqrt(arg_q2);
            qb = 0.5 * (1.0 + sqrt_arg);
            dqb_dvbe = 2.0 * dibf_dvbe / (Ikf * sqrt_arg);
        }
    }
    if (qb < 1e-3) {
        double delta = 1e-3 - qb;
        double sqrt_val = std::sqrt(delta * delta + 1e-6);
        qb = 1e-3 + 0.5 * (sqrt_val - delta);
        dqb_dvbe *= 0.5 * (1.0 + (delta / sqrt_val));
    }

    double itz = (ibf - ibr) / qb;
    double ditz_dvbe = (dibf_dvbe / qb) - (itz / qb) * dqb_dvbe;
    double ditz_dvbc = -(dibr_dvbc / qb);

    constexpr double gmin = 1e-12;
    double g_ice_vbe = ditz_dvbe + gmin;
    double g_ice_vbc = ditz_dvbc - gmin;
    double g_ibe_vbe = (dibf_dvbe / bfTemp) + gmin;
    double g_ibc_vbc = (dibr_dvbc / brTemp) + gmin;

    // 5. Absolute Oriented Node Conductance Mapping matching stamp() identically
    double dIc_dvC = g_ibc_vbc - g_ice_vbc;
    double dIc_dvB = g_ice_vbe + g_ice_vbc - g_ibc_vbc;
    double dIc_dvE = -g_ice_vbe;

    double dIb_dvC = -g_ibc_vbc;
    double dIb_dvB = g_ibe_vbe + g_ibc_vbc;
    double dIb_dvE = -g_ibe_vbe;

    double dIe_dvC = g_ice_vbc;
    double dIe_dvB = -g_ibe_vbe - g_ice_vbe - g_ice_vbc;
    double dIe_dvE = g_ibe_vbe + g_ice_vbe;

    // 6. Dynamic Small-Signal Junction & Diffusion Parasitic Capacitance Evaluation
    constexpr double fc = 0.5;

    // Base-Emitter Capacitance Formulation
    double c_be_diff = tf * dibf_dvbe;
    double c_be_dep = 0.0;
    if (vbe < fc * Vje) {
        double base_be = std::max(1.0 - vbe / Vje, 1e-3);
        c_be_dep = Cje0 * std::pow(base_be, -Me);
    } else {
        double c_factor = std::pow(1.0 - fc, -Me);
        c_be_dep = Cje0 * c_factor + (Me * Cje0 * c_factor / (Vje * (1.0 - fc))) * (vbe - fc * Vje);
    }
    double c_be_total = std::max(c_be_diff + c_be_dep, 1e-20);

    // Base-Collector Capacitance Formulation
    double c_bc_diff = tr * dibr_dvbc;
    double c_bc_dep = 0.0;
    if (vbc < fc * Vjc) {
        double base_bc = std::max(1.0 - vbc / Vjc, 1e-3);
        c_bc_dep = Cjc0 * std::pow(base_bc, -Mc);
    } else {
        double c_factor = std::pow(1.0 - fc, -Mc);
        c_bc_dep = Cjc0 * c_factor + (Mc * Cjc0 * c_factor / (Vjc * (1.0 - fc))) * (vbc - fc * Vjc);
    }
    double c_bc_total = std::max(c_bc_diff + c_bc_dep, 1e-20);

    // Map into complex admittance susceptance elements: Y = 0 + j * omega * C
    std::complex<double> y_be(0.0, omega * c_be_total);
    std::complex<double> y_bc(0.0, omega * c_bc_total);

    // 7. Assemble Complex Linearized Jacobian MNA Stencils
    std::complex<double> gCC = std::complex<double>(dIc_dvC, 0.0) + y_bc;
    std::complex<double> gCB = std::complex<double>(dIc_dvB, 0.0) - y_bc;
    std::complex<double> gCE = std::complex<double>(dIc_dvE, 0.0);

    std::complex<double> gBC = std::complex<double>(dIb_dvC, 0.0) - y_bc;
    std::complex<double> gBB = std::complex<double>(dIb_dvB, 0.0) + y_be + y_bc;
    std::complex<double> gBE = std::complex<double>(dIb_dvE, 0.0) - y_be;

    std::complex<double> gEC = std::complex<double>(dIe_dvC, 0.0);
    std::complex<double> gEB = std::complex<double>(dIe_dvB, 0.0) - y_be;
    std::complex<double> gEE = std::complex<double>(dIe_dvE, 0.0) + y_be;

    // 8. Translate 1-based NetNodes into 0-based MnaIndices (trapping Ground automatically)
    MnaIndex mC = MnaIndex::fromNetNode(nC);
    MnaIndex mB = MnaIndex::fromNetNode(nB);
    MnaIndex mE = MnaIndex::fromNetNode(nE);

    // Complex Admittance Jacobian Matrix Injections
    if (mC.isValid()) {
        A_c.addValue(mC.idx, mC.idx, gCC);
        if (mB.isValid()) A_c.addValue(mC.idx, mB.idx, gCB);
        if (mE.isValid()) A_c.addValue(mC.idx, mE.idx, gCE);
    }
    if (mB.isValid()) {
        if (mC.isValid()) A_c.addValue(mB.idx, mC.idx, gBC);
        A_c.addValue(mB.idx, mB.idx, gBB);
        if (mE.isValid()) A_c.addValue(mB.idx, mE.idx, gBE);
    }
    if (mE.isValid()) {
        if (mC.isValid()) A_c.addValue(mE.idx, mC.idx, gEC);
        if (mB.isValid()) A_c.addValue(mE.idx, mB.idx, gEB);
        A_c.addValue(mE.idx, mE.idx, gEE);
    }
}

double VbicBjtAdvanced::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    (void)extraIdx;
    if (simCtx.state.empty() || nodes.size() < 3) {
        return 0.0;
    }

    // 1. Safe extraction of raw absolute node potentials using NetNode getSafeVoltage helper
    const NetNode nC = nodes[0];
    const NetNode nB = nodes[1];
    const NetNode nE = nodes[2];

    double vC = getSafeVoltage(simCtx.state, nC);
    double vB = getSafeVoltage(simCtx.state, nB);
    double vE = getSafeVoltage(simCtx.state, nE);

    // 2. Perform Polarity Device Transformation Upfront (PNP Inversion Mapping Isolation)
    double sig = isNpn ? 1.0 : -1.0;

    double vbe = sig * (vB - vE);
    double vbc = sig * (vB - vC);

    constexpr double T0    = 300.15;      // Nominal 27°C in Kelvin
    constexpr double EG_SI = 1.11;        // Silicon bandgap energy (eV)
    constexpr double XTI   = 3.0;         // Saturation current temperature exponent
    constexpr double XTB   = 1.5;         // Forward/reverse beta temperature exponent

    // Resolves local self-heating temperature first; falls back to global .TEMP / ambient
    double effTempC  = getEffectiveTempC(simCtx.ambientTempCelsius);
    double vtBase    = getEffectiveThermalVoltage(simCtx.thermalVoltage);
    double T         = effTempC + 273.15;
    double tempRatio = std::max(T / T0, 0.1);

    double isTemp = Is * std::pow(tempRatio, XTI) *
                    std::exp((EG_SI / V_THERMAL_300K) - (EG_SI / vtBase));
    double brTemp = 50.0 * std::pow(tempRatio, XTB);

    double vt  = Nf * vtBase;
    double vtr = Nr * vtBase;
    double safe_Is = std::max(isTemp, 1e-20);

    // 3. Core Transport & Diode Formulations with exponent bounding (matches stamp() at convergence)
    double exp_vbe = std::exp(std::min(vbe / vt, 40.0));
    double exp_vbc = std::exp(std::min(vbc / vtr, 40.0));

    double ibf = safe_Is * (exp_vbe - 1.0);
    double ibr = safe_Is * (exp_vbc - 1.0);

    // 4. High-Injection Gummel-Poon Knee / Base-Charge (qb) Evaluation
    double qb = 1.0;
    if (Ikf > 0.0) {
        double safe_ibf = std::max(0.0, ibf);
        double arg_q2 = 1.0 + 4.0 * (safe_ibf / Ikf);
        if (arg_q2 > 0.0) {
            qb = 0.5 * (1.0 + std::sqrt(arg_q2));
        }
    }
    if (qb < 1e-3) {
        double delta = 1e-3 - qb;
        qb = 1e-3 + 0.5 * (std::sqrt(delta * delta + 1e-6) - delta);
    }

    // 5. Total Internal Collector Current matching VbicBjtAdvanced::stamp() identically
    constexpr double gmin = 1e-12;
    double ice = (ibf - ibr) / qb + gmin * (vbe - vbc);
    double ibc = (ibr / brTemp) + gmin * vbc;

    // Returns the true external collector branch current tracking polarization
    return sig * (ice - ibc);

}

double VbicBjtAdvanced::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 3) return 0.0;
    // Vce = V_collector - V_emitter -> nodes[0] - nodes[2]
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[2]);
}

void VbicBjtAdvanced::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx) const {
    (void)extraIdx; // BJTs are nonlinear three-terminal devices and do not request extra rows

    // Structural Netlist Validation Guard: Ensure all 3 mandatory terminals exist
    if (nodes.size() < 3) {
        return;
    }

    // Loop through the 3x3 internal device connectivity matrix stencil mappings
    // 0 = Collector, 1 = Base, 2 = Emitter
    for (int i = 0; i < 3; ++i) {
        MnaIndex mi = MnaIndex::fromNetNode(nodes[i]);
        if (!mi.isValid()) continue;

        for (int j = 0; j < 3; ++j) {
            MnaIndex mj = MnaIndex::fromNetNode(nodes[j]);
            if (mj.isValid()) {
                patterns.push_back({mi, mj});
            }
        }
    }
}

void VbicBjtAdvanced::updateHistory(const MnaMatrixContext& ctx) {
    // Selalu reset bendera riwayat Newton-Raphson setelah sub-langkah/langkah waktu konvergen
    hasNrHistory = false;

    if (nodes.size() < 3 || !ctx.currentIterV) return;

    const NetNode nC = nodes[0];
    const NetNode nB = nodes[1];
    const NetNode nE = nodes[2];

    double vC = getSafeVoltage(ctx.currentIterV, nC);
    double vB = getSafeVoltage(ctx.currentIterV, nB);
    double vE = getSafeVoltage(ctx.currentIterV, nE);

    // 1. Polaritas perangkat & tegangan sambungan intrinsik
    double sig = isNpn ? 1.0 : -1.0;
    double vbe = sig * (vB - vE);
    double vbc = sig * (vB - vC);

    // 2. Penskalaan suhu dinamis agar Q_diff(vbe, vbc, T) identik dengan stamp()
    constexpr double T0             = 300.15;
    constexpr double EG_SI          = 1.11;
    constexpr double XTI            = 3.0;

    double globalVt  = (ctx.thermalVoltage > 1e-6) ? ctx.thermalVoltage : V_THERMAL_300K;
    double vtBase    = getEffectiveThermalVoltage(globalVt);
    double T         = getEffectiveTempC(ctx.ambientTempCelsius) + 273.15;
    double tempRatio = std::max(T / T0, 0.1);

    double isTemp = Is * std::pow(tempRatio, XTI) *
                    std::exp((EG_SI / V_THERMAL_300K) - (EG_SI / vtBase));

    double safe_Is = std::max(isTemp, 1e-20);
    double vt      = Nf * vtBase;
    double vtr     = Nr * vtBase;

    // 3. Arus injeksi ideal untuk muatan difusi basis (Q_diff = tf * ibf + tr * ibr)
    double ibf = safe_Is * (std::exp(std::min(vbe / vt, 40.0)) - 1.0);
    double ibr = safe_Is * (std::exp(std::min(vbc / vtr, 40.0)) - 1.0);

    // 4. Evaluasi muatan deplesi sambungan Base-Emitter (Q_depl,BE)
    constexpr double fc = 0.5;
    double safeVje = std::max(Vje, 0.1);
    double fcp_be  = fc * safeVje;
    double qbe_depl = 0.0;

    if (vbe < fcp_be) {
        double arg = std::max(1.0 - vbe / safeVje, 1e-6);
        if (std::abs(1.0 - Me) > 1e-6) {
            qbe_depl = (Cje0 * safeVje / (1.0 - Me)) * (1.0 - std::pow(arg, 1.0 - Me));
        } else {
            qbe_depl = -Cje0 * safeVje * std::log(arg);
        }
    } else {
        double f1 = (safeVje / (1.0 - Me)) * (1.0 - std::pow(1.0 - fc, 1.0 - Me));
        double f2 = std::pow(1.0 - fc, 1.0 + Me);
        double f3 = 1.0 - fc * (1.0 + Me);
        double dv = vbe - fcp_be;
        qbe_depl = Cje0 * f1 + (Cje0 / f2) * (f3 * dv + (Me / (2.0 * safeVje)) * dv * dv);
    }

    // 5. Evaluasi muatan deplesi sambungan Base-Collector (Q_depl,BC)
    double safeVjc = std::max(Vjc, 0.1);
    double fcp_bc  = fc * safeVjc;
    double qbc_depl = 0.0;

    if (vbc < fcp_bc) {
        double arg = std::max(1.0 - vbc / safeVjc, 1e-6);
        if (std::abs(1.0 - Mc) > 1e-6) {
            qbc_depl = (Cjc0 * safeVjc / (1.0 - Mc)) * (1.0 - std::pow(arg, 1.0 - Mc));
        } else {
            qbc_depl = -Cjc0 * safeVjc * std::log(arg);
        }
    } else {
        double f1 = (safeVjc / (1.0 - Mc)) * (1.0 - std::pow(1.0 - fc, 1.0 - Mc));
        double f2 = std::pow(1.0 - fc, 1.0 + Mc);
        double f3 = 1.0 - fc * (1.0 + Mc);
        double dv = vbc - fcp_bc;
        qbc_depl = Cjc0 * f1 + (Cjc0 / f2) * (f3 * dv + (Mc / (2.0 * safeVjc)) * dv * dv);
    }

    double qbe_total = qbe_depl + (tf * ibf);
    double qbc_total = qbc_depl + (tr * ibr);

    // 6. Perbarui register state TR-BDF2 sesuai fase integrasi
    const double gamma = 2.0 - std::sqrt(2.0);

    if (ctx.orderStep == 0 || ctx.dt <= 1e-18) {
        qbe_hist_n     = qbe_total;
        qbc_hist_n     = qbc_total;
        qbe_hist_nc    = qbe_total;
        qbc_hist_nc    = qbc_total;
        ibe_cap_hist_n = 0.0;
        ibc_cap_hist_n = 0.0;
    } else if (ctx.orderStep == 1) {
        double h1 = gamma * ctx.dt;
        ibe_cap_hist_n = (2.0 / h1) * (qbe_total - qbe_hist_n) - ibe_cap_hist_n;
        ibc_cap_hist_n = (2.0 / h1) * (qbc_total - qbc_hist_n) - ibc_cap_hist_n;
        qbe_hist_nc    = qbe_total;
        qbc_hist_nc    = qbc_total;
        last_dt        = ctx.dt;
    } else if (ctx.orderStep == 2) {
        double a0 = (2.0 - gamma) / ((1.0 - gamma) * ctx.dt);
        double a1 = -1.0 / (gamma * (1.0 - gamma) * ctx.dt);
        double a2 = (1.0 - gamma) / (gamma * ctx.dt);

        ibe_cap_hist_n = a0 * qbe_total + a1 * qbe_hist_nc + a2 * qbe_hist_n;
        ibc_cap_hist_n = a0 * qbc_total + a1 * qbc_hist_nc + a2 * qbc_hist_n;

        qbe_hist_n  = qbe_total;
        qbc_hist_n  = qbc_total;
        qbe_hist_nc = qbe_total;
        qbc_hist_nc = qbc_total;
        last_dt     = ctx.dt;
    }
}

double VbicBjtAdvanced::calculateBaseCurrent(const SimulationContext& simCtx) const {
    if (simCtx.state.empty() || nodes.size() < 3) {
        return 0.0;
    }

    // 1. Safe extraction of raw absolute node potentials using NetNode getSafeVoltage helper
    const NetNode nC = nodes[0];
    const NetNode nB = nodes[1];
    const NetNode nE = nodes[2];

    double vC = getSafeVoltage(simCtx.state, nC);
    double vB = getSafeVoltage(simCtx.state, nB);
    double vE = getSafeVoltage(simCtx.state, nE);

    // 2. Polarity Device Transformation Upfront (NPN vs PNP)
    double sig = isNpn ? 1.0 : -1.0;
    double vbe = sig * (vB - vE);
    double vbc = sig * (vB - vC);

    // 3. Dynamic Electro-Thermal scaling matching VbicBjtAdvanced::stamp() identically
    constexpr double T0             = 300.15;     // Nominal SPICE parameter extraction temp (27°C)
    constexpr double EG_SI          = 1.11;       // Silicon bandgap energy (eV)
    constexpr double XTI            = 3.0;        // Saturation current temperature exponent
    constexpr double XTB            = 1.5;        // Forward/reverse beta temperature exponent

    double globalVt  = (simCtx.thermalVoltage > 1e-6) ? simCtx.thermalVoltage : V_THERMAL_300K;
    double effTempC  = getEffectiveTempC(simCtx.ambientTempCelsius);
    double vtBase    = getEffectiveThermalVoltage(globalVt);
    double T         = effTempC + 273.15;
    double tempRatio = std::max(T / T0, 0.1);

    double isTemp = Is * std::pow(tempRatio, XTI) *
                    std::exp((EG_SI / V_THERMAL_300K) - (EG_SI / vtBase));
    double bfTemp = 100.0 * std::pow(tempRatio, XTB);
    double brTemp = 50.0  * std::pow(tempRatio, XTB);

    double vt      = Nf * vtBase;
    double vtr     = Nr * vtBase;
    double safe_Is = std::max(isTemp, 1e-20);

    // 4. Ideal Base-Emitter & Base-Collector Recombination Currents + Gmin Shunt
    double exp_vbe = std::exp(std::min(vbe / vt, 40.0));
    double exp_vbc = std::exp(std::min(vbc / vtr, 40.0));

    double ibf = safe_Is * (exp_vbe - 1.0);
    double ibr = safe_Is * (exp_vbc - 1.0);

    constexpr double gmin = 1e-12;
    double ibe = (ibf / bfTemp) + gmin * vbe;
    double ibc = (ibr / brTemp) + gmin * vbc;

    // 5. Returns the true external base branch current tracking polarization (ib_ext)
    return sig * (ibe + ibc);
}

void VbicBjtAdvanced::resetState() {
    lastVbe = 0.0;
    lastVbc = 0.0;
    hasNrHistory = false;

    ckLastVbe = 0.0;
    ckLastVbc = 0.0;
    ckHasNrHistory = false;

    qbe_hist_n = 0.0;
    qbc_hist_n = 0.0;
    qbe_hist_nc = 0.0;
    qbc_hist_nc = 0.0;
    ibe_cap_hist_n = 0.0;
    ibc_cap_hist_n = 0.0;

    ck_qbe_hist_n = 0.0;
    ck_qbc_hist_n = 0.0;
    ck_qbe_hist_nc = 0.0;
    ck_qbc_hist_nc = 0.0;
    ck_ibe_cap_hist_n = 0.0;
    ck_ibc_cap_hist_n = 0.0;

    last_dt = 1e-6;
    ck_last_dt = 1e-6;
}

void VbicBjtAdvanced::saveCheckpoint() {
    ckLastVbe = lastVbe;
    ckLastVbc = lastVbc;
    ckHasNrHistory = hasNrHistory;

    ck_qbe_hist_n = qbe_hist_n;
    ck_qbc_hist_n = qbc_hist_n;
    ck_qbe_hist_nc = qbe_hist_nc;
    ck_qbc_hist_nc = qbc_hist_nc;
    ck_ibe_cap_hist_n = ibe_cap_hist_n;
    ck_ibc_cap_hist_n = ibc_cap_hist_n;
    ck_last_dt = last_dt;
}

void VbicBjtAdvanced::restoreCheckpoint() {
    lastVbe = ckLastVbe;
    lastVbc = ckLastVbc;
    hasNrHistory = ckHasNrHistory;

    qbe_hist_n = ck_qbe_hist_n;
    qbc_hist_n = ck_qbc_hist_n;
    qbe_hist_nc = ck_qbe_hist_nc;
    qbc_hist_nc = ck_qbc_hist_nc;
    ibe_cap_hist_n = ck_ibe_cap_hist_n;
    ibc_cap_hist_n = ck_ibc_cap_hist_n;
    last_dt = ck_last_dt;
}

// ============================================================================
// 7. INDEPENDENT VOLTAGE SOURCE
// ============================================================================

VoltageSource::VoltageSource(const std::string& name, const std::vector<NetNode>& nodes, double v)
    : Component(name, ComponentType::VOLTAGE_SOURCE, nodes), value(v) {}

void VoltageSource::stamp(MnaMatrixContext& ctx) {
    // 1. Structural Layer Guards: Ensure nodes and extra row references are safely allocated
    if (nodes.size() < 2) return;

    MnaIndex idx = ctx.assignedExtraIdx.isValid() ? ctx.assignedExtraIdx : this->assignedExtraRowIdx;
    if (!idx.isValid() || static_cast<size_t>(idx.idx) >= ctx.B.size()) return;

    MnaIndex m1 = MnaIndex::fromNetNode(nodes[0]); // Positive terminal
    MnaIndex m2 = MnaIndex::fromNetNode(nodes[1]); // Negative terminal

    // 2. Nodal Interconnection Matrix Stamps using validated 0-based MnaIndices
    if (m1.isValid()) {
        ctx.G.addValue(m1.idx,  idx.idx,  1.0);
        ctx.G.addValue(idx.idx, m1.idx,   1.0);
    }
    if (m2.isValid()) {
        ctx.G.addValue(m2.idx,  idx.idx, -1.0);
        ctx.G.addValue(idx.idx, m2.idx,  -1.0);
    }

    // Hard allocation for the branch diagonal grid point to secure solver structural integrity
    ctx.G.addValue(idx.idx, idx.idx, 0.0);

    // 3. Evaluate instantaneous waveform voltage (DC operating point vs. transient waveforms)
    double instantV = value;
    if (ctx.orderStep > 0) {
        instantV = evaluateVoltageAtTime(ctx.time, false);
    }

    // Bounds-checked absolute assignment to the branch constitutive RHS row:
    // V_{m1} - V_{m2} = instantV
    setSafeRhs(ctx.B, idx, instantV);
}


void VoltageSource::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx) const {
    if (nodes.size() < 2) return;

    MnaIndex brRow = extraIdx.isValid() ? extraIdx : this->assignedExtraRowIdx;
    if (!brRow.isValid()) return;

    // Allocate self-coupling branch diagonal matrix grid point entry
    patterns.push_back({brRow, brRow});

    MnaIndex m1 = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex m2 = MnaIndex::fromNetNode(nodes[1]);

    // Build static connection pattern maps using validated 0-based MnaIndices
    if (m1.isValid()) {
        patterns.push_back({m1, brRow});
        patterns.push_back({brRow, m1});
    }
    if (m2.isValid()) {
        patterns.push_back({m2, brRow});
        patterns.push_back({brRow, m2});
    }
}

double VoltageSource::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    MnaIndex targetIdx = extraIdx.isValid() ? extraIdx : this->assignedExtraRowIdx;
    return getSafeExtraValue(simCtx.state, targetIdx);
}

double VoltageSource::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 2) return 0.0;
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
}

void VoltageSource::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                            double omega, const std::vector<double>& dcState,
                            double ambientTempCelsius) {
    (void)omega;
    (void)dcState; // Independent sources do not modulate based on the DC operating point state
    (void)ambientTempCelsius;

    // 1. Structural Layer Guards: Ensure nodes and extra row references are safely allocated
    if (nodes.size() < 2) return;

    MnaIndex idx = getAssignedExtraIdx(); // 0-based branch current MnaIndex
    if (!idx.isValid() || static_cast<size_t>(idx.idx) >= B_c.size()) return;

    MnaIndex m1 = MnaIndex::fromNetNode(nodes[0]); // Positive terminal
    MnaIndex m2 = MnaIndex::fromNetNode(nodes[1]); // Negative terminal

    // 2. Inject branch-current coupling entries using validated 0-based MnaIndices
    if (m1.isValid()) {
        A_c.addValue(m1.idx,  idx.idx,  1.0);
        A_c.addValue(idx.idx, m1.idx,   1.0);
    }
    if (m2.isValid()) {
        A_c.addValue(m2.idx,  idx.idx, -1.0);
        A_c.addValue(idx.idx, m2.idx,  -1.0);
    }

    // Enforce branch matrix structural short-circuit identity baseline
    A_c.addValue(idx.idx, idx.idx, std::complex<double>(0.0, 0.0));

    // 3. Convert Magnitude/Phase into Cartesian Phasor Representation (Real + j*Imag)
    std::complex<double> v_phasor = std::polar(acMagnitude, acPhase);

    // 4. Bounds-checked absolute assignment on B_c: V_{m1} - V_{m2} = v_phasor
    setSafeRhs(B_c, idx, v_phasor);
}

double VoltageSource::getNextBreakpoint(double t) const {
    const SourceType activeType = getSourceType();

    // Small relative tolerance to avoid getting stuck on a breakpoint we already reached
    // due to floating-point rounding in the solver's time accumulator.
    const double eps = std::max(2e-15, 1e-12 * std::abs(t));

    switch (activeType) {
        case SourceType::PULSE: {
            // 1. Before initial delay (TD): the very first corner is t = TD
            if (t < pulseTd - eps) {
                return pulseTd;
            }

            // 2. Determine which period cycle we are currently in
            double timeSinceTd = t - pulseTd;
            double cycleIdx = 0.0;
            int maxOffset = 0;
            if (pulsePer > 0.0) {
                maxOffset = 1;
                if (timeSinceTd > 0.0) {
                    cycleIdx = std::floor(timeSinceTd / pulsePer);
                }
            }

            // Check current cycle (and the following cycle if periodic)
            for (int offset = 0; offset <= maxOffset; ++offset) {
                double cycleStart = pulseTd + (cycleIdx + offset) * pulsePer;

                // The 4 transition corners within a single SPICE PULSE period:
                // t0: Start of rising edge  (V1 -> V2)
                // t1: End of rising edge    (reaches V2)
                // t2: Start of falling edge (V2 -> V1)
                // t3: End of falling edge   (reaches V1)
                const double edges[4] = {
                    cycleStart,
                    cycleStart + pulseTr,
                    cycleStart + pulseTr + pulsePw,
                    cycleStart + pulseTr + pulsePw + pulseTf
                };

                for (double edgeTime : edges) {
                    if (edgeTime > t + eps) {
                        return edgeTime;
                    }
                }
            }
            return std::numeric_limits<double>::infinity();
        }

        case SourceType::SIN:
            return (sin.td > t + eps) ? sin.td : std::numeric_limits<double>::infinity();

        case SourceType::EXP:
            if (exp.td1 > t + eps) return exp.td1;
            if (exp.td2 > t + eps) return exp.td2;
            return std::numeric_limits<double>::infinity();

        case SourceType::AM:
            return (am.td > t + eps) ? am.td : std::numeric_limits<double>::infinity();

        case SourceType::PWL:
            for (const auto& pt : pwlPoints) {
                if (pt.first > t + eps) return pt.first;
            }
            return std::numeric_limits<double>::infinity();

        case SourceType::DC:
        case SourceType::AC:
        case SourceType::SFFM:
        default:
            return std::numeric_limits<double>::infinity();
    }
}

void VoltageSource::setAcParameters(double mag, double phase) {
    acMagnitude = mag;
    acPhase = phase;
}

void VoltageSource::allocateRows(int& globalExtraRowCounter) {
    Component::allocateRows(globalExtraRowCounter);
}

void VoltageSource::setPwlPoints(std::vector<std::pair<double, double>> points) {
    sourceType = SourceType::PWL;
    isPulse = false;
    std::sort(points.begin(), points.end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });
    pwlPoints = std::move(points);
}

double VoltageSource::evaluateVoltageAtTime(double t, bool isDcOperatingPoint) const {
    switch (getSourceType()) {
        case SourceType::PULSE: {
            if (isDcOperatingPoint || t <= pulseTd) return pulseV1;
            const double tRel = std::fmod(t - pulseTd, pulsePer);
            if (tRel < pulseTr) {
                return pulseV1 + (pulseV2 - pulseV1) * (tRel / pulseTr);
            } else if (tRel < pulseTr + pulsePw) {
                return pulseV2;
            } else if (tRel < pulseTr + pulsePw + pulseTf) {
                return pulseV2 + (pulseV1 - pulseV2) * ((tRel - (pulseTr + pulsePw)) / pulseTf);
            }
            return pulseV1;
        }

        case SourceType::SIN: {
            const double phaseRad = sin.phaseDeg * (PI / 180.0);
            if (isDcOperatingPoint || t <= sin.td) {
                return sin.vo + sin.va * std::sin(phaseRad);
            }
            const double dt = t - sin.td;
            const double env = (sin.theta != 0.0) ? std::exp(-sin.theta * dt) : 1.0;
            return sin.vo + sin.va * env * std::sin(2.0 * PI * sin.freq * dt + phaseRad);
        }

        case SourceType::EXP: {
            if (isDcOperatingPoint || t <= exp.td1) return exp.v1;
            if (t <= exp.td2) {
                return exp.v1 + (exp.v2 - exp.v1) * (1.0 - std::exp(-(t - exp.td1) / exp.tau1));
            }
            const double riseTerm = (exp.v2 - exp.v1) * (1.0 - std::exp(-(t - exp.td1) / exp.tau1));
            const double fallTerm = (exp.v1 - exp.v2) * (1.0 - std::exp(-(t - exp.td2) / exp.tau2));
            return exp.v1 + riseTerm + fallTerm;
        }

        case SourceType::SFFM: {
            if (isDcOperatingPoint || t <= 0.0) return sffm.vo;
            const double arg = 2.0 * PI * sffm.fc * t + sffm.mdi * std::sin(2.0 * PI * sffm.fs * t);
            return sffm.vo + sffm.va * std::sin(arg);
        }

        case SourceType::AM: {
            if (isDcOperatingPoint || t <= am.td) return 0.0;
            const double dt = t - am.td;
            const double envelope = am.sa * (am.oc + std::sin(2.0 * PI * am.fm * dt));
            return envelope * std::sin(2.0 * PI * am.fc * dt);
        }

        case SourceType::PWL: {
            if (pwlPoints.empty()) return value;
            if (isDcOperatingPoint || t <= pwlPoints.front().first) return pwlPoints.front().second;
            if (t >= pwlPoints.back().first) return pwlPoints.back().second;

            for (size_t i = 0; i + 1 < pwlPoints.size(); ++i) {
                const double t0 = pwlPoints[i].first;
                const double t1 = pwlPoints[i + 1].first;
                if (t >= t0 && t <= t1) {
                    if (t1 <= t0) return pwlPoints[i + 1].second;
                    const double alpha = (t - t0) / (t1 - t0);
                    return pwlPoints[i].second + alpha * (pwlPoints[i + 1].second - pwlPoints[i].second);
                }
            }
            return pwlPoints.back().second;
        }

        case SourceType::DC:
        case SourceType::AC:
        default:
            return value;
    }
}

// ============================================================================
// 8. BEHAVIORAL LOGIC GATE BRIDGE
// ============================================================================

BehaviorLogicGateComponent::BehaviorLogicGateComponent(
    const std::string& name, const std::vector<NetNode>& nodes, GateType gateType,
    double vThresh, double vHigh, double vLow, double rOut)
    : Component(name, ComponentType::DIGITAL_IC, nodes), gate(gateType),
      thresholdVoltage(vThresh), outputHighV(vHigh), outputLowV(vLow), outputResistance(rOut) {}

void BehaviorLogicGateComponent::stamp(MnaMatrixContext& ctx) {
    // 1. Structural Layer Guards: Ensure nodes and extra row references are safely allocated
    if (nodes.empty()) return;

    MnaIndex idx = ctx.assignedExtraIdx.isValid() ? ctx.assignedExtraIdx : this->assignedExtraRowIdx;
    if (!idx.isValid() || static_cast<size_t>(idx.idx) >= ctx.B.size()) return;

    // A NOT/BUF gate requires at least 2 terminals (1 In, 1 Out). Multi-input gates require at least 3.
    size_t minTerminals = (gate == GateType::NOT) ? 2 : 3;
    if (nodes.size() < minTerminals) {
        throw std::runtime_error("Digital IC error: [" + name + "] lacks mandatory terminal connection pairs.");
    }

    const size_t numInputs = nodes.size() - 1;
    NetNode nOut = nodes.back();

    // Track live supply rail voltage if bound to a VDD node (prevents 1.8V jump when VDD=0V)
    double activeHighV   = outputHighV;
    double activeThreshV = thresholdVoltage;
    double vSupply       = outputHighV;
    bool trackSupply     = false;

    MnaIndex mSupply = MnaIndex::fromNetNode(supplyNode);
    if (mSupply.isValid() && ctx.currentIterV) {
        vSupply = getSafeVoltage(ctx.currentIterV, supplyNode);
        if (vSupply < outputHighV) {
            trackSupply   = true;
            activeHighV   = std::max(outputLowV, vSupply);
            activeThreshV = outputLowV + 0.5 * (activeHighV - outputLowV);
        }
    }

    // Sharpness = 350.0 gives >99.8% rail saturation at +/-10 mV from threshold
    constexpr double kTransitionSharpness = 350.0;
    constexpr double kMaxTanhArg          = 20.0;

    if (numInputs > 16) {
        throw std::runtime_error("Digital IC error: [" + name + "] exceeds max 16 inputs.");
    }

    std::array<double, 16> vInputs{};
    std::array<double, 16> smoothIn{};
    std::array<double, 16> dsmoothDv{};

    for (size_t k = 0; k < numInputs; ++k) {
        double vk = ctx.currentIterV ? getSafeVoltage(ctx.currentIterV, nodes[k]) : 0.0;
        vInputs[k] = vk;

        double rawArg  = kTransitionSharpness * (vk - activeThreshV);
        double tanhArg = std::max(-kMaxTanhArg, std::min(kMaxTanhArg, rawArg));
        double tanhVal = std::tanh(tanhArg);
        double sech2   = (std::abs(rawArg) <= kMaxTanhArg) ? (1.0 - tanhVal * tanhVal) : 0.0;

        smoothIn[k]  = 0.5 * (1.0 + tanhVal);
        dsmoothDv[k] = 0.5 * kTransitionSharpness * sech2;
    }

    double continuousLogicState = 0.0;
    std::array<double, 16> dLogicDv{};

    switch (gate) {
        case GateType::NOT: {
            continuousLogicState = 1.0 - smoothIn[0];
            dLogicDv[0] = -dsmoothDv[0];
            break;
        }
        case GateType::AND:
        case GateType::NAND: {
            double prod = 1.0;
            for (size_t k = 0; k < numInputs; ++k) prod *= smoothIn[k];
            for (size_t k = 0; k < numInputs; ++k) {
                double otherProd = 1.0;
                for (size_t j = 0; j < numInputs; ++j) {
                    if (j != k) otherProd *= smoothIn[j];
                }
                dLogicDv[k] = dsmoothDv[k] * otherProd;
            }
            if (gate == GateType::NAND) {
                continuousLogicState = 1.0 - prod;
                for (size_t k = 0; k < numInputs; ++k) dLogicDv[k] = -dLogicDv[k];
            } else {
                continuousLogicState = prod;
            }
            break;
        }
        case GateType::OR:
        case GateType::NOR: {
            double compProd = 1.0;
            for (size_t k = 0; k < numInputs; ++k) compProd *= (1.0 - smoothIn[k]);
            for (size_t k = 0; k < numInputs; ++k) {
                double otherComp = 1.0;
                for (size_t j = 0; j < numInputs; ++j) {
                    if (j != k) otherComp *= (1.0 - smoothIn[j]);
                }
                dLogicDv[k] = dsmoothDv[k] * otherComp;
            }
            if (gate == GateType::NOR) {
                continuousLogicState = compProd;
                for (size_t k = 0; k < numInputs; ++k) dLogicDv[k] = -dLogicDv[k];
            } else {
                continuousLogicState = 1.0 - compProd;
            }
            break;
        }
        case GateType::XOR:
        case GateType::XNOR: {
            // Multi-input parity polynomial: 0.5 * (1 - prod_k (1 - 2 * smoothIn[k]))
            double parityProd = 1.0;
            for (size_t k = 0; k < numInputs; ++k) parityProd *= (1.0 - 2.0 * smoothIn[k]);
            for (size_t k = 0; k < numInputs; ++k) {
                double otherParity = 1.0;
                for (size_t j = 0; j < numInputs; ++j) {
                    if (j != k) otherParity *= (1.0 - 2.0 * smoothIn[j]);
                }
                dLogicDv[k] = dsmoothDv[k] * otherParity;
            }
            if (gate == GateType::XNOR) {
                continuousLogicState = 0.5 * (1.0 + parityProd);
                for (size_t k = 0; k < numInputs; ++k) dLogicDv[k] = -dLogicDv[k];
            } else {
                continuousLogicState = 0.5 * (1.0 - parityProd);
            }
            break;
        }
        default: {
            continuousLogicState = smoothIn[0];
            dLogicDv[0] = dsmoothDv[0];
            break;
        }
    }

    // 3. Map internal state onto hardware voltage rails using exact analytical Jacobian derivatives
    const double vScale = activeHighV - outputLowV;
    continuousLogicState = std::max(0.0, std::min(1.0, continuousLogicState));
    const double targetV = outputLowV + continuousLogicState * vScale;

    double linearOffset = 0.0;
    for (size_t k = 0; k < numInputs; ++k) {
        // Use exact analytical derivative so the Newton step remains a true descent direction
        double dVtarget_dvk = dLogicDv[k] * vScale;
        linearOffset += dVtarget_dvk * vInputs[k];

        MnaIndex mInK = MnaIndex::fromNetNode(nodes[k]);
        if (mInK.isValid() && dVtarget_dvk != 0.0) {
            ctx.G.addValue(idx.idx, mInK.idx, -dVtarget_dvk);
        }
    }

    // Include supply sensitivity d(targetV)/d(Vdd) when VDD is ramping below nominal VHIGH
    if (trackSupply && mSupply.isValid() && vSupply > outputLowV) {
        double dLogic_dVdd = 0.0;
        for (size_t k = 0; k < numInputs; ++k) {
            dLogic_dVdd += -0.5 * dLogicDv[k]; // activeThreshV = 0.5 * Vdd -> dThresh/dVdd = 0.5
        }
        double dVtarget_dVdd = continuousLogicState + vScale * dLogic_dVdd;
        linearOffset += dVtarget_dVdd * vSupply;
        ctx.G.addValue(idx.idx, mSupply.idx, -dVtarget_dVdd);
    }

    // Consistent Taylor/Chord RHS ensures exact equilibrium Vout = targetV at convergence
    const double ieq = targetV - linearOffset;

    // 4. Stamp output branch current & series output impedance
    MnaIndex mOut = MnaIndex::fromNetNode(nOut);
    if (mOut.isValid()) {
        ctx.G.addValue(mOut.idx, idx.idx,  1.0);
        ctx.G.addValue(idx.idx,  mOut.idx, 1.0);
    }

    ctx.G.addValue(idx.idx, idx.idx, -outputResistance);
    setSafeRhs(ctx.B, idx, ieq);
}


double BehaviorLogicGateComponent::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    // Determine the active 0-based branch matrix coordinate tracking MnaIndex
    MnaIndex targetIdx = extraIdx.isValid() ? extraIdx : this->assignedExtraRowIdx;

    // Extract the solved logic output branch current via bounds-checked MnaIndex helper
    return getSafeExtraValue(simCtx.state, targetIdx);
}

double BehaviorLogicGateComponent::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.empty()) {
        return 0.0;
    }

    // The output terminal is always mapped to the final NetNode element of the nodes vector
    NetNode nOut = nodes.back();

    // Returns the exact absolute output node voltage relative to Ground (0V)
    return getSafeVoltage(state, nOut);
}

void BehaviorLogicGateComponent::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                                         double omega, const std::vector<double>& dcState,
                                         double ambientTempCelsius) {
    (void)omega;
    (void)B_c; // Independent phasor load adjustments are handled externally by AC source elements
    (void)ambientTempCelsius;

    // 1. Structural Layer Guards: Ensure nodes and extra row references are safely allocated
    if (nodes.empty()) return;

    MnaIndex idx = getAssignedExtraIdx(); // 0-based branch MnaIndex
    if (!idx.isValid()) return;

    size_t minTerminals = (gate == GateType::NOT) ? 2 : 3;
    if (nodes.size() < minTerminals) return;

    NetNode nOut = nodes.back(); // Output pin is mapped to the final NetNode element
    constexpr double kTransitionSharpness = 4.0;

    // Analytical derivative trackers mapping: d(continuousLogicState) / dV_node
    double dLogic_dvA = 0.0;
    double dLogic_dvB = 0.0;

    // 2. Safely sample converged absolute DC node potentials via NetNode getSafeVoltage helper
    if (gate == GateType::NOT) {
        NetNode nIn = nodes[0];
        double vIn = getSafeVoltage(dcState, nIn);

        double tanhArg = kTransitionSharpness * (vIn - thresholdVoltage);
        double tanhVal = std::tanh(tanhArg);
        double sech2 = 1.0 - tanhVal * tanhVal;

        dLogic_dvA = -0.5 * kTransitionSharpness * sech2;
    }
    else {
        NetNode nA = nodes[0];
        NetNode nB = nodes[1];
        double vA = getSafeVoltage(dcState, nA);
        double vB = getSafeVoltage(dcState, nB);

        double tanhArgA = kTransitionSharpness * (vA - thresholdVoltage);
        double tanhArgB = kTransitionSharpness * (vB - thresholdVoltage);

        double tanhValA = std::tanh(tanhArgA);
        double tanhValB = std::tanh(tanhArgB);

        double smoothA = 0.5 * (1.0 + tanhValA);
        double smoothB = 0.5 * (1.0 + tanhValB);

        double sech2A = 1.0 - tanhValA * tanhValA;
        double sech2B = 1.0 - tanhValB * tanhValB;

        double dsmoothA_dvA = 0.5 * kTransitionSharpness * sech2A;
        double dsmoothB_dvB = 0.5 * kTransitionSharpness * sech2B;

        switch (gate) {
            case GateType::AND:
                dLogic_dvA = dsmoothA_dvA * smoothB;
                dLogic_dvB = smoothA * dsmoothB_dvB;
                break;
            case GateType::OR:
                dLogic_dvA = dsmoothA_dvA * (1.0 - smoothB);
                dLogic_dvB = dsmoothB_dvB * (1.0 - smoothA);
                break;
            case GateType::NAND:
                dLogic_dvA = -dsmoothA_dvA * smoothB;
                dLogic_dvB = -smoothA * dsmoothB_dvB;
                break;
            case GateType::NOR:
                dLogic_dvA = -dsmoothA_dvA * (1.0 - smoothB);
                dLogic_dvB = -dsmoothB_dvB * (1.0 - smoothA);
                break;
            case GateType::XOR:
                dLogic_dvA = dsmoothA_dvA * (1.0 - 2.0 * smoothB);
                dLogic_dvB = dsmoothB_dvB * (1.0 - 2.0 * smoothA);
                break;
            case GateType::XNOR:
                dLogic_dvA = -dsmoothA_dvA * (1.0 - 2.0 * smoothB);
                dLogic_dvB = -dsmoothB_dvB * (1.0 - 2.0 * smoothA);
                break;
            default:
                dLogic_dvA = dsmoothA_dvA;
                break;
        }
    }

    // Linearly map the derivatives onto target small-signal transconductance scaling weights
    double vScale = outputHighV - outputLowV;
    double dVtarget_dvA = dLogic_dvA * vScale;
    double dVtarget_dvB = dLogic_dvB * vScale;

    // 3. Translate 1-based NetNodes into 0-based MnaIndices (trapping Ground automatically)
    MnaIndex mOut = MnaIndex::fromNetNode(nOut);
    MnaIndex mInA = MnaIndex::fromNetNode(nodes[0]);

    // 4. Inject Complex Nodal Admittance Stencils using validated 0-based MnaIndices
    if (mOut.isValid()) {
        A_c.addValue(mOut.idx, idx.idx,  std::complex<double>(1.0, 0.0));
        A_c.addValue(idx.idx,  mOut.idx, std::complex<double>(1.0, 0.0));
    }

    // Inject linearized small-signal coupling transconductances into Jacobian columns
    if (mInA.isValid()) {
        A_c.addValue(idx.idx, mInA.idx, std::complex<double>(-dVtarget_dvA, 0.0));
    }
    if (gate != GateType::NOT) {
        MnaIndex mInB = MnaIndex::fromNetNode(nodes[1]);
        if (mInB.isValid()) {
            A_c.addValue(idx.idx, mInB.idx, std::complex<double>(-dVtarget_dvB, 0.0));
        }
    }

    // Output load series resistance phasor coupling coordinate injection
    A_c.addValue(idx.idx, idx.idx, std::complex<double>(-outputResistance, 0.0));
}

void BehaviorLogicGateComponent::allocateRows(int& globalExtraRowCounter) {
    Component::allocateRows(globalExtraRowCounter);
}

void BehaviorLogicGateComponent::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns, MnaIndex extraIdx) const {
    MnaIndex brRow = extraIdx.isValid() ? extraIdx : this->assignedExtraRowIdx;
    if (!brRow.isValid()) return;

    size_t minTerminals = (gate == GateType::NOT) ? 2 : 3;
    if (nodes.size() < minTerminals) return;

    // Dynamically locate the output pin (always the final NetNode element)
    NetNode nOut = nodes.back();
    MnaIndex mOut = MnaIndex::fromNetNode(nOut);

    patterns.push_back({brRow, brRow}); // Diagonal structural branch entry

    if (mOut.isValid()) {
        patterns.push_back({mOut, brRow});
        patterns.push_back({brRow, mOut});
    }

    // Register all input pins (k = 0 .. numInputs - 1) without duplicates
    const size_t numInputs = nodes.size() - 1;
    for (size_t k = 0; k < numInputs; ++k) {
        MnaIndex mInK = MnaIndex::fromNetNode(nodes[k]);
        if (mInK.isValid()) {
            patterns.push_back({brRow, mInK});
        }
    }

    // Register optional live VDD supply rail sensitivity entry
    MnaIndex mSupply = MnaIndex::fromNetNode(supplyNode);
    if (mSupply.isValid()) {
        patterns.push_back({brRow, mSupply});
    }
}


// ============================================================================
// 9. MUTUAL INDUCTANCE (SPICE K-CARD)
// ============================================================================

MutualInductance::MutualInductance(const std::string& name, Inductor* l1, Inductor* l2, double k)
    : Component(name, ComponentType::MUTUAL_INDUCTANCE, {}),
      ind1(l1), ind2(l2), couplingK(k)
{
    if (!ind1 || !ind2) {
        throw std::invalid_argument("MutualInductance [" + name + "] requires two valid Inductor pointers.");
    }
    if (std::abs(couplingK) >= 1.0) {
        throw std::invalid_argument("MutualInductance [" + name + "] coupling k must satisfy |k| < 1.0.");
    }
    double l1Val = std::max(0.0, ind1->getValue());
    double l2Val = std::max(0.0, ind2->getValue());
    mutualM = couplingK * std::sqrt(l1Val * l2Val);
}

void MutualInductance::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                                          MnaIndex extraIdx) const {
    (void)extraIdx;
    if (!ind1 || !ind2) return;

    MnaIndex r1 = ind1->getAssignedExtraIdx();
    MnaIndex r2 = ind2->getAssignedExtraIdx();
    if (!r1.isValid() || !r2.isValid() || r1.idx == r2.idx) return;

    // Register off-diagonal mutual inductance coupling entries between L1 and L2 branch rows
    patterns.push_back({r1, r2});
    patterns.push_back({r2, r1});
}

void MutualInductance::stamp(MnaMatrixContext& ctx) {
    if (!ind1 || !ind2 || ctx.dt <= 0.0 || ctx.orderStep == 0 || std::abs(mutualM) < 1e-24) {
        return; // At DC (orderStep == 0), mutual inductance dI/dt = 0
    }

    MnaIndex r1 = ind1->getAssignedExtraIdx();
    MnaIndex r2 = ind2->getAssignedExtraIdx();
    if (!r1.isValid() || !r2.isValid() || r1.idx == r2.idx) return;
    if (static_cast<size_t>(r1.idx) >= ctx.B.size() || static_cast<size_t>(r2.idx) >= ctx.B.size()) return;

    const double gamma = 2.0 - std::sqrt(2.0);
    const double c1 = (2.0 - gamma) / (1.0 - gamma); // Equals 2.0 / gamma
    const double c2 = 1.0 / (gamma * (1.0 - gamma));

    // Companion transresistance R_mut = 2*M / (gamma * dt) == c1 * M / dt
    double rMut = (2.0 * mutualM) / (gamma * ctx.dt);

    // Stamp symmetric off-diagonal mutual coupling (-R_mut * I_other) matching Inductor::stamp sign
    ctx.G.addValue(r1.idx, r2.idx, -rMut);
    ctx.G.addValue(r2.idx, r1.idx, -rMut);

    double eMut1 = 0.0;
    double eMut2 = 0.0;

    if (ctx.orderStep == 1) {
        // Stage 1 (Trapezoidal gamma * dt): E_mut = -R_mut * I_other,n - M * (dI_other/dt)_n
        eMut1 = -rMut * prevI2 - mutualM * prevDidt2;
        eMut2 = -rMut * prevI1 - mutualM * prevDidt1;
    } else if (ctx.orderStep == 2) {
        // Stage 2 (BDF2 (1 - gamma) * dt): E_mut = -(M / dt) * (c2 * I_other,n+gamma - (c2 - c1) * I_other,n)
        eMut1 = -(mutualM / ctx.dt) * (c2 * midI2 - (c2 - c1) * prevI2);
        eMut2 = -(mutualM / ctx.dt) * (c2 * midI1 - (c2 - c1) * prevI1);
    }

    addSafeRhs(ctx.B, r1, eMut1);
    addSafeRhs(ctx.B, r2, eMut2);
}

void MutualInductance::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                               double omega, const std::vector<double>& dcState,
                               double ambientTempCelsius) {
    (void)B_c;
    (void)dcState;
    (void)ambientTempCelsius;
    if (!ind1 || !ind2 || std::abs(mutualM) < 1e-24) return;

    MnaIndex r1 = ind1->getAssignedExtraIdx();
    MnaIndex r2 = ind2->getAssignedExtraIdx();
    if (!r1.isValid() || !r2.isValid() || r1.idx == r2.idx) return;

    // Stamp -j * omega * M on both coupled branch rows matching Inductor::stampAC
    std::complex<double> negJOmegaM(0.0, -omega * mutualM);
    A_c.addValue(r1.idx, r2.idx, negJOmegaM);
    A_c.addValue(r2.idx, r1.idx, negJOmegaM);
}

void MutualInductance::updateHistory(const MnaMatrixContext& ctx) {
    if (!ind1 || !ind2 || !ctx.currentIterV) return;

    MnaIndex r1 = ind1->getAssignedExtraIdx();
    MnaIndex r2 = ind2->getAssignedExtraIdx();
    if (!r1.isValid() || !r2.isValid()) return;

    double currI1 = getSafeExtraValue(*ctx.currentIterV, r1);
    double currI2 = getSafeExtraValue(*ctx.currentIterV, r2);
    const double gamma = 2.0 - std::sqrt(2.0);

    if (ctx.orderStep == 0 || ctx.dt <= 0.0) {
        prevI1 = midI1 = currI1;
        prevI2 = midI2 = currI2;
        prevDidt1 = prevDidt2 = 0.0;
    } else if (ctx.orderStep == 1) {
        midI1 = currI1;
        midI2 = currI2;
    } else if (ctx.orderStep == 2) {
        const double c1 = (2.0 - gamma) / (1.0 - gamma);
        const double c2 = 1.0 / (gamma * (1.0 - gamma));
        prevDidt1 = (c1 * currI1 - c2 * midI1 + (c2 - c1) * prevI1) / ctx.dt;
        prevDidt2 = (c1 * currI2 - c2 * midI2 + (c2 - c1) * prevI2) / ctx.dt;
        prevI1 = currI1;
        prevI2 = currI2;
    }
}

void MutualInductance::resetState() {
    prevI1 = 0.0; prevI2 = 0.0;
    prevDidt1 = 0.0; prevDidt2 = 0.0;
    midI1 = 0.0; midI2 = 0.0;
    ckPrevI1 = 0.0; ckPrevI2 = 0.0;
    ckPrevDidt1 = 0.0; ckPrevDidt2 = 0.0;
    ckMidI1 = 0.0; ckMidI2 = 0.0;
}

void MutualInductance::saveCheckpoint() {
    ckPrevI1 = prevI1; ckPrevI2 = prevI2;
    ckPrevDidt1 = prevDidt1; ckPrevDidt2 = prevDidt2;
    ckMidI1 = midI1; ckMidI2 = midI2;
}

void MutualInductance::restoreCheckpoint() {
    prevI1 = ckPrevI1; prevI2 = ckPrevI2;
    prevDidt1 = ckPrevDidt1; prevDidt2 = ckPrevDidt2;
    midI1 = ckMidI1; midI2 = ckMidI2;
}

double MutualInductance::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    (void)simCtx;
    (void)extraIdx;
    return 0.0; // Coupled element carries no separate branch variable
}

double MutualInductance::calculateVoltageDrop(const std::vector<double>& state) const {
    (void)state;
    return 0.0;
}

// ============================================================================
// 10. VOLTAGE-CONTROLLED SWITCH (SPICE S-CARD, SMOOTH TANH TRANSITION)
// ============================================================================

VoltageControlledSwitch::VoltageControlledSwitch(const std::string& name,
                                                 const std::vector<NetNode>& nodes,
                                                 double ron,
                                                 double roff,
                                                 double vt,
                                                 double vh)
    : Component(name, ComponentType::VOLTAGE_CONTROLLED_SWITCH, nodes),
      rOn(std::max(1e-6, ron)),
      rOff(std::max(1e-3, roff)),
      vThresh(vt),
      vHyst(std::max(1e-4, std::abs(vh))) {}

void VoltageControlledSwitch::evaluateChannel(double vc, double& gOut, double& dgDvcOut) const {
    const double gOn  = 1.0 / rOn;
    const double gOff = 1.0 / rOff;
    const double gMid = 0.5 * (gOn + gOff);
    const double gAmp = 0.5 * (gOn - gOff);

    const double arg   = std::max(-30.0, std::min(30.0, (vc - vThresh) / vHyst));
    const double th    = std::tanh(arg);
    const double sech2 = 1.0 - th * th;

    gOut     = gMid + gAmp * th;
    dgDvcOut = (gAmp / vHyst) * sech2;
}

void VoltageControlledSwitch::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                                                 MnaIndex extraIdx) const {
    (void)extraIdx;
    if (nodes.size() < 4) return;

    MnaIndex nP  = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex nM  = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex ncP = MnaIndex::fromNetNode(nodes[2]);
    MnaIndex ncM = MnaIndex::fromNetNode(nodes[3]);

    auto addPair = [&](MnaIndex r, MnaIndex c) {
        if (r.isValid() && c.isValid()) patterns.push_back({r, c});
    };

    // Channel conductance block (N+, N-) x (N+, N-)
    addPair(nP, nP); addPair(nP, nM);
    addPair(nM, nP); addPair(nM, nM);

    // Transconductance sensitivity block (N+, N-) x (NC+, NC-)
    addPair(nP, ncP); addPair(nP, ncM);
    addPair(nM, ncP); addPair(nM, ncM);
}

void VoltageControlledSwitch::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 4) return;

    MnaIndex nP  = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex nM  = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex ncP = MnaIndex::fromNetNode(nodes[2]);
    MnaIndex ncM = MnaIndex::fromNetNode(nodes[3]);

    double vSw   = getSafeVoltage(ctx.currentIterV, nodes[0]) - getSafeVoltage(ctx.currentIterV, nodes[1]);
    double vCtrl = getSafeVoltage(ctx.currentIterV, nodes[2]) - getSafeVoltage(ctx.currentIterV, nodes[3]);

    double g = 0.0, dgDvc = 0.0;
    evaluateChannel(vCtrl, g, dgDvc);

    // 1. Channel conductance g
    if (nP.isValid()) ctx.G.addValue(nP.idx, nP.idx,  g);
    if (nM.isValid()) ctx.G.addValue(nM.idx, nM.idx,  g);
    if (nP.isValid() && nM.isValid()) {
        ctx.G.addValue(nP.idx, nM.idx, -g);
        ctx.G.addValue(nM.idx, nP.idx, -g);
    }

    // 2. Nonlinear Newton-Raphson Jacobian gm = (dG/dVc) * (V+ - V-)
    double gm = dgDvc * vSw;
    if (std::abs(gm) > 0.0) {
        if (nP.isValid() && ncP.isValid()) ctx.G.addValue(nP.idx, ncP.idx,  gm);
        if (nP.isValid() && ncM.isValid()) ctx.G.addValue(nP.idx, ncM.idx, -gm);
        if (nM.isValid() && ncP.isValid()) ctx.G.addValue(nM.idx, ncP.idx, -gm);
        if (nM.isValid() && ncM.isValid()) ctx.G.addValue(nM.idx, ncM.idx,  gm);

        // Equivalent Norton current source: I_eq = I(v_k) - g*vSw - gm*vCtrl = -gm*vCtrl
        double iEq = -gm * vCtrl;
        addSafeRhs(ctx.B, nP, -iEq);
        addSafeRhs(ctx.B, nM,  iEq);
    }
}

void VoltageControlledSwitch::stampAC(CsrMatrixComplex& A_c,
                                      std::vector<std::complex<double>>& B_c,
                                      double omega,
                                      const std::vector<double>& dcState,
                                      double ambientTempCelsius) {
    (void)B_c; (void)omega; (void)ambientTempCelsius;
    if (nodes.size() < 4) return;

    MnaIndex nP  = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex nM  = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex ncP = MnaIndex::fromNetNode(nodes[2]);
    MnaIndex ncM = MnaIndex::fromNetNode(nodes[3]);

    double vSw   = getSafeVoltage(dcState, nodes[0]) - getSafeVoltage(dcState, nodes[1]);
    double vCtrl = getSafeVoltage(dcState, nodes[2]) - getSafeVoltage(dcState, nodes[3]);

    double g = 0.0, dgDvc = 0.0;
    evaluateChannel(vCtrl, g, dgDvc);

    std::complex<double> gC(g, 0.0);
    if (nP.isValid()) A_c.addValue(nP.idx, nP.idx,  gC);
    if (nM.isValid()) A_c.addValue(nM.idx, nM.idx,  gC);
    if (nP.isValid() && nM.isValid()) {
        A_c.addValue(nP.idx, nM.idx, -gC);
        A_c.addValue(nM.idx, nP.idx, -gC);
    }

    std::complex<double> gmC(dgDvc * vSw, 0.0);
    if (nP.isValid() && ncP.isValid()) A_c.addValue(nP.idx, ncP.idx,  gmC);
    if (nP.isValid() && ncM.isValid()) A_c.addValue(nP.idx, ncM.idx, -gmC);
    if (nM.isValid() && ncP.isValid()) A_c.addValue(nM.idx, ncP.idx, -gmC);
    if (nM.isValid() && ncM.isValid()) A_c.addValue(nM.idx, ncM.idx,  gmC);
}

double VoltageControlledSwitch::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 2) return 0.0;
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
}

double VoltageControlledSwitch::calculateCurrent(const SimulationContext& simCtx,
                                                 MnaIndex extraIdx) const {
    (void)extraIdx;
    if (nodes.size() < 4) return 0.0;
    double vSw   = getSafeVoltage(simCtx.state, nodes[0]) - getSafeVoltage(simCtx.state, nodes[1]);
    double vCtrl = getSafeVoltage(simCtx.state, nodes[2]) - getSafeVoltage(simCtx.state, nodes[3]);
    double g = 0.0, dgDvc = 0.0;
    evaluateChannel(vCtrl, g, dgDvc);
    return g * vSw;
}

// ============================================================================
// 11. IDEAL 4-TERMINAL TRANSFORMER (1:N TURNS RATIO)
// ============================================================================

IdealTransformer::IdealTransformer(const std::string& name,
                                   const std::vector<NetNode>& nodes,
                                   double nRatio)
    : Component(name, ComponentType::IDEAL_TRANSFORMER, nodes),
      turnsRatio(nRatio) {}

void IdealTransformer::allocateRows(int& globalExtraRowCounter) {
    assignedExtraRowIdx = MnaIndex::fromExtraRow(globalExtraRowCounter);
    globalExtraRowCounter += 1;
}

void IdealTransformer::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                                          MnaIndex extraIdx) const {
    if (nodes.size() < 4) return;
    MnaIndex row = extraIdx.isValid() ? extraIdx : assignedExtraRowIdx;
    if (!row.isValid()) return;

    MnaIndex p1P = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex p1M = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex p2P = MnaIndex::fromNetNode(nodes[2]);
    MnaIndex p2M = MnaIndex::fromNetNode(nodes[3]);

    auto addSym = [&](MnaIndex n) {
        if (n.isValid()) {
            patterns.push_back({n, row});
            patterns.push_back({row, n});
        }
    };
    addSym(p1P);
    addSym(p1M);
    addSym(p2P);
    addSym(p2M);
}

void IdealTransformer::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 4) return;
    MnaIndex row = ctx.assignedExtraIdx.isValid() ? ctx.assignedExtraIdx : assignedExtraRowIdx;
    if (!row.isValid()) return;

    MnaIndex p1P = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex p1M = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex p2P = MnaIndex::fromNetNode(nodes[2]);
    MnaIndex p2M = MnaIndex::fromNetNode(nodes[3]);

    const double N = turnsRatio;

    // KCL contributions of secondary current I2 (where I1 = -N * I2):
    // Primary current leaving P1+ is +N*I2; secondary current leaving P2+ is -I2
    if (p1P.isValid()) {
        ctx.G.addValue(p1P.idx, row.idx,  N);
        ctx.G.addValue(row.idx, p1P.idx,  N);
    }
    if (p1M.isValid()) {
        ctx.G.addValue(p1M.idx, row.idx, -N);
        ctx.G.addValue(row.idx, p1M.idx, -N);
    }
    if (p2P.isValid()) {
        ctx.G.addValue(p2P.idx, row.idx, -1.0);
        ctx.G.addValue(row.idx, p2P.idx, -1.0);
    }
    if (p2M.isValid()) {
        ctx.G.addValue(p2M.idx, row.idx,  1.0);
        ctx.G.addValue(row.idx, p2M.idx,  1.0);
    }
}

void IdealTransformer::stampAC(CsrMatrixComplex& A_c,
                               std::vector<std::complex<double>>& B_c,
                               double omega,
                               const std::vector<double>& dcState,
                               double ambientTempCelsius) {
    (void)B_c; (void)omega; (void)dcState; (void)ambientTempCelsius;
    if (nodes.size() < 4 || !assignedExtraRowIdx.isValid()) return;

    MnaIndex row = assignedExtraRowIdx;
    MnaIndex p1P = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex p1M = MnaIndex::fromNetNode(nodes[1]);
    MnaIndex p2P = MnaIndex::fromNetNode(nodes[2]);
    MnaIndex p2M = MnaIndex::fromNetNode(nodes[3]);

    std::complex<double> nC(turnsRatio, 0.0);
    std::complex<double> oneC(1.0, 0.0);

    if (p1P.isValid()) {
        A_c.addValue(p1P.idx, row.idx,  nC);
        A_c.addValue(row.idx, p1P.idx,  nC);
    }
    if (p1M.isValid()) {
        A_c.addValue(p1M.idx, row.idx, -nC);
        A_c.addValue(row.idx, p1M.idx, -nC);
    }
    if (p2P.isValid()) {
        A_c.addValue(p2P.idx, row.idx, -oneC);
        A_c.addValue(row.idx, p2P.idx, -oneC);
    }
    if (p2M.isValid()) {
        A_c.addValue(p2M.idx, row.idx,  oneC);
        A_c.addValue(row.idx, p2M.idx,  oneC);
    }
}

double IdealTransformer::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 4) return 0.0;
    return getSafeVoltage(state, nodes[2]) - getSafeVoltage(state, nodes[3]);
}

double IdealTransformer::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    MnaIndex row = extraIdx.isValid() ? extraIdx : assignedExtraRowIdx;
    return getSafeExtraValue(simCtx.state, row);
}

// ============================================================================
// 12. CURRENT SOURCE
// ============================================================================
CurrentSource::CurrentSource(const std::string& name, const std::vector<NetNode>& nodes, double i)
    : Component(name, ComponentType::CURRENT_SOURCE, nodes), value(i) {}

void CurrentSource::setAcParameters(double mag, double phase) {
    acMagnitude = mag;
    acPhase = phase;
}

void CurrentSource::setPwlPoints(std::vector<std::pair<double, double>> points) {
    sourceType = SourceType::PWL;
    isPulse = false;
    std::sort(points.begin(), points.end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });
    pwlPoints = std::move(points);
    if (!pwlPoints.empty() && value == 0.0) {
        value = pwlPoints.front().second;
    }
}

double CurrentSource::evaluateCurrentAtTime(double t, bool isDcOperatingPoint) const {
    constexpr double PI = 3.14159265358979323846;
    if (isDcOperatingPoint || t < 0.0) {
        return value;
    }

    SourceType activeType = getSourceType();
    if (activeType == SourceType::DC || activeType == SourceType::AC) {
        return value;
    }

    if (activeType == SourceType::PULSE) {
        if (t <= pulseTd) return pulseI1;
        double tRel = std::fmod(t - pulseTd, pulsePer);
        if (tRel < pulseTr) {
            return pulseI1 + (pulseI2 - pulseI1) * (tRel / pulseTr);
        }
        if (tRel < pulseTr + pulsePw) {
            return pulseI2;
        }
        if (tRel < pulseTr + pulsePw + pulseTf) {
            double fallElapsed = tRel - (pulseTr + pulsePw);
            return pulseI2 + (pulseI1 - pulseI2) * (fallElapsed / pulseTf);
        }
        return pulseI1;
    }

    if (activeType == SourceType::SIN) {
        if (t <= sin.td) {
            return sin.vo + sin.va * std::sin(sin.phaseDeg * (PI / 180.0));
        }
        double dt = t - sin.td;
        double env = (sin.theta != 0.0) ? std::exp(-dt * sin.theta) : 1.0;
        return sin.vo + sin.va * env * std::sin(2.0 * PI * sin.freq * dt + sin.phaseDeg * (PI / 180.0));
    }

    if (activeType == SourceType::EXP) {
        if (t <= exp.td1) return exp.v1;
        double rise = (exp.v2 - exp.v1) * (1.0 - std::exp(-(t - exp.td1) / exp.tau1));
        if (t <= exp.td2) return exp.v1 + rise;
        double fall = (exp.v1 - exp.v2) * (1.0 - std::exp(-(t - exp.td2) / exp.tau2));
        return exp.v1 + rise + fall;
    }

    if (activeType == SourceType::SFFM) {
        return sffm.vo + sffm.va * std::sin(2.0 * PI * sffm.fc * t + sffm.mdi * std::sin(2.0 * PI * sffm.fs * t));
    }

    if (activeType == SourceType::AM) {
        if (t < am.td) return 0.0;
        double dt = t - am.td;
        return am.sa * (am.oc + std::sin(2.0 * PI * am.fm * dt)) * std::sin(2.0 * PI * am.fc * dt);
    }

    if (activeType == SourceType::PWL && !pwlPoints.empty()) {
        if (t <= pwlPoints.front().first) return pwlPoints.front().second;
        if (t >= pwlPoints.back().first)  return pwlPoints.back().second;
        for (size_t i = 0; i + 1 < pwlPoints.size(); ++i) {
            const auto& p0 = pwlPoints[i];
            const auto& p1 = pwlPoints[i + 1];
            if (t >= p0.first && t <= p1.first) {
                double span = p1.first - p0.first;
                if (span <= 1e-30) return p1.second;
                return p0.second + (p1.second - p0.second) * ((t - p0.first) / span);
            }
        }
    }

    return value;
}

double CurrentSource::getNextBreakpoint(double t) const {
    const double eps = 1e-15;
    SourceType activeType = getSourceType();

    if (activeType == SourceType::PULSE) {
        if (t < pulseTd - eps) return pulseTd;
        double k = std::floor((t - pulseTd) / pulsePer);
        if (k < 0.0) k = 0.0;
        for (int cyc = 0; cyc < 2; ++cyc) {
            double base = pulseTd + (k + cyc) * pulsePer;
            double corners[4] = {
                base,
                base + pulseTr,
                base + pulseTr + pulsePw,
                base + pulseTr + pulsePw + pulseTf
            };
            for (double c : corners) {
                if (c > t + eps) return c;
            }
        }
    } else if (activeType == SourceType::PWL) {
        for (const auto& pt : pwlPoints) {
            if (pt.first > t + eps) return pt.first;
        }
    } else if (activeType == SourceType::EXP) {
        if (t < exp.td1 - eps) return exp.td1;
        if (t < exp.td2 - eps) return exp.td2;
    } else if (activeType == SourceType::SIN && sin.td > t + eps) {
        return sin.td;
    } else if (activeType == SourceType::AM && am.td > t + eps) {
        return am.td;
    }

    return std::numeric_limits<double>::infinity();
}

void CurrentSource::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                                       MnaIndex extraIdx) const {
    (void)patterns;
    (void)extraIdx;
}

void CurrentSource::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 2) return;
    bool isDcOp = (ctx.orderStep == 0);
    double curr = evaluateCurrentAtTime(ctx.time, isDcOp);

    // Positive SPICE current flows from nodes[0] (N+) to nodes[1] (N-)
    MnaIndex idxPos = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex idxNeg = MnaIndex::fromNetNode(nodes[1]);
    addSafeRhs(ctx.B, idxPos, -curr);
    addSafeRhs(ctx.B, idxNeg,  curr);
}

void CurrentSource::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                            double omega, const std::vector<double>& dcState,
                            double ambientTempCelsius) {
    (void)A_c; (void)omega; (void)dcState; (void)ambientTempCelsius;
    if (nodes.size() < 2 || acMagnitude == 0.0) return;

    constexpr double PI = 3.14159265358979323846;
    double rad = acPhase * (PI / 180.0);
    std::complex<double> phasor = std::polar(acMagnitude, rad);

    MnaIndex idxPos = MnaIndex::fromNetNode(nodes[0]);
    MnaIndex idxNeg = MnaIndex::fromNetNode(nodes[1]);
    addSafeRhs(B_c, idxPos, -phasor);
    addSafeRhs(B_c, idxNeg,  phasor);
}

double CurrentSource::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 2) return 0.0;
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
}

double CurrentSource::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    (void)extraIdx;
    bool isDcOp = (simCtx.orderStep == 0);
    return evaluateCurrentAtTime(simCtx.time, isDcOp);
}


