// MultibodyDynamics.cpp
#include "freyalab/MultibodyDynamics.h"
#include <algorithm>
#include <array>
#include <cmath>

namespace freyalab {

namespace {
constexpr double MBD_PI = 3.14159265358979323846;
} // namespace

MultibodyDynamicsSolver::MultibodyDynamicsSolver(const MultibodyDynamicsConfig& cfg) : config(cfg) {}

MultibodyDynamicsResult MultibodyDynamicsSolver::solve(const Netlist* coupledNetlist) const {
    MultibodyDynamicsResult res;

    const double L1   = std::max(0.01, config.link1LengthM);
    const double L2   = std::max(0.01, config.link2LengthM);
    const double m1   = std::max(0.01, config.link1MassKg);
    const double m2   = std::max(0.01, config.link2MassKg);
    const double mTip = std::max(0.0,  config.tipPayloadKg);
    const double EI   = std::max(1e-4, config.flexuralRigidityEI);
    const double zeta = std::clamp(config.modalDampingRatio, 0.001, 0.5);

    // Couple motor current from Netlist node voltage / 1 Ohm sense or configured current
    double iMotorMax = config.motorCurrentAmp;
    if (coupledNetlist && config.coupledMotorNodeId > 0 && !coupledNetlist->getCurrentState().empty()) {
        double vSense = getSafeVoltage(coupledNetlist->getCurrentState(), NetNode{config.coupledMotorNodeId});
        if (std::abs(vSense) > 1e-6) {
            iMotorMax = vSense;
        }
    }

    // Fundamental Euler-Bernoulli cantilever mode on Link 2 with tip payload mass:
    // k_modal = 3 * EI / L2^3, m_modal = 0.2427 * m2 + mTip
    const double kModal = (3.0 * EI) / (L2 * L2 * L2);
    const double mModal = 0.2427 * m2 + mTip;
    const double omegaFlex = std::sqrt(kModal / std::max(1e-6, mModal));
    const double cModal = 2.0 * zeta * std::sqrt(kModal * mModal);
    res.firstFlexFreqHz = omegaFlex / (2.0 * MBD_PI);

    // Inertial parameters for 2-link manipulator
    const double lc1 = 0.5 * L1;
    const double lc2 = 0.5 * L2;
    const double I1  = (m1 * L1 * L1) / 12.0;
    const double I2  = (m2 * L2 * L2) / 12.0;

    const double th1Ref = config.targetAngle1Deg * (MBD_PI / 180.0);
    const double th2Ref = config.targetAngle2Deg * (MBD_PI / 180.0);

    // PD controller gains tuned to actuator torque limit Kt * I_max
    const double tauLimit = std::max(0.05, std::abs(config.motorTorqueConstKt * iMotorMax));
    const double kp1 = std::min(18.0, tauLimit / std::max(0.15, std::abs(th1Ref) + 0.2));
    const double kd1 = 2.2 * std::sqrt(kp1 * (I1 + m1 * lc1 * lc1 + (m2 + mTip) * L1 * L1));
    const double kp2 = 0.65 * kp1;
    const double kd2 = 1.8 * std::sqrt(kp2 * (I2 + m2 * lc2 * lc2 + mTip * L2 * L2));

    // State vector y = [th1, th2, qFlex, dth1, dth2, dqFlex]
    using StateVec = std::array<double, 6>;
    StateVec y{ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };

    auto evalRhs = [&](const StateVec& s, double& outTau1) -> StateVec {
        double th1 = s[0], th2 = s[1], qF = s[2];
        double w1  = s[3], w2  = s[4], vF = s[5];

        // 2x2 Rigid-link inertia matrix M(th2)
        double c2 = std::cos(th2);
        double s2 = std::sin(th2);
        double alpha = I1 + I2 + m1 * lc1 * lc1 + m2 * (L1 * L1 + lc2 * lc2) + mTip * (L1 * L1 + L2 * L2);
        double beta  = (m2 * L1 * lc2 + mTip * L1 * L2);
        double delta = I2 + m2 * lc2 * lc2 + mTip * L2 * L2;

        double m11 = alpha + 2.0 * beta * c2;
        double m12 = delta + beta * c2;
        double m22 = delta;

        // Coriolis & centrifugal terms
        double hCor = -beta * s2;
        double c1Term = hCor * (2.0 * w1 * w2 + w2 * w2);
        double c2Term = -hCor * (w1 * w1);

        // Saturated electromechanical motor torques
        double tau1 = std::clamp(kp1 * (th1Ref - th1) - kd1 * w1, -tauLimit, tauLimit) - config.jointDampingNms * w1;
        double tau2 = std::clamp(kp2 * (th2Ref - th2) - kd2 * w2, -0.6 * tauLimit, 0.6 * tauLimit) - 0.5 * config.jointDampingNms * w2;
        outTau1 = tau1;

        double rhs1 = tau1 - c1Term;
        double rhs2 = tau2 - c2Term;
        double detM = std::max(1e-8, m11 * m22 - m12 * m12);
        double a1   = ( m22 * rhs1 - m12 * rhs2) / detM;
        double a2   = (-m12 * rhs1 + m11 * rhs2) / detM;

        // Inertial coupling of angular acceleration onto flexible tip deflection qF
        double fInertial = -(0.382 * m2 * L2 + mTip * L2) * (a1 + a2) - 0.5 * mTip * L1 * s2 * (w1 * w1);
        double aFlex = (fInertial - cModal * vF - kModal * qF) / std::max(1e-6, mModal);

        return StateVec{ w1, w2, vF, a1, a2, aFlex };
    };

    const int nSteps = std::max(10, static_cast<int>(std::ceil(config.durationSec / std::max(1e-5, config.dtSec))));
    const double dt  = config.durationSec / static_cast<double>(nSteps);

    res.timeSec.reserve(nSteps + 1);
    res.joint1AngleDeg.reserve(nSteps + 1);
    res.joint2AngleDeg.reserve(nSteps + 1);
    res.tipElasticDeflectionMm.reserve(nSteps + 1);
    res.motorTorqueNm.reserve(nSteps + 1);
    res.tipTrajectoryXM.reserve(nSteps + 1);
    res.tipTrajectoryYM.reserve(nSteps + 1);

    for (int step = 0; step <= nSteps; ++step) {
        double tNow = step * dt;
        double tauNow = 0.0;
        evalRhs(y, tauNow);

        double th1 = y[0], th2 = y[1], qF = y[2];
        double th12 = th1 + th2;
        // Forward kinematics including transverse elastic tip deflection qF
        double xTip = L1 * std::cos(th1) + L2 * std::cos(th12) - qF * std::sin(th12);
        double yTip = L1 * std::sin(th1) + L2 * std::sin(th12) + qF * std::cos(th12);

        res.timeSec.push_back(tNow);
        res.joint1AngleDeg.push_back(th1 * (180.0 / MBD_PI));
        res.joint2AngleDeg.push_back(th2 * (180.0 / MBD_PI));
        res.tipElasticDeflectionMm.push_back(qF * 1e3);
        res.motorTorqueNm.push_back(tauNow);
        res.tipTrajectoryXM.push_back(xTip);
        res.tipTrajectoryYM.push_back(yTip);

        res.peakTipVibrationMm = std::max(res.peakTipVibrationMm, std::abs(qF) * 1e3);
        res.peakMotorTorqueNm  = std::max(res.peakMotorTorqueNm, std::abs(tauNow));
        res.finalJoint1Deg     = th1 * (180.0 / MBD_PI);
        res.finalJoint2Deg     = th2 * (180.0 / MBD_PI);
        res.residualTipVibrationMm = std::abs(qF) * 1e3;
        res.endEffectorXM      = xTip;
        res.endEffectorYM      = yTip;

        if (step == nSteps) break;

        // 4th-Order Runge-Kutta (RK4) step
        double dummyTau = 0.0;
        StateVec k1 = evalRhs(y, dummyTau);
        StateVec y2, y3, y4;
        for (int i = 0; i < 6; ++i) y2[i] = y[i] + 0.5 * dt * k1[i];
        StateVec k2 = evalRhs(y2, dummyTau);
        for (int i = 0; i < 6; ++i) y3[i] = y[i] + 0.5 * dt * k2[i];
        StateVec k3 = evalRhs(y3, dummyTau);
        for (int i = 0; i < 6; ++i) y4[i] = y[i] + dt * k3[i];
        StateVec k4 = evalRhs(y4, dummyTau);

        for (int i = 0; i < 6; ++i) {
            y[i] += (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
    }

    res.converged = true;
    return res;
}

} // namespace freyalab
