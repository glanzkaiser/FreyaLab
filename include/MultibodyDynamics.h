// MultibodyDynamics.h
#pragma once

#include "freyalab/Netlist.h"
#include <string>
#include <vector>

namespace freyalab {

enum class MultibodyMechanismPreset {
    FLEXIBLE_ROBOT_ARM_2DOF = 0, // 2-link articulated arm with flexible distal boom
    VOICE_COIL_GIMBAL_STAGE = 1, // Precision optical/wafer voice-coil flexure stage
    MEMS_MICRO_ACTUATOR_LINK= 2  // High-speed micro-linkage mechanism
};

struct MultibodyDynamicsConfig {
    MultibodyMechanismPreset preset = MultibodyMechanismPreset::FLEXIBLE_ROBOT_ARM_2DOF;

    // Link 1 (Rigid Base Link) & Link 2 (Flexible Distal Link) Geometry
    double link1LengthM       = 0.35;   // Base link length L1 [m]
    double link2LengthM       = 0.30;   // Flexible distal link length L2 [m]
    double link1MassKg        = 1.80;   // Link 1 mass [kg]
    double link2MassKg        = 0.65;   // Link 2 mass [kg]
    double tipPayloadKg       = 0.25;   // End-effector payload mass [kg]
    double flexuralRigidityEI = 18.5;   // Link 2 bending stiffness E*I [N*m^2]
    double modalDampingRatio  = 0.025;  // Structural damping ratio zeta

    // Electromechanical Motor & Trajectory Control
    double motorTorqueConstKt = 0.45;   // Motor torque constant Kt [N*m/A]
    double motorCurrentAmp    = 2.2;    // Commanded motor current [A]
    double jointDampingNms    = 0.12;   // Viscous joint friction [N*m*s/rad]
    double targetAngle1Deg    = 45.0;   // Joint 1 target setpoint [deg]
    double targetAngle2Deg    = -30.0;  // Joint 2 target setpoint [deg]
    double durationSec        = 1.5;    // Simulation horizon [s]
    double dtSec              = 0.002;  // RK4 integration step [s]
    int coupledMotorNodeId    = -1;     // Optional Netlist node ID driving motor current
};

struct MultibodyDynamicsResult {
    bool converged = false;

    double finalJoint1Deg         = 0.0; // Final Link 1 angle [deg]
    double finalJoint2Deg         = 0.0; // Final Link 2 angle [deg]
    double peakTipVibrationMm     = 0.0; // Peak elastic bending deflection at tip [mm]
    double residualTipVibrationMm = 0.0; // Settling elastic vibration at t = durationSec [mm]
    double peakMotorTorqueNm      = 0.0; // Peak actuator torque [N*m]
    double firstFlexFreqHz        = 0.0; // Fundamental clamped-free bending mode f1 [Hz]
    double endEffectorXM          = 0.0; // Final tip X coordinate [m]
    double endEffectorYM          = 0.0; // Final tip Y coordinate [m]

    // Time-series kinematic & flexible modal histories
    std::vector<double> timeSec;
    std::vector<double> joint1AngleDeg;
    std::vector<double> joint2AngleDeg;
    std::vector<double> tipElasticDeflectionMm;
    std::vector<double> motorTorqueNm;
    std::vector<double> tipTrajectoryXM;
    std::vector<double> tipTrajectoryYM;
};

class MultibodyDynamicsSolver {
private:
    MultibodyDynamicsConfig config;

public:
    explicit MultibodyDynamicsSolver(const MultibodyDynamicsConfig& cfg = MultibodyDynamicsConfig{});

    void setConfig(const MultibodyDynamicsConfig& cfg) { config = cfg; }
    const MultibodyDynamicsConfig& getConfig() const { return config; }

    MultibodyDynamicsResult solve(const Netlist* coupledNetlist = nullptr) const;
};

} // namespace freyalab

