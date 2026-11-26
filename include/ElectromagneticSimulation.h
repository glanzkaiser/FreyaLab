#pragma once

#include "freyalab/KLU.h"
#include "freyalab/math.h"
#include <complex>
#include <string>
#include <vector>

enum class EmStructurePreset {
    ACTIVE_SCHEMATIC_PCB,  // Live copper traces & components from FreyaLab schematic
    IMPORTED_LAYOUT_FILE,  // External .kicad_pcb / .gbr / .gds physical layout
    PATCH_ARRAY_62GHZ,     // 2x4 Microstrip Patch Antenna Array
    RADIAL_POWER_DIVIDER,  // 5-Port Coaxial Radial Power Divider
    PHASED_ARRAY_GRID      // 4x6 Beam-Steering Phased Array
};

struct EmFrequencyPoint {
    double frequencyHz = 0.0;
    std::complex<double> s11{0.0, 0.0};
    std::complex<double> zIn{50.0, 0.0};
    std::vector<std::vector<std::complex<double>>> sMatrix; // Full NxN S-parameter matrix
};

struct EmTraceSegment {
    double u1 = 0.0, v1 = 0.0; // Normalized [0, 1] start coordinate
    double u2 = 0.0, v2 = 0.0; // Normalized [0, 1] end coordinate
    double voltageV = 0.0;     // Solved MNA node voltage on this net
    int metalLayerIdx = 0;     // Target conductor layer in 3D stackup (0 = top signal layer)
};

struct EmComponentPad {
    std::string name;
    double u = 0.5, v = 0.5;   // Normalized [0, 1] center coordinate
    double voltageV = 0.0;     // Terminal/drop voltage
    double currentA = 0.0;     // Branch current
    bool isSource = false;     // True for V_Source / AC_Source ports
    int metalLayerIdx = 0;     // Target conductor layer in 3D stackup
};

// 3D Stackup Dielectric / Conductor Layer Definition
struct EmStackupLayer {
    std::string name = "Dielectric";
    double thicknessMm = 0.254;
    double er = 2.2;
    double lossTangent = 0.0009;
    double sigmaSm = 0.0;        // Non-zero for lossy bulk Si or dielectric loss
    int zSubdivisions = 2;       // Number of 3D brick elements along Z in this layer
    bool hasGroundPlane = false; // PEC ground plane on bottom face of this layer
};

// 3D Vertical Via / TSV / Solder-Bump Interconnect
struct EmVerticalVia {
    std::string netName;
    double u = 0.5, v = 0.5;   // Normalized [0, 1] XY coordinate
    double radiusMm = 0.15;
    int startZCell = 0;        // Bottom Z-cell index
    int endZCell = 1;          // Top Z-cell index (inclusive)
};

// Multi-Port Lumped / Wave Excitation Port
struct EmLumpedPort {
    int portNumber = 1;        // 1-based port index (Port 1, Port 2, ...)
    double u = 0.25, v = 0.5;  // Normalized [0, 1] XY location
    double z0Ohms = 50.0;      // Reference port impedance
    double phaseDeg = 0.0;     // Excitation phase for array steering
    double amplitude = 1.0;    // Excitation weight
    int bottomZCell = 0;       // Reference plane Z-cell
    int topZCell = 1;          // Signal terminal Z-cell
};

struct EmCircuitCouplingData {
    double sourceVoltageV = 5.0;
    double equivalentLoadOhms = 50.0;
    double totalDissipatedPowerW = 0.0;
    std::vector<EmComponentPad> pads;
    std::vector<EmTraceSegment> traces;

    // Optional explicit 3D vias and multi-port definitions
    std::vector<EmVerticalVia> vias;
    std::vector<EmLumpedPort> ports;

    // Electro-Thermal -> EM coupling: Layer-0 die temperature field T(x,y) in Kelvin
    int thermalNx = 0;
    int thermalNy = 0;
    double ambientTempK = 300.15;
    std::vector<double> thermalMapK;

    // External CAD Layout Override (KiCad / Gerber / GDSII)
    bool hasExternalLayoutMask = false;
    std::vector<double> externalCopperMask;
};

struct EmSimulationConfig {
    EmStructurePreset preset = EmStructurePreset::ACTIVE_SCHEMATIC_PCB;
    int nx = 40;
    int ny = 30;
    int nz = 6;                       // 3D Z-cells (Substrate + Airbox + 3D UPML)
    int pmlLayers = 2;                // 3D Uniaxial PML absorbing boundary thickness (cells)
    double frequencyGHz = 62.0;       // Operating frequency (GHz)
    double substrateEr = 2.2;         // Rogers RT/duroid 5880 permittivity
    double lossTangent = 0.0009;      // Dielectric loss tangent
    double substrateThickMm = 0.254;  // Substrate thickness (mm)
    double airboxHeightMm = 1.20;     // Radiation airbox height above top metal (mm)
    double boardWidthMm = 18.0;       // Physical X dimension (mm)
    double boardHeightMm = 14.0;      // Physical Y dimension (mm)
    double beamSteerThetaDeg = 0.0;   // Phased-array elevation steering angle
    double beamSteerPhiDeg = 0.0;     // Phased-array azimuth steering angle
    int adaptivePasses = 2;           // Adaptive mesh refinement passes

    // Optional custom N-layer stackup (if empty, auto-builds Ground -> Substrate -> Signal -> Airbox)
    std::vector<EmStackupLayer> stackup;
};

struct EmFarFieldSample {
    double thetaDeg = 0.0;
    double phiDeg = 0.0;
    double gainLinear = 0.0;
    double gainDb = -40.0;
};

struct EmSimulationResult {
    bool converged = false;
    int activeUnknowns = 0;           // Total 3D Nédélec edge DOFs (Ex + Ey + Ez)
    int adaptivePassCount = 0;
    double maxEFieldVm = 0.0;
    double s11Db = -15.0;
    double s21Db = -40.0;             // Forward transmission when >= 2 ports exist
    double realizedGainDb = 0.0;
    double radiationEfficiencyDb = -0.43;
    double totalEfficiencyDb = -0.56;
    double thermalOhmicLossDb = 0.0;  // Temperature-induced copper ohmic loss (<= 0.0 dB)

    // Full multi-port S-parameter matrix [numPorts x numPorts]
    std::vector<std::vector<std::complex<double>>> sMatrix;

    // Top-metal plane |E| slice [nx * ny] & conductor mask for backward-compatible UI overlays
    std::vector<double> surfaceEFieldVm;
    std::vector<double> conductorMask;

    // Full 3D volumetric |E| field [nx * ny * nz]
    std::vector<double> volumeEFieldVm;

    int nTheta = 28;
    int nPhi = 48;
    std::vector<EmFarFieldSample> farFieldGrid;
};

class ElectromagneticSimulator {
public:
    explicit ElectromagneticSimulator(const EmSimulationConfig& cfg = EmSimulationConfig{});

    // Solves full-wave 3D Vector Curl-Curl Nédélec Edge-FEM with 3D UPML & Multi-Port [S]
    EmSimulationResult runFullWaveAnalysis(const EmCircuitCouplingData& coupling = EmCircuitCouplingData{});

    // Exports 1-port S11 parameter in Touchstone (.s1p) format
    bool exportTouchstoneS1p(const std::string& filename) const;

    // Exports full N-port [S] matrix across broadband sweep in Touchstone (.sNp) format
    bool exportTouchstoneSnp(const std::string& filename) const;

    const EmSimulationConfig& getConfig() const { return config; }
    void setConfig(const EmSimulationConfig& newCfg) { config = newCfg; }

    // Sweeps [startHz, stopHz] to build a broadband S11(f) / Zin(f) back-annotation table
    void buildBroadbandS11Table(double startHz, double stopHz, int points,
                                const EmCircuitCouplingData& coupling = EmCircuitCouplingData{});

    // Returns interpolated complex port admittance Y_em(omega) = 1 / Z_in(omega)
    std::complex<double> evaluatePortAdmittance(double omega, double z0 = 50.0) const;

    const std::vector<EmFrequencyPoint>& getBroadbandTable() const { return s11Table; }

private:
    EmSimulationConfig config;
    std::complex<double> lastS11{0.0, 0.0};
    std::vector<std::vector<std::complex<double>>> lastSMatrix;
    std::vector<EmFrequencyPoint> s11Table;

    struct ResolvedPortEdge {
        int portIdx = 0;
        double z0Ohms = 50.0;
        double lengthM = 1e-4;
        std::complex<double> excitationWeight{1.0, 0.0};
        std::vector<int> ezEdgeDofs; // Vertical Ez edges spanning port gap
    };

    static double pointToSegmentDistance(double px, double py,
                                         double x1, double y1,
                                         double x2, double y2);

    // Preserved 2D planar surface mask & excitation generator
    void buildGeometryAndPorts(const EmCircuitCouplingData& coupling,
                               std::vector<double>& erGrid,
                               std::vector<double>& sigmaGrid,
                               std::vector<double>& condMask,
                               std::vector<std::complex<double>>& portExcitation) const;

    // Extrudes planar masks, 3D stackups, vertical vias, and multi-ports onto 3D Nédélec brick edges
    void build3DStackupAndPorts(
        const EmCircuitCouplingData& coupling,
        int nx, int ny, int nz,
        const std::vector<double>& dzList,
        int substrateTopZNode,
        const std::vector<double>& topErGrid,
        const std::vector<double>& topSigmaGrid,
        const std::vector<double>& topCondMask,
        const std::vector<std::complex<double>>& topPortExcitation,
        std::vector<double>& cellEr,
        std::vector<double>& cellTanD,
        std::vector<double>& cellSigma,
        std::vector<bool>& isPecEdge,
        std::vector<ResolvedPortEdge>& resolvedPorts,
        std::vector<std::complex<double>>& volumeCurrentRhs) const;

    // Assembles 3D Curl-Curl + Mass complex CSR system with 3D Uniaxial PML
    void assemble3DEdgeFemSystem(
        double freqHz,
        int nx, int ny, int nz,
        double dx, double dy,
        const std::vector<double>& dzList,
        const std::vector<double>& cellEr,
        const std::vector<double>& cellTanD,
        const std::vector<double>& cellSigma,
        const std::vector<bool>& isPecEdge,
        const std::vector<ResolvedPortEdge>& ports,
        const std::vector<std::complex<double>>& volumeCurrentRhs,
        double adaptScale,
        CsrMatrixComplex& outA,
        std::vector<std::vector<std::complex<double>>>& outPortRhs) const;

    // Closed 3D Huygens equivalence surface near-to-far-field transformer & thermal ohmic loss evaluator
    void computeFarFieldHuygens3D(const std::vector<std::complex<double>>& edgeDofs,
                                  int nx, int ny, int nz,
                                  double dx, double dy,
                                  const std::vector<double>& dzList,
                                  const std::vector<double>& condMask,
                                  const std::vector<double>& sigmaGrid,
                                  EmSimulationResult& outResult) const;

};

