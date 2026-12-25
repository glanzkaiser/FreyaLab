// StopOpticsSolver.h
#pragma once

#include "freyalab/ElectroMechanical.h"
#include "freyalab/ElectroThermal.h"
#include <string>
#include <vector>

namespace freyalab {

enum class OpticalElementType {
    REFLECTIVE_MIRROR_SI   = 0, // Reflective Silicon / Zerodur mirror (OPD = 2 * dz)
    TRANSMISSIVE_LENS_FUSED= 1, // Transmissive Fused Silica lens (n = 1.444, dn/dT = 1e-5/K)
    TRANSMISSIVE_SI_OPTIC  = 2  // Infrared Silicon / Ge optic (n = 3.476, dn/dT = 1.86e-4/K)
};

struct StopOpticsConfig {
    OpticalElementType elementType = OpticalElementType::REFLECTIVE_MIRROR_SI;
    int pupilGridSize      = 48;     // NxN pupil sampling grid
    double wavelengthNm    = 632.8;  // Inspection wavelength [nm] (HeNe 632.8 nm or 1550 nm)
    double apertureDiamMm  = 25.0;   // Clear optical aperture diameter [mm]
    double thicknessMm     = 3.0;    // Element thickness [mm]
    double fNumber         = 4.0;    // Optical system f/# for MTF cutoff
    double refTempK        = 300.15; // Reference stress-free temperature [K]
    bool removePistonTilt  = true;   // Subtract alignment Piston/Tip/Tilt before computing RMS WFE
};

struct ZernikeTerm {
    int nollIndex = 1;
    std::string name;
    double coeffWaves = 0.0; // Coefficient in waves (lambda)
};

struct StopOpticsResult {
    bool converged = false;

    double pvWavefrontWaves   = 0.0; // Peak-to-Valley OPD [waves]
    double rmsWavefrontWaves  = 0.0; // RMS wavefront error [waves]
    double strehlRatio        = 1.0; // Maréchal / PSF Strehl ratio in [0, 1]
    double thermalFocalShiftUm= 0.0; // Defocus-induced focal shift [um]
    double maxTempDeltaK      = 0.0; // Peak temperature excursion across aperture [K]
    double maxSurfaceSagUm    = 0.0; // Peak mechanical surface sag [um]

    std::vector<ZernikeTerm> zernikeCoeffs;

    // 2D Pupil OPD map [pupilGridSize * pupilGridSize] in waves (0 outside unit circle)
    int pupilGridSize = 0;
    std::vector<double> opdPupilWaves;
    std::vector<bool> pupilMask;

    // 1D Modulation Transfer Function (MTF) curve (32 spatial frequency points)
    std::vector<double> spatialFreqLpMm;
    std::vector<double> mtfDiffractionLimit;
    std::vector<double> mtfAberrated;
};

class StopOpticsSolver {
private:
    StopOpticsConfig config;
    static double evalZernikeNoll(int nollIdx, double rho, double theta);

public:
    explicit StopOpticsSolver(const StopOpticsConfig& cfg = StopOpticsConfig{});

    void setConfig(const StopOpticsConfig& cfg) { config = cfg; }
    const StopOpticsConfig& getConfig() const { return config; }

    // Couples structural displacement field (dz) and thermal slice (T_K) into optical OPD & MTF
    StopOpticsResult solve(const std::vector<double>& thermalSliceK,
                           int thermalNx,
                           int thermalNy,
                           const ElectroMechanicalResult* mechRes = nullptr) const;
};

} // namespace freyalab

