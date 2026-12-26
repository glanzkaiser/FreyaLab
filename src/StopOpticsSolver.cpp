// StopOpticsSolver.cpp
#include "freyalab/StopOpticsSolver.h"
#include <algorithm>
#include <cmath>

namespace freyalab {

namespace {
constexpr double STOP_PI = 3.14159265358979323846;

double sampleBilinear2D(const std::vector<double>& grid, int nx, int ny, double u, double v) {
    if (grid.empty() || nx <= 0 || ny <= 0) return 0.0;
    double fx = std::clamp(u, 0.0, 1.0) * static_cast<double>(nx - 1);
    double fy = std::clamp(v, 0.0, 1.0) * static_cast<double>(ny - 1);
    int x0 = static_cast<int>(std::floor(fx));
    int y0 = static_cast<int>(std::floor(fy));
    int x1 = std::min(nx - 1, x0 + 1);
    int y1 = std::min(ny - 1, y0 + 1);
    double tx = fx - x0;
    double ty = fy - y0;

    double v00 = grid[y0 * nx + x0];
    double v10 = grid[y0 * nx + x1];
    double v01 = grid[y1 * nx + x0];
    double v11 = grid[y1 * nx + x1];
    return (1.0 - ty) * ((1.0 - tx) * v00 + tx * v10) +
           ty         * ((1.0 - tx) * v01 + tx * v11);
}
} // namespace

StopOpticsSolver::StopOpticsSolver(const StopOpticsConfig& cfg) : config(cfg) {}

double StopOpticsSolver::evalZernikeNoll(int j, double r, double th) {
    const double r2 = r * r;
    const double r3 = r2 * r;
    const double r4 = r2 * r2;
    switch (j) {
        case 1:  return 1.0;                                                  // Piston
        case 2:  return 2.0 * r * std::cos(th);                               // Tip (X-Tilt)
        case 3:  return 2.0 * r * std::sin(th);                               // Tilt (Y-Tilt)
        case 4:  return std::sqrt(3.0) * (2.0 * r2 - 1.0);                    // Defocus
        case 5:  return std::sqrt(6.0) * r2 * std::sin(2.0 * th);             // Oblique Astigmatism
        case 6:  return std::sqrt(6.0) * r2 * std::cos(2.0 * th);             // Vertical Astigmatism
        case 7:  return std::sqrt(8.0) * (3.0 * r3 - 2.0 * r) * std::sin(th); // Vertical Coma
        case 8:  return std::sqrt(8.0) * (3.0 * r3 - 2.0 * r) * std::cos(th); // Horizontal Coma
        case 9:  return std::sqrt(8.0) * r3 * std::sin(3.0 * th);             // Vertical Trefoil
        case 10: return std::sqrt(8.0) * r3 * std::cos(3.0 * th);             // Oblique Trefoil
        case 11: return std::sqrt(5.0) * (6.0 * r4 - 6.0 * r2 + 1.0);         // Primary Spherical
        default: return 0.0;
    }
}

StopOpticsResult StopOpticsSolver::solve(const std::vector<double>& thermalSliceK,
                                         int thermalNx,
                                         int thermalNy,
                                         const ElectroMechanicalResult* mechRes) const {
    StopOpticsResult res;
    const int N = std::max(16, config.pupilGridSize);
    res.pupilGridSize = N;
    res.opdPupilWaves.assign(N * N, 0.0);
    res.pupilMask.assign(N * N, false);

    const double lambdaM = std::max(100e-9, config.wavelengthNm * 1e-9);
    const double thickM  = std::max(1e-4, config.thicknessMm * 1e-3);
    const double radiusM = 0.5 * std::max(1e-3, config.apertureDiamMm * 1e-3);

    // Material thermo-optic & CTE parameters
    double nIndex = 1.0;
    double dnDt   = 0.0;
    double cte    = 2.6e-6; // Silicon CTE [1/K]
    if (config.elementType == OpticalElementType::TRANSMISSIVE_LENS_FUSED) {
        nIndex = 1.457;
        dnDt   = 1.0e-5;
        cte    = 0.55e-6;
    } else if (config.elementType == OpticalElementType::TRANSMISSIVE_SI_OPTIC) {
        nIndex = 3.476;
        dnDt   = 1.86e-4;
        cte    = 2.6e-6;
    }

    // Extract top-surface Z displacement slice from 3D mechanical FEA if available
    std::vector<double> topDispZm;
    int mNx = 0, mNy = 0;
    if (mechRes && mechRes->nx > 0 && mechRes->ny > 0 && mechRes->nz > 0 &&
        mechRes->dispZMm.size() >= static_cast<size_t>(mechRes->nx * mechRes->ny * mechRes->nz)) {
        mNx = mechRes->nx;
        mNy = mechRes->ny;
        int topZ = mechRes->nz - 1;
        topDispZm.resize(mNx * mNy);
        for (int iy = 0; iy < mNy; ++iy) {
            for (int ix = 0; ix < mNx; ++ix) {
                size_t nodeIdx = static_cast<size_t>((topZ * mNy + iy) * mNx + ix);
                topDispZm[iy * mNx + ix] = mechRes->dispZMm[nodeIdx] * 1e-3;
            }
        }
    }

    // 1. Sample Structural + Thermal OPD across the circular optical aperture
    int validPixels = 0;
    const bool hasFeaDisp = !topDispZm.empty();

    for (int iy = 0; iy < N; ++iy) {
        double yNorm = -1.0 + 2.0 * (static_cast<double>(iy) / static_cast<double>(N - 1));
        double vGrid = 0.5 * (yNorm + 1.0);
        for (int ix = 0; ix < N; ++ix) {
            double xNorm = -1.0 + 2.0 * (static_cast<double>(ix) / static_cast<double>(N - 1));
            double rho2 = xNorm * xNorm + yNorm * yNorm;
            if (rho2 > 1.0) continue;

            int idx = iy * N + ix;
            res.pupilMask[idx] = true;
            ++validPixels;

            double uGrid = 0.5 * (xNorm + 1.0);
            double rawTemp = (!thermalSliceK.empty() && thermalNx > 0 && thermalNy > 0)
                ? sampleBilinear2D(thermalSliceK, thermalNx, thermalNy, uGrid, vGrid)
                : config.refTempK;
            // Auto-convert Celsius slice (< 175) to Kelvin when refTempK is in Kelvin (> 200 K)
            double tempK = (config.refTempK > 200.0 && rawTemp < 175.0) ? (rawTemp + 273.15) : rawTemp;
            double dT = tempK - config.refTempK;

            res.maxTempDeltaK = std::max(res.maxTempDeltaK, std::abs(dT));

            // Structural sag dz (from 3D FEA if present, or analytical thermal bowing fallback)
            double dzM = hasFeaDisp
                ? sampleBilinear2D(topDispZm, mNx, mNy, uGrid, vGrid)
                : (0.15 * cte * dT * thickM * (1.0 - rho2));
            res.maxSurfaceSagUm = std::max(res.maxSurfaceSagUm, std::abs(dzM) * 1e6);

            double opdMeters = 0.0;
            if (config.elementType == OpticalElementType::REFLECTIVE_MIRROR_SI) {
                opdMeters = 2.0 * dzM;
            } else {
                // Avoid double-counting axial CTE thickness expansion when 3D FEA displacement is provided
                double opdThermoOptic = hasFeaDisp
                    ? (dnDt * thickM * dT)
                    : ((dnDt + (nIndex - 1.0) * cte) * thickM * dT);
                double opdMechSag     = (nIndex - 1.0) * dzM;
                opdMeters = opdThermoOptic + opdMechSag;
            }
            res.opdPupilWaves[idx] = opdMeters / lambdaM;
        }
    }

    if (validPixels == 0) return res;

    // 2. Project OPD onto Noll Zernike polynomials Z1 .. Z11 (normalized by discrete pupil basis norm)
    static const char* zNames[11] = {
        "Z1 Piston", "Z2 Tip (X-Tilt)", "Z3 Tilt (Y-Tilt)", "Z4 Defocus",
        "Z5 Astigmatism 45", "Z6 Astigmatism 0", "Z7 Coma Y", "Z8 Coma X",
        "Z9 Trefoil Y", "Z10 Trefoil X", "Z11 Primary Spherical"
    };
    res.zernikeCoeffs.resize(11);
    for (int j = 1; j <= 11; ++j) {
        double dotSum      = 0.0;
        double basisNormSq = 0.0;
        for (int iy = 0; iy < N; ++iy) {
            double yNorm = -1.0 + 2.0 * (static_cast<double>(iy) / static_cast<double>(N - 1));
            for (int ix = 0; ix < N; ++ix) {
                int idx = iy * N + ix;
                if (!res.pupilMask[idx]) continue;
                double xNorm = -1.0 + 2.0 * (static_cast<double>(ix) / static_cast<double>(N - 1));
                double rho   = std::sqrt(xNorm * xNorm + yNorm * yNorm);
                double theta = std::atan2(yNorm, xNorm);
                double zVal  = evalZernikeNoll(j, rho, theta);
                dotSum      += res.opdPupilWaves[idx] * zVal;
                basisNormSq += zVal * zVal;
            }
        }
        double coeff = (basisNormSq > 1e-12) ? (dotSum / basisNormSq) : 0.0;
        res.zernikeCoeffs[j - 1] = { j, zNames[j - 1], coeff };
    }

    // 3. Remove alignment Piston/Tip/Tilt if requested and compute PV, RMS WFE & Strehl Ratio
    double minW = 1e99, maxW = -1e99;
    double sumW = 0.0, sumW2 = 0.0;
    const double c1 = res.zernikeCoeffs[0].coeffWaves;
    const double c2 = res.zernikeCoeffs[1].coeffWaves;
    const double c3 = res.zernikeCoeffs[2].coeffWaves;

    for (int iy = 0; iy < N; ++iy) {
        double yNorm = -1.0 + 2.0 * (static_cast<double>(iy) / static_cast<double>(N - 1));
        for (int ix = 0; ix < N; ++ix) {
            int idx = iy * N + ix;
            if (!res.pupilMask[idx]) continue;
            double xNorm = -1.0 + 2.0 * (static_cast<double>(ix) / static_cast<double>(N - 1));
            double w = res.opdPupilWaves[idx];
            if (config.removePistonTilt) {
                double rho   = std::sqrt(xNorm * xNorm + yNorm * yNorm);
                double theta = std::atan2(yNorm, xNorm);
                w -= (c1 * evalZernikeNoll(1, rho, theta) +
                      c2 * evalZernikeNoll(2, rho, theta) +
                      c3 * evalZernikeNoll(3, rho, theta));
                res.opdPupilWaves[idx] = w;
            }
            minW = std::min(minW, w);
            maxW = std::max(maxW, w);
            sumW += w;
            sumW2 += w * w;
        }
    }

    double meanW = sumW / static_cast<double>(validPixels);
    double varW  = std::max(0.0, (sumW2 / static_cast<double>(validPixels)) - meanW * meanW);
    res.pvWavefrontWaves  = std::max(0.0, maxW - minW);
    res.rmsWavefrontWaves = std::sqrt(varW);

    double phaseRmsRad = 2.0 * STOP_PI * res.rmsWavefrontWaves;
    res.strehlRatio = std::exp(-std::min(25.0, phaseRmsRad * phaseRmsRad));

    // Defocus Z4 -> longitudinal focal shift dF = 8 * sqrt(3) * (f/#)^2 * Z4 * lambda
    double z4Waves = res.zernikeCoeffs[3].coeffWaves;
    res.thermalFocalShiftUm = 8.0 * std::sqrt(3.0) * (config.fNumber * config.fNumber) * z4Waves * lambdaM * 1e6;

    // 4. Compute 1D Diffraction-Limited vs. Aberrated MTF Curve
    const int nMtf = 32;
    double fCutoffLpMm = 1.0 / (lambdaM * 1e3 * std::max(0.5, config.fNumber));
    res.spatialFreqLpMm.resize(nMtf);
    res.mtfDiffractionLimit.resize(nMtf);
    res.mtfAberrated.resize(nMtf);

    for (int k = 0; k < nMtf; ++k) {
        double nu = static_cast<double>(k) / static_cast<double>(nMtf - 1); // Normalized frequency in [0, 1]
        res.spatialFreqLpMm[k] = nu * fCutoffLpMm;

        // Exact circular aperture diffraction MTF: (2/pi) * (acos(nu) - nu * sqrt(1 - nu^2))
        double mtfDiff = (2.0 / STOP_PI) * (std::acos(nu) - nu * std::sqrt(std::max(0.0, 1.0 - nu * nu)));
        res.mtfDiffractionLimit[k] = mtfDiff;

        // Hopkins-style wavefront MTF drop factor
        double hopkinsDrop = std::exp(-std::min(20.0, 4.0 * phaseRmsRad * phaseRmsRad * nu * (1.0 - 0.5 * nu)));
        res.mtfAberrated[k] = mtfDiff * hopkinsDrop;
    }

    (void)radiusM;
    res.converged = true;
    return res;
}

} // namespace freyalab

