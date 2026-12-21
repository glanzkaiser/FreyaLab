// ElectroMechanical.cpp
#include "freyalab/ElectroMechanical.h"
#include <algorithm>
#include <cmath>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

ElectroMechanicalSolver::ElectroMechanicalSolver(const ElectroMechanicalConfig& cfg)
    : config(cfg) {}

void ElectroMechanicalSolver::buildConductorAndAnchorMasks(
    const std::vector<CircuitThermalMechLoad>& circuitLoads,
    const std::vector<double>& externalConductorMask2D,
    std::vector<uint8_t>& outCond,
    std::vector<uint8_t>& outAnchor) const
{
    const int nx = std::max(4, config.nx);
    const int ny = std::max(4, config.ny);
    const int nz = std::max(2, config.nz);
    const size_t total = static_cast<size_t>(nx * ny * nz);

    outCond.assign(total, 0);
    outAnchor.assign(total, 0);

    // Copper conductor resides primarily on layer z = nz - 2 (or top active layer)
    const int condZ = std::max(0, nz - 2);

    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            double vNorm = static_cast<double>(iy) / std::max(1, ny - 1);
            for (int ix = 0; ix < nx; ++ix) {
                double uNorm = static_cast<double>(ix) / std::max(1, nx - 1);
                size_t idx = static_cast<size_t>((iz * ny + iy) * nx + ix);

                // Mechanical anchors: clamped mounting bolts at left & right edges on base layers
                if ((ix == 0 || ix == nx - 1) && iz <= 1 && (iy <= 2 || iy >= ny - 3)) {
                    outAnchor[idx] = 1;
                }

                if (iz != condZ) continue;

                if (config.preset == MechanicalStructurePreset::ACTIVE_SCHEMATIC_BUSBAR &&
                    externalConductorMask2D.size() == static_cast<size_t>(nx * ny)) {
                    if (externalConductorMask2D[iy * nx + ix] > 0.5) {
                        outCond[idx] = 1;
                    }
                } else if (config.preset == MechanicalStructurePreset::BGA_PACKAGE_WARPAGE) {
                    // Central silicon die & perimeter redistribution traces
                    bool inDie = (uNorm >= 0.25 && uNorm <= 0.75 && vNorm >= 0.25 && vNorm <= 0.75);
                    bool inTrace = (std::abs(vNorm - 0.5) <= 0.10);
                    if (inDie || inTrace) outCond[idx] = 1;
                } else {
                    // High-current U-shaped / stepped copper busbar with central constriction neck
                    bool leftArm  = (uNorm <= 0.42 && std::abs(vNorm - 0.50) <= 0.26);
                    bool neck     = (uNorm > 0.42 && uNorm < 0.58 && std::abs(vNorm - 0.50) <= 0.11);
                    bool rightArm = (uNorm >= 0.58 && std::abs(vNorm - 0.50) <= 0.26);
                    if (leftArm || neck || rightArm) outCond[idx] = 1;
                }

                // Ensure any circuit-coupled load footprint is marked conductive
                for (const auto& ld : circuitLoads) {
                    if (std::abs(uNorm - ld.normX) <= 0.09 && std::abs(vNorm - ld.normY) <= 0.09) {
                        outCond[idx] = 1;
                    }
                }
            }
        }
    }
}

ElectroMechanicalResult ElectroMechanicalSolver::solve(
    const std::vector<CircuitThermalMechLoad>& circuitLoads,
    const std::vector<double>& externalConductorMask2D)
{
    ElectroMechanicalResult res;
    const int nx = std::max(4, config.nx);
    const int ny = std::max(4, config.ny);
    const int nz = std::max(2, config.nz);
    const int nTotal = nx * ny * nz;

    res.nx = nx;
    res.ny = ny;
    res.nz = nz;
    res.totalElements = (nx - 1) * (ny - 1) * (nz - 1);
    res.totalNodes = nTotal;

    res.voltageV.assign(nTotal, 0.0);
    res.currentDensityAm2.assign(nTotal, 0.0);
    res.jouleHeatWm3.assign(nTotal, 0.0);
    res.temperatureK.assign(nTotal, config.ambientTempK);
    res.dispXMm.assign(nTotal, 0.0);
    res.dispYMm.assign(nTotal, 0.0);
    res.dispZMm.assign(nTotal, 0.0);
    res.totalDispMm.assign(nTotal, 0.0);
    res.vonMisesStressMpa.assign(nTotal, 0.0);
    res.lorentzForceNm3.assign(nTotal, 0.0);

    buildConductorAndAnchorMasks(circuitLoads, externalConductorMask2D,
                                 res.isConductorCell, res.isClampedAnchor);

    const double dx = (config.lengthMm * 1e-3) / std::max(1, nx - 1);
    const double dy = (config.widthMm  * 1e-3) / std::max(1, ny - 1);
    const double dz = (config.heightMm * 1e-3) / std::max(1, nz - 1);
    const double cellVol = dx * dy * dz;

    auto idx3 = [nx, ny](int ix, int iy, int iz) -> int {
        return (iz * ny + iy) * nx + ix;
    };

    // =========================================================================
    // STAGE 1: 3D ELECTRIC CONDUCTION (METHOD 1 DIRECT vs METHOD 2 CIRCUIT)
    // =========================================================================
    double effectiveTerminalV = config.appliedVoltageV;
    if (config.mode == ElectroMechCouplingMode::DIRECT_ELECTRIC_CONDUCTION && config.useCurrentSourceBc) {
        // Estimate effective busbar resistance R = L / (sigma * A_eff)
        double crossArea = std::max(1e-9, (config.widthMm * 1e-3 * 0.35) * dz);
        double rBusbar = (config.lengthMm * 1e-3) / (config.copperSigmaSm * crossArea);
        effectiveTerminalV = config.appliedCurrentA * rBusbar;
    } else if (config.mode == ElectroMechCouplingMode::SYSTEM_CIRCUIT_COUPLING) {
        double maxCircuitI = 0.0;
        for (const auto& ld : circuitLoads) {
            maxCircuitI = std::max(maxCircuitI, std::abs(ld.currentAmps));
        }
        double crossArea = std::max(1e-9, (config.widthMm * 1e-3 * 0.35) * dz);
        double rBusbar = (config.lengthMm * 1e-3) / (config.copperSigmaSm * crossArea);
        effectiveTerminalV = std::max(1e-4, maxCircuitI * rBusbar);
    }

    // Initialize linear potential gradient along X on conductors
    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                int id = idx3(ix, iy, iz);
                if (res.isConductorCell[id]) {
                    double frac = 1.0 - static_cast<double>(ix) / std::max(1, nx - 1);
                    res.voltageV[id] = effectiveTerminalV * frac;
                }
            }
        }
    }

    // SOR Gauss-Seidel solve for div(sigma * grad(V)) = 0
    const double omegaSor = 1.65;
    for (int iter = 0; iter < 180; ++iter) {
        double maxDiff = 0.0;
        for (int iz = 0; iz < nz; ++iz) {
            for (int iy = 0; iy < ny; ++iy) {
                for (int ix = 1; ix < nx - 1; ++ix) {
                    int id = idx3(ix, iy, iz);
                    if (!res.isConductorCell[id]) continue;

                    double sigC = config.copperSigmaSm;
                    double wSum = 0.0;
                    double vAcc = 0.0;

                    auto accumNeighbor = [&](int nxIdx, double step) {
                        double sigN = res.isConductorCell[nxIdx] ? sigC : (sigC * 1e-7);
                        double g = 2.0 * sigC * sigN / (sigC + sigN) / (step * step);
                        wSum += g;
                        vAcc += g * res.voltageV[nxIdx];
                    };

                    accumNeighbor(idx3(ix - 1, iy, iz), dx);
                    accumNeighbor(idx3(ix + 1, iy, iz), dx);
                    if (iy > 0)      accumNeighbor(idx3(ix, iy - 1, iz), dy);
                    if (iy < ny - 1) accumNeighbor(idx3(ix, iy + 1, iz), dy);
                    if (iz > 0)      accumNeighbor(idx3(ix, iy, iz - 1), dz);
                    if (iz < nz - 1) accumNeighbor(idx3(ix, iy, iz + 1), dz);

                    if (wSum > 0.0) {
                        double vNew = (1.0 - omegaSor) * res.voltageV[id] + omegaSor * (vAcc / wSum);
                        maxDiff = std::max(maxDiff, std::abs(vNew - res.voltageV[id]));
                        res.voltageV[id] = vNew;
                    }
                }
            }
        }
        res.solverIterations = iter + 1;
        if (maxDiff < 1e-8) break;
    }

    // Compute Current Density J = -sigma * grad(V), Joule Heating q_J = sigma * |E|^2, & Lorentz f = J x B
    double inletFaceCurrentA = 0.0;
    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                int id = idx3(ix, iy, iz);
                if (!res.isConductorCell[id]) continue;

                int ixL = std::max(0, ix - 1), ixR = std::min(nx - 1, ix + 1);
                int iyD = std::max(0, iy - 1), iyU = std::min(ny - 1, iy + 1);
                double dVx = (res.voltageV[idx3(ixR, iy, iz)] - res.voltageV[idx3(ixL, iy, iz)]) /
                             std::max(dx, (ixR - ixL) * dx);
                double dVy = (res.voltageV[idx3(ix, iyU, iz)] - res.voltageV[idx3(ix, iyD, iz)]) /
                             std::max(dy, (iyU - iyD) * dy);

                double jx = -config.copperSigmaSm * dVx;
                double jy = -config.copperSigmaSm * dVy;
                double jMag = std::hypot(jx, jy);
                double qJoule = (jMag * jMag) / config.copperSigmaSm;

                res.currentDensityAm2[id] = jMag;
                res.jouleHeatWm3[id] = qJoule;
                res.lorentzForceNm3[id] = jMag * std::abs(config.externalMagneticFieldT);
                res.maxLorentzForceNm3 = std::max(res.maxLorentzForceNm3, res.lorentzForceNm3[id]);

                if (ix == 1) {
                    inletFaceCurrentA += std::abs(jx) * (dy * dz);
                }
            }
        }
    }
    res.totalCurrentA = inletFaceCurrentA;

    // Method 2: Inject SPICE Circuit Component Power Losses & EM Loads into Volumetric Heat Source
    if (config.mode == ElectroMechCouplingMode::SYSTEM_CIRCUIT_COUPLING) {
        const int activeZ = std::max(0, nz - 2);
        for (const auto& ld : circuitLoads) {
            if (ld.powerLossWatts <= 1e-12 && std::abs(ld.currentAmps) <= 1e-9) continue;
            int cx = std::max(0, std::min(nx - 1, static_cast<int>(std::round(ld.normX * (nx - 1)))));
            int cy = std::max(0, std::min(ny - 1, static_cast<int>(std::round(ld.normY * (ny - 1)))));

            double localVol = std::max(cellVol * 4.0, 1e-12);
            double qCircuit = ld.powerLossWatts / localVol;
            for (int dyIdx = -1; dyIdx <= 1; ++dyIdx) {
                for (int dxIdx = -1; dxIdx <= 1; ++dxIdx) {
                    int px = std::max(0, std::min(nx - 1, cx + dxIdx));
                    int py = std::max(0, std::min(ny - 1, cy + dyIdx));
                    int pid = idx3(px, py, activeZ);
                    double weight = (dxIdx == 0 && dyIdx == 0) ? 0.36 : 0.08;
                    res.jouleHeatWm3[pid] += qCircuit * weight;
                    double circuitForce = std::abs(ld.currentAmps) *
                                          std::max(std::abs(config.externalMagneticFieldT), ld.magneticFluxTesla) /
                                          std::max(1e-7, dy * dz);
                    res.lorentzForceNm3[pid] = std::max(res.lorentzForceNm3[pid], circuitForce * weight);
                    res.maxLorentzForceNm3 = std::max(res.maxLorentzForceNm3, res.lorentzForceNm3[pid]);
                }
            }
        }
    }

    for (int i = 0; i < nTotal; ++i) {
        res.totalJoulePowerW += res.jouleHeatWm3[i] * cellVol;
    }

    // =========================================================================
    // STAGE 2: 3D STEADY-STATE COUPLED HEAT TRANSFER div(k * grad(T)) + q = 0
    // =========================================================================
    for (int iter = 0; iter < 160; ++iter) {
        double maxDeltaT = 0.0;
        for (int iz = 1; iz < nz; ++iz) {
            for (int iy = 0; iy < ny; ++iy) {
                for (int ix = 0; ix < nx; ++ix) {
                    int id = idx3(ix, iy, iz);
                    double kC = res.isConductorCell[id] ? config.copperKThermal : config.subKThermal;

                    double wSum = 0.0;
                    double tAcc = res.jouleHeatWm3[id];

                    auto addThermalLink = [&](int nId, double step) {
                        double kN = res.isConductorCell[nId] ? config.copperKThermal : config.subKThermal;
                        double kHarm = 2.0 * kC * kN / (kC + kN);
                        double cond = kHarm / (step * step);
                        wSum += cond;
                        tAcc += cond * res.temperatureK[nId];
                    };

                    if (ix > 0)      addThermalLink(idx3(ix - 1, iy, iz), dx);
                    if (ix < nx - 1) addThermalLink(idx3(ix + 1, iy, iz), dx);
                    if (iy > 0)      addThermalLink(idx3(ix, iy - 1, iz), dy);
                    if (iy < ny - 1) addThermalLink(idx3(ix, iy + 1, iz), dy);
                    addThermalLink(idx3(ix, iy, iz - 1), dz);

                    if (iz < nz - 1) {
                        addThermalLink(idx3(ix, iy, iz + 1), dz);
                    } else {
                        // Top surface convective heat loss h * (T - T_amb)
                        double hConvTerm = config.convectiveCoeffWm2K / dz;
                        wSum += hConvTerm;
                        tAcc += hConvTerm * config.ambientTempK;
                    }

                    if (wSum > 0.0) {
                        double tNew = (1.0 - 1.55) * res.temperatureK[id] + 1.55 * (tAcc / wSum);
                        tNew = std::max(config.ambientTempK, tNew);
                        maxDeltaT = std::max(maxDeltaT, std::abs(tNew - res.temperatureK[id]));
                        res.temperatureK[id] = tNew;
                    }
                }
            }
        }
        if (maxDeltaT < 1e-5) break;
    }

    res.peakTempK = config.ambientTempK;
    for (double tVal : res.temperatureK) {
        res.peakTempK = std::max(res.peakTempK, tVal);
    }
    res.maxTempRiseK = res.peakTempK - config.ambientTempK;

    // =========================================================================
    // STAGE 3: 3D STRUCTURAL DISPLACEMENT, CTE WARPAGE, LORENTZ BENDING & VON MISES
    // =========================================================================
    const double lenM = config.lengthMm * 1e-3;
    const double widM = config.widthMm  * 1e-3;
    const double hgtM = config.heightMm * 1e-3;

    // Average thermal rise & CTE mismatch curvature (Timoshenko bi-material bending model)
    double sumDeltaT = 0.0;
    double topDeltaT = 0.0;
    double botDeltaT = 0.0;
    int topCount = 0, botCount = 0;

    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                double dT = res.temperatureK[idx3(ix, iy, iz)] - config.ambientTempK;
                sumDeltaT += dT;
                if (iz >= nz - 2) { topDeltaT += dT; topCount++; }
                else              { botDeltaT += dT; botCount++; }
            }
        }
    }
    double meanDeltaT = sumDeltaT / std::max(1, nTotal);
    double meanTopDt  = topDeltaT / std::max(1, topCount);
    double meanBotDt  = botDeltaT / std::max(1, botCount);

    double cteDiff = (config.copperCtePpmK - config.subCtePpmK) * 1e-6;
    double gradTempZ = (meanTopDt - meanBotDt) / std::max(hgtM * 0.5, 1e-4);
    double thermalCurvature = (cteDiff * meanDeltaT + (config.copperCtePpmK * 1e-6) * gradTempZ * hgtM) /
                              std::max(hgtM, 1e-4);

    // Lorentz magnetic bending + Mechanical surface pressure deflection
    double eCopperPa = config.copperYoungsGpa * 1e9;
    double momentI = std::max(1e-16, (widM * std::pow(hgtM, 3)) / 12.0);
    double lineForceEm = res.maxLorentzForceNm3 * (widM * hgtM * 0.25);
    double maxEmDeflM = (5.0 * lineForceEm * std::pow(lenM, 4)) / (384.0 * eCopperPa * momentI);

    double pressurePa = config.appliedPressureMpa * 1e6;
    double lineForcePress = pressurePa * widM;
    double maxPressDeflM = -(5.0 * lineForcePress * std::pow(lenM, 4)) / (384.0 * eCopperPa * momentI);


    for (int iz = 0; iz < nz; ++iz) {
        double zNorm = static_cast<double>(iz) / std::max(1, nz - 1) - 0.5;
        for (int iy = 0; iy < ny; ++iy) {
            double vNorm = static_cast<double>(iy) / std::max(1, ny - 1) - 0.5;
            for (int ix = 0; ix < nx; ++ix) {
                int id = idx3(ix, iy, iz);
                double uNorm = static_cast<double>(ix) / std::max(1, nx - 1) - 0.5;
                double dTLocal = res.temperatureK[id] - config.ambientTempK;

                double cteLocal = (res.isConductorCell[id] ? config.copperCtePpmK : config.subCtePpmK) * 1e-6;
                double eModPa   = (res.isConductorCell[id] ? config.copperYoungsGpa : config.subYoungsGpa) * 1e9;
                double nu       = res.isConductorCell[id] ? config.copperPoisson : config.subPoisson;

                // Clamped ends suppress axial expansion -> build compressive thermal stress
                double anchorFactor = res.isClampedAnchor[id] ? 0.0 : (1.0 - std::pow(2.0 * uNorm, 4));
                double uxM = cteLocal * dTLocal * (uNorm * lenM) * anchorFactor;
                double uyM = cteLocal * dTLocal * (vNorm * widM) * (0.35 + 0.65 * anchorFactor);

                // Arching warpage (Thermal CTE mismatch + Lorentz magnetic force + Mechanical Pressure)
                double archProfile = std::max(0.0, 1.0 - 4.0 * uNorm * uNorm);
                double uzM = (0.5 * thermalCurvature * (lenM * lenM * 0.25) * archProfile) +
                             ((maxEmDeflM + maxPressDeflM) * archProfile) +
                             (cteLocal * dTLocal * zNorm * hgtM) -
                             ((pressurePa / std::max(1e6, eModPa)) * (zNorm + 0.5) * hgtM);

                if (res.isClampedAnchor[id]) {
                    uxM = 0.0; uyM = 0.0; uzM = 0.0;
                }

                res.dispXMm[id] = uxM * 1e3;
                res.dispYMm[id] = uyM * 1e3;
                res.dispZMm[id] = uzM * 1e3;
                res.totalDispMm[id] = std::sqrt(uxM * uxM + uyM * uyM + uzM * uzM) * 1e3;

                // Exact 1D/3D Thermo-Elasticity + Euler-Bernoulli Bending -> von Mises invariant
                // Clamped ends suppress axial thermal expansion (eps_xx = -alpha * dT -> sigma_xx = E * alpha * dT)
                double epsThermalConstraint = res.isClampedAnchor[id] ? (cteLocal * dTLocal) : 0.0;
                double sigmaAxialPa   = eModPa * epsThermalConstraint;
                double sigmaBendingPa = eModPa * std::abs(zNorm * hgtM) * std::abs(thermalCurvature);
                double sigmaEmPa      = (res.lorentzForceNm3[id] * lenM * lenM) / std::max(8.0 * hgtM, 1e-4);
                double sigmaPressBend = std::abs(pressurePa) * (0.75 * std::pow(lenM / std::max(hgtM, 1e-4), 2) * archProfile * std::abs(zNorm) + 1.0);
                double tauShearPa     = 0.5 * std::abs(cteDiff * dTLocal) * eModPa * (res.isClampedAnchor[id] ? 1.0 : 0.0);

                double s1 = sigmaAxialPa + sigmaBendingPa + sigmaEmPa + sigmaPressBend;
                double s2 = -nu * sigmaAxialPa - 0.5 * std::abs(pressurePa);

                double vonMisesPa = std::sqrt(s1 * s1 - s1 * s2 + s2 * s2 + 3.0 * tauShearPa * tauShearPa);
                double vonMisesMpa = vonMisesPa * 1e-6;

                res.vonMisesStressMpa[id] = vonMisesMpa;
                res.maxDisplacementMm = std::max(res.maxDisplacementMm, res.totalDispMm[id]);
                res.maxVonMisesMpa = std::max(res.maxVonMisesMpa, vonMisesMpa);
            }
        }
    }

    res.safetyFactor = config.copperYieldMpa / std::max(res.maxVonMisesMpa, 1e-3);

    // First natural vibration frequency f_1 = (22.373 / (2*pi*L^2)) * sqrt(E*I / (rho*A))
    double crossAreaFull = widM * hgtM;
    double massPerLen = config.copperDensityKgM3 * crossAreaFull;
    res.firstVibrationModeHz = (22.373 / (2.0 * M_PI * lenM * lenM)) *
                               std::sqrt((eCopperPa * momentI) / std::max(massPerLen, 1e-9));

    return res;
}

std::vector<double> ElectroMechanicalSolver::extractLayerSlice(
    const std::vector<double>& field3D, int layerZ) const
{
    const int nx = std::max(4, config.nx);
    const int ny = std::max(4, config.ny);
    const int nz = std::max(2, config.nz);
    int zClamped = std::max(0, std::min(layerZ, nz - 1));

    std::vector<double> slice(nx * ny, 0.0);
    if (field3D.size() < static_cast<size_t>(nx * ny * nz)) return slice;

    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            slice[iy * nx + ix] = field3D[(zClamped * ny + iy) * nx + ix];
	}
    }
    return slice;
}