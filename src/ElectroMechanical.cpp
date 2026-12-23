#include "freyalab/ElectroMechanical.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace {

// 3D Isoparametric 8-Node Hexahedral (HEX8) Element Stiffness & Thermal Load
struct Hex8ElementData {
    double ke[24][24];
    double fThUnit[24]; // Thermal force per unit (alpha * dT)
    double bCenter[6][24]; // Strain-displacement matrix at element center (xi=eta=zeta=0)
};

static Hex8ElementData buildHex8Element(double dx, double dy, double dz, double E, double nu) {
    Hex8ElementData el{};
    const double c1 = E / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const double cDiag = c1 * (1.0 - nu);
    const double cOff  = c1 * nu;
    const double cShr  = E / (2.0 * (1.0 + nu));

    double D[6][6] = {};
    D[0][0] = D[1][1] = D[2][2] = cDiag;
    D[0][1] = D[0][2] = D[1][0] = D[1][2] = D[2][0] = D[2][1] = cOff;
    D[3][3] = D[4][4] = D[5][5] = cShr;

    // HEX8 local node natural coordinates (-1 or +1)
    constexpr double xiN[8]   = {-1,  1,  1, -1, -1,  1,  1, -1};
    constexpr double etaN[8]  = {-1, -1,  1,  1, -1, -1,  1,  1};
    constexpr double zetaN[8] = {-1, -1, -1, -1,  1,  1,  1,  1};

    const double invJx = 2.0 / dx;
    const double invJy = 2.0 / dy;
    const double invJz = 2.0 / dz;
    const double detJ  = (dx * dy * dz) / 8.0;

    auto evalB = [&](double xi, double eta, double zeta, double B[6][24]) {
        for (int r = 0; r < 6; ++r)
            for (int c = 0; c < 24; ++c)
                B[r][c] = 0.0;

        for (int a = 0; a < 8; ++a) {
            double dN_dxi   = 0.125 * xiN[a]   * (1.0 + etaN[a] * eta) * (1.0 + zetaN[a] * zeta);
            double dN_deta  = 0.125 * etaN[a]  * (1.0 + xiN[a]  * xi)  * (1.0 + zetaN[a] * zeta);
            double dN_dzeta = 0.125 * zetaN[a] * (1.0 + xiN[a]  * xi)  * (1.0 + etaN[a]  * eta);

            double dNx = dN_dxi * invJx;
            double dNy = dN_deta * invJy;
            double dNz = dN_dzeta * invJz;

            int col = 3 * a;
            B[0][col]     = dNx;
            B[1][col + 1] = dNy;
            B[2][col + 2] = dNz;
            B[3][col]     = dNy; B[3][col + 1] = dNx;
            B[4][col + 1] = dNz; B[4][col + 2] = dNy;
            B[5][col]     = dNz; B[5][col + 2] = dNx;
        }
    };

    // Evaluate B at center for centroidal stress recovery
    evalB(0.0, 0.0, 0.0, el.bCenter);

    // 2x2x2 Gauss-Legendre quadrature points
    const double gp = 1.0 / std::sqrt(3.0);
    const double gPts[2] = {-gp, gp};

    // D * [1, 1, 1, 0, 0, 0]^T = (cDiag + 2*cOff) * [1, 1, 1, 0, 0, 0]^T = E / (1 - 2*nu)
    const double dTherm = E / (1.0 - 2.0 * nu);

    for (double xi : gPts) {
        for (double eta : gPts) {
            for (double zeta : gPts) {
                double B[6][24];
                evalB(xi, eta, zeta, B);

                // DB = D * B
                double DB[6][24] = {};
                for (int r = 0; r < 6; ++r) {
                    for (int c = 0; c < 24; ++c) {
                        for (int k = 0; k < 6; ++k) {
                            DB[r][c] += D[r][k] * B[k][c];
                        }
                    }
                }

                // Ke += B^T * DB * detJ (Gauss weight = 1.0)
                for (int i = 0; i < 24; ++i) {
                    for (int j = 0; j < 24; ++j) {
                        double sum = 0.0;
                        for (int k = 0; k < 6; ++k) {
                            sum += B[k][i] * DB[k][j];
                        }
                        el.ke[i][j] += sum * detJ;
                    }
                    // Thermal load vector: B^T * D * eps_th * detJ
                    el.fThUnit[i] += (B[0][i] + B[1][i] + B[2][i]) * dTherm * detJ;
                }
            }
        }
    }
    return el;
}

} // namespace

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
    // STAGE 3: GENUINE 3D HEXAHEDRAL FINITE ELEMENT SOLVER ([K]{u} = {F})
    // =========================================================================
    const double lenM = config.lengthMm * 1e-3;
    const double widM = config.widthMm  * 1e-3;
    const double hgtM = config.heightMm * 1e-3;
    const double eCopperPa = config.copperYoungsGpa * 1e9;
    const double momentI   = std::max(1e-16, (widM * std::pow(hgtM, 3)) / 12.0);

    const int nDof = 3 * nTotal;
    const int nElemX = nx - 1;
    const int nElemY = ny - 1;
    const int nElemZ = nz - 1;

    // Precompute element prototypes for Copper and Substrate
    Hex8ElementData hexCu  = buildHex8Element(dx, dy, dz, config.copperYoungsGpa * 1e9, config.copperPoisson);
    Hex8ElementData hexSub = buildHex8Element(dx, dy, dz, config.subYoungsGpa * 1e9, config.subPoisson);

    // Sparse CSR Assembly for Global Stiffness Matrix [K]
    std::vector<std::vector<std::pair<int, double>>> adj(nDof);
    std::vector<double> F(nDof, 0.0);
    std::vector<uint8_t> isFixedDof(nDof, 0);

    // Mark Dirichlet boundary conditions (clamped anchors: ux = uy = uz = 0)
    for (int i = 0; i < nTotal; ++i) {
        if (res.isClampedAnchor[i]) {
            isFixedDof[3 * i]     = 1;
            isFixedDof[3 * i + 1] = 1;
            isFixedDof[3 * i + 2] = 1;
        }
    }

    auto addGlobalStiff = [&](int row, int col, double val) {
        if (std::abs(val) < 1e-22) return;
        for (auto& kv : adj[row]) {
            if (kv.first == col) {
                kv.second += val;
                return;
            }
        }
        adj[row].push_back({col, val});
    };

    const double pressurePa = config.appliedPressureMpa * 1e6;

    for (int ez = 0; ez < nElemZ; ++ez) {
        for (int ey = 0; ey < nElemY; ++ey) {
            for (int ex = 0; ex < nElemX; ++ex) {
                int nIds[8] = {
                    idx3(ex,     ey,     ez),
                    idx3(ex + 1, ey,     ez),
                    idx3(ex + 1, ey + 1, ez),
                    idx3(ex,     ey + 1, ez),
                    idx3(ex,     ey,     ez + 1),
                    idx3(ex + 1, ey,     ez + 1),
                    idx3(ex + 1, ey + 1, ez + 1),
                    idx3(ex,     ey + 1, ez + 1)
                };

                // Determine element material & average thermal strain + body force
                int condVotes = 0;
                double avgDt = 0.0;
                double avgLorentz = 0.0;
                for (int a = 0; a < 8; ++a) {
                    if (res.isConductorCell[nIds[a]]) condVotes++;
                    avgDt += (res.temperatureK[nIds[a]] - config.ambientTempK);
                    avgLorentz += res.lorentzForceNm3[nIds[a]];
                }
                avgDt /= 8.0;
                avgLorentz /= 8.0;

                bool isCuElem = (condVotes >= 4);
                const Hex8ElementData& hex = isCuElem ? hexCu : hexSub;
                double alpha = (isCuElem ? config.copperCtePpmK : config.subCtePpmK) * 1e-6;
                double epsTh = alpha * avgDt;

                int dofs[24];
                for (int a = 0; a < 8; ++a) {
                    dofs[3 * a]     = 3 * nIds[a];
                    dofs[3 * a + 1] = 3 * nIds[a] + 1;
                    dofs[3 * a + 2] = 3 * nIds[a] + 2;
                }

                // Assemble Ke and nodal forces (Thermal + Lorentz JxB + Top Pressure)
                double fLorentzNode = (avgLorentz * cellVol) / 8.0;
                double fPressNode   = (ez == nElemZ - 1) ? (-pressurePa * dx * dy / 4.0) : 0.0;

                for (int i = 0; i < 24; ++i) {
                    int rDof = dofs[i];
                    F[rDof] += hex.fThUnit[i] * epsTh;
                    if (i % 3 == 1) F[rDof] += fLorentzNode; // Lateral Lorentz J x B_z force
                    if (i % 3 == 2 && i >= 12) F[rDof] += fPressNode; // Top face (z+) normal pressure

                    for (int j = 0; j < 24; ++j) {
                        addGlobalStiff(rDof, dofs[j], hex.ke[i][j]);
                    }
                }
            }
        }
    }

    // Enforce Dirichlet BCs symmetrically on [K] and {F}
    for (int r = 0; r < nDof; ++r) {
        if (isFixedDof[r]) {
            adj[r].clear();
            adj[r].push_back({r, 1.0});
            F[r] = 0.0;
        } else {
            for (auto& kv : adj[r]) {
                if (isFixedDof[kv.first]) {
                    kv.second = 0.0;
                }
            }
        }
    }

    // Jacobi-Preconditioned Conjugate Gradient (PCG) Solver for [K]{u} = {F}
    std::vector<double> u(nDof, 0.0);
    std::vector<double> rVec = F;
    std::vector<double> invDiag(nDof, 1.0);
    for (int i = 0; i < nDof; ++i) {
        for (const auto& kv : adj[i]) {
            if (kv.first == i && std::abs(kv.second) > 1e-20) {
                invDiag[i] = 1.0 / kv.second;
                break;
            }
        }
    }

    std::vector<double> zVec(nDof), pVec(nDof), Ap(nDof);
    double rzOld = 0.0;
    for (int i = 0; i < nDof; ++i) {
        zVec[i] = invDiag[i] * rVec[i];
        pVec[i] = zVec[i];
        rzOld += rVec[i] * zVec[i];
    }

    const double tol2 = 1e-18 * std::max(1.0, rzOld);
    for (int iter = 0; iter < 600; ++iter) {
        if (rzOld <= tol2) break;

        for (int i = 0; i < nDof; ++i) {
            double sum = 0.0;
            for (const auto& kv : adj[i]) {
                sum += kv.second * pVec[kv.first];
            }
            Ap[i] = sum;
        }

        double pAp = 0.0;
        for (int i = 0; i < nDof; ++i) pAp += pVec[i] * Ap[i];
        if (std::abs(pAp) < 1e-30) break;

        double alphaCg = rzOld / pAp;
        double rzNew = 0.0;
        for (int i = 0; i < nDof; ++i) {
            u[i]    += alphaCg * pVec[i];
            rVec[i] -= alphaCg * Ap[i];
            zVec[i]  = invDiag[i] * rVec[i];
            rzNew   += rVec[i] * zVec[i];
        }

        double betaCg = rzNew / std::max(1e-30, rzOld);
        for (int i = 0; i < nDof; ++i) {
            pVec[i] = zVec[i] + betaCg * pVec[i];
        }
        rzOld = rzNew;
    }

    // Store Nodal Displacements
    for (int i = 0; i < nTotal; ++i) {
        res.dispXMm[i] = u[3 * i]     * 1e3;
        res.dispYMm[i] = u[3 * i + 1] * 1e3;
        res.dispZMm[i] = u[3 * i + 2] * 1e3;
        res.totalDispMm[i] = std::sqrt(u[3 * i] * u[3 * i] +
                                       u[3 * i + 1] * u[3 * i + 1] +
                                       u[3 * i + 2] * u[3 * i + 2]) * 1e3;
        res.maxDisplacementMm = std::max(res.maxDisplacementMm, res.totalDispMm[i]);
    }

    // Recover 3D Cauchy Stress Tensor sigma = [D] * ([B]{u} - {eps_th}) & Nodal Averaged von Mises
    std::vector<double> nodalVmSum(nTotal, 0.0);
    std::vector<int> nodalVmCount(nTotal, 0);

    for (int ez = 0; ez < nElemZ; ++ez) {
        for (int ey = 0; ey < nElemY; ++ey) {
            for (int ex = 0; ex < nElemX; ++ex) {
                int nIds[8] = {
                    idx3(ex,     ey,     ez),
                    idx3(ex + 1, ey,     ez),
                    idx3(ex + 1, ey + 1, ez),
                    idx3(ex,     ey + 1, ez),
                    idx3(ex,     ey,     ez + 1),
                    idx3(ex + 1, ey,     ez + 1),
                    idx3(ex + 1, ey + 1, ez + 1),
                    idx3(ex,     ey + 1, ez + 1)
                };

                int condVotes = 0;
                double avgDt = 0.0;
                double ue[24];
                for (int a = 0; a < 8; ++a) {
                    if (res.isConductorCell[nIds[a]]) condVotes++;
                    avgDt += (res.temperatureK[nIds[a]] - config.ambientTempK);
                    ue[3 * a]     = u[3 * nIds[a]];
                    ue[3 * a + 1] = u[3 * nIds[a] + 1];
                    ue[3 * a + 2] = u[3 * nIds[a] + 2];
                }
                avgDt /= 8.0;

                bool isCuElem = (condVotes >= 4);
                const Hex8ElementData& hex = isCuElem ? hexCu : hexSub;
                double E  = (isCuElem ? config.copperYoungsGpa : config.subYoungsGpa) * 1e9;
                double nu = isCuElem ? config.copperPoisson : config.subPoisson;
                double alpha = (isCuElem ? config.copperCtePpmK : config.subCtePpmK) * 1e-6;
                double epsTh = alpha * avgDt;

                // Mechanical strain: eps_mech = B * u_e - eps_th
                double eps[6] = {};
                for (int r = 0; r < 6; ++r) {
                    for (int c = 0; c < 24; ++c) {
                        eps[r] += hex.bCenter[r][c] * ue[c];
                    }
                }
                eps[0] -= epsTh;
                eps[1] -= epsTh;
                eps[2] -= epsTh;

                // 3D Isotropic Hooke's Law
                double c1 = E / ((1.0 + nu) * (1.0 - 2.0 * nu));
                double cDiag = c1 * (1.0 - nu);
                double cOff  = c1 * nu;
                double cShr  = E / (2.0 * (1.0 + nu));

                double sxx = cDiag * eps[0] + cOff * (eps[1] + eps[2]);
                double syy = cDiag * eps[1] + cOff * (eps[0] + eps[2]);
                double szz = cDiag * eps[2] + cOff * (eps[0] + eps[1]);
                double txy = cShr * eps[3];
                double tyz = cShr * eps[4];
                double txz = cShr * eps[5];

                // Full 3D von Mises stress invariant
                double vmPa = std::sqrt(0.5 * ((sxx - syy) * (sxx - syy) +
                                               (syy - szz) * (syy - szz) +
                                               (szz - sxx) * (szz - sxx) +
                                               6.0 * (txy * txy + tyz * tyz + txz * txz)));
                double vmMpa = vmPa * 1e-6;

                for (int a = 0; a < 8; ++a) {
                    nodalVmSum[nIds[a]] += vmMpa;
                    nodalVmCount[nIds[a]]++;
                }
            }
        }
    }

    for (int i = 0; i < nTotal; ++i) {
        double vm = (nodalVmCount[i] > 0) ? (nodalVmSum[i] / nodalVmCount[i]) : 0.0;
        res.vonMisesStressMpa[i] = vm;
        res.maxVonMisesMpa = std::max(res.maxVonMisesMpa, vm);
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
