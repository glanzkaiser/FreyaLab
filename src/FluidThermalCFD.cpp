// FluidThermalCFD.cpp
#include "freyalab/FluidThermalCFD.h"
#include "freyalab/IterativeLinearSolvers.h"
#include "freyalab/KLU.h"
#include "freyalab/math.h"
#include <algorithm>
#include <cmath>
#include <utility>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace {

// Helper: Solves a 3D sparse linear system A * x = b using cached KLU (>=300) or CSR LU (<300)
void solveSparseSystem3D(
    const CsrMatrix& A,
    KluSymbolicContext& kluSym,
    const std::vector<double>& rhs,
    std::vector<double>& sol,
    double tol = 1e-7)
{
    int n = A.numRows;
    // Use KLU only for 2D heat-spreader grids (< 1,500 cells); 3D grids suffer O(N^7/3) fill-in
    constexpr int CFD_KLU_MAX_CELLS = 1500;
    if (n >= CFD_KLU_MAX_CELLS) {
        if (static_cast<int>(sol.size()) != n) {
            sol.assign(n, 0.0);
        }
        IterativeLinearSolvers::solveBiCgStabIlu0(A, rhs, sol, 600, tol);
        return;
    }

    if (n >= KluSolver::KLU_ACTIVATION_THRESHOLD && kluSym.isAnalyzed) {
        if (KluSolver::factorizeNumeric(A, kluSym)) {
            sol = KluSolver::solveNumeric(kluSym, rhs);
            return;
        }
    }

    // Tier 1 (< 300 cells) or fallback: Left-Looking Gilbert-Peierls CSR LU
    CsrMatrix L, U;
    std::vector<int> P(n, 0);
    L.initializeFromPattern(A);
    U.initializeFromPattern(A);
    if (CircuitMath::luFactorize(A, L, U, P)) {
        sol = CircuitMath::luSolve(L, U, P, rhs);
    }
}

} // namespace

FluidThermalCfdSolver::FluidThermalCfdSolver(const CfdCoolingConfig& cfg)
    : config(cfg) {}

FluidThermalCfdSolver::FluidMaterialProps FluidThermalCfdSolver::getMediumProperties() const {
    if (config.medium == CfdCoolingMedium::LIQUID_WATER_MICROCHANNEL) {
        // Deionized Water at 300 K
        return { 997.0, 4182.0, 0.606, 8.90e-4, 6.14, 2.07e-4 };
    } else if (config.medium == CfdCoolingMedium::DIELECTRIC_FLUORINERT) {
        // 3M Fluorinert FC-72 Immersion Cooling Fluid
        return { 1680.0, 1100.0, 0.057, 6.40e-4, 12.35, 1.56e-3 };
    }
    // Standard Dry Air at 300 K (Forced Convection Heatsink)
    return { 1.184, 1007.0, 0.0262, 1.85e-5, 0.71, 3.33e-3 };
}

CfdSimulationResult FluidThermalCfdSolver::solveConjugateHeatTransfer(
    const std::vector<ThermalHeatSource>& dieSources)
{
    CfdSimulationResult res;
    int nx = std::max(8, config.nx);
    int ny = std::max(8, config.ny);
    int nz = std::max(3, config.nz);
    int N2D = nx * ny;
    int N3D = nx * ny * nz;
    res.activeCells = N3D;

    FluidMaterialProps props = getMediumProperties();

    double Lx = config.domainLengthMm * 1e-3;
    double Ly = config.domainWidthMm * 1e-3;
    double Hc = std::max(0.1e-3, config.channelHeightMm * 1e-3);
    double dx = Lx / std::max(1, nx - 1);
    double dy = Ly / std::max(1, ny - 2);
    double dz = Hc / std::max(1, nz - 2);

    double volCell = dx * dy * dz;
    double areaYZ = dy * dz;
    double areaXZ = dx * dz;
    double areaXY = dx * dy;

    double Dh = (2.0 * Ly * Hc) / (Ly + Hc);
    double uIn = std::max(0.05, config.inletVelocityMs);
    constexpr double GRAVITY = 9.80665;

    auto idx3D = [nx, ny](int ix, int iy, int iz) -> int {
        return (iz * ny + iy) * nx + ix;
    };

    // 1. Build 7-point 3D FVM CSR sparsity pattern & pre-analyze symbolic KLU once
    std::vector<std::pair<int, int>> pattern;
    pattern.reserve(static_cast<size_t>(N3D) * 7);
    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                int row = idx3D(ix, iy, iz);
                pattern.emplace_back(row, row);
                if (ix > 0)      pattern.emplace_back(row, idx3D(ix - 1, iy, iz));
                if (ix < nx - 1) pattern.emplace_back(row, idx3D(ix + 1, iy, iz));
                if (iy > 0)      pattern.emplace_back(row, idx3D(ix, iy - 1, iz));
                if (iy < ny - 1) pattern.emplace_back(row, idx3D(ix, iy + 1, iz));
                if (iz > 0)      pattern.emplace_back(row, idx3D(ix, iy, iz - 1));
                if (iz < nz - 1) pattern.emplace_back(row, idx3D(ix, iy, iz + 1));
            }
        }
    }

    constexpr int CFD_KLU_MAX_CELLS = 1500;

    CsrMatrix patternMat;
    patternMat.initialize(N3D, pattern);
    KluSymbolicContext kluSym;
    if (N3D >= KluSolver::KLU_ACTIVATION_THRESHOLD && N3D < CFD_KLU_MAX_CELLS) {
        kluSym = KluSolver::analyzeSymbolic(patternMat);
    }

    // 2. Map Chiplet Heat Sources onto Bottom Conjugate Wall & Darcy Fin Resistance Field
    std::vector<double> wallHeatWatts(N2D, 0.0);
    std::vector<double> darcyDrag3D(N3D, 0.0);
    double totalInjectedW = 0.0;

    // First-principles Darcy-Forchheimer resistance for extruded rectangular fins:
    // Total wetted area ratio beta = 1 + 2*Hc / s_fin  =>  fin gap s_fin = 2*Hc / (beta - 1)
    double finExcess = std::max(0.0, config.finDensityFactor - 1.0);
    double baseDarcy = 0.0;
    if (finExcess > 1e-6) {
        double sFin = (2.0 * Hc) / finExcess;
        double dhFin = (2.0 * sFin * Hc) / (sFin + Hc);
        // Laminar rectangular sub-channel Poiseuille number Po = f*Re (approx 96 for narrow fins)
        double alphaFin = std::min(sFin, Hc) / std::max(sFin, Hc);
        double poFin = 96.0 * (1.0 - 1.3553 * alphaFin + 1.9467 * std::pow(alphaFin, 2)
                             - 1.7012 * std::pow(alphaFin, 3) + 0.9564 * std::pow(alphaFin, 4)
                             - 0.2537 * std::pow(alphaFin, 5));
        // Subtract smooth-channel baseline drag so only added fin drag is in Darcy sink
        double viscousDarcy = (poFin * props.dynamicViscosityPas) / (2.0 * dhFin * dhFin);
        // Developing fin-entry + wake form drag (K_loss ~ 0.65 / Lx)
        double inertialForchheimer = 0.65 * (0.5 * props.densityKgM3 * uIn / Lx);
        baseDarcy = viscousDarcy + inertialForchheimer;
    }
    darcyDrag3D.assign(N3D, baseDarcy * volCell);

    for (const auto& src : dieSources) {
        if (src.powerWatts <= 1e-9) continue;
        int cx = std::max(0, std::min(nx - 1, static_cast<int>(std::round(src.normX * (nx - 1)))));
        int cy = std::max(0, std::min(ny - 1, static_cast<int>(std::round(src.normY * (ny - 1)))));

        double weightSum = 0.0;
        for (int dyIdx = -1; dyIdx <= 1; ++dyIdx) {
            for (int dxIdx = -1; dxIdx <= 1; ++dxIdx) {
                int gx = cx + dxIdx, gy = cy + dyIdx;
                if (gx >= 0 && gx < nx && gy >= 0 && gy < ny) {
                    weightSum += (dxIdx == 0 && dyIdx == 0) ? 4.0 : 1.0;
                }
            }
        }
        for (int dyIdx = -1; dyIdx <= 1; ++dyIdx) {
            for (int dxIdx = -1; dxIdx <= 1; ++dxIdx) {
                int gx = cx + dxIdx, gy = cy + dyIdx;
                if (gx >= 0 && gx < nx && gy >= 0 && gy < ny) {
                    double w = (dxIdx == 0 && dyIdx == 0) ? 4.0 : 1.0;
                    double qCell = src.powerWatts * (w / weightSum);
                    wallHeatWatts[gy * nx + gx] += qCell;
                    totalInjectedW += qCell;
                }
            }
        }
    }
    res.totalHeatRemovedW = totalInjectedW;

    // 3. Initialize 3D Navier-Stokes State Variables: (u, v, w, p, T)
    std::vector<double> u(N3D, uIn);
    std::vector<double> v(N3D, 0.0);
    std::vector<double> w(N3D, 0.0);
    std::vector<double> p(N3D, 0.0);
    std::vector<double> T(N3D, config.inletTempK);

    // Initialize interior velocity with smooth duct guess (exact boundary conditions enforced in momentum PDE)
    for (int iz = 0; iz < nz; ++iz) {
        double zN = (iz + 0.5) / nz;
        double zProf = 6.0 * zN * (1.0 - zN);
        for (int iy = 0; iy < ny; ++iy) {
            double yN = static_cast<double>(iy) / std::max(1, ny - 1);
            double yProf = 6.0 * yN * (1.0 - yN);
            for (int ix = 0; ix < nx; ++ix) {
                int id = idx3D(ix, iy, iz);
                if (ix == 0) {
                    u[id] = uIn;
                } else if (iy == 0 || iy == ny - 1 || iz == 0 || iz == nz - 1) {
                    u[id] = 0.0; // No-slip wall boundary condition
                } else {
                    u[id] = uIn * yProf * zProf;
                }
            }
        }
    }

    // 4. Outer 3D SIMPLE Pressure-Velocity-Buoyancy-Energy Coupling Loop
    CsrMatrix A_mat;
    A_mat.initializeFromPattern(patternMat);
    std::vector<double> rhs(N3D, 0.0);
    std::vector<double> uStar = u, vStar = v, wStar = w, pPrime(N3D, 0.0);
    std::vector<double> aP_mom(N3D, 1.0);

    const double alphaMom = 0.70; // Momentum under-relaxation factor
    const double alphaP   = 0.35; // Pressure-correction under-relaxation factor
    const double diffMomX = (props.dynamicViscosityPas * areaYZ) / dx;
    const double diffMomY = (props.dynamicViscosityPas * areaXZ) / dy;
    const double diffMomZ = (props.dynamicViscosityPas * areaXY) / dz;

    const double rhoCp = props.densityKgM3 * props.specificHeatJKgK;
    const double diffThX = (props.thermalCondWmK * areaYZ) / dx;
    const double diffThY = (props.thermalCondWmK * areaXZ) / dy;
    const double diffThZ = (props.thermalCondWmK * std::sqrt(config.finDensityFactor) * areaXY) / dz;

    int maxIters = std::max(4, config.maxSimpleIters);
    double finalMassRes = 0.0;

    for (int iter = 0; iter < maxIters; ++iter) {
        // --- STEP 4A: Solve 3D U, V, W Momentum Equations ---
        A_mat.zero();
        std::vector<double> rhsU(N3D, 0.0), rhsV(N3D, 0.0), rhsW(N3D, 0.0);

        for (int iz = 0; iz < nz; ++iz) {
            for (int iy = 0; iy < ny; ++iy) {
                for (int ix = 0; ix < nx; ++ix) {
                    int row = idx3D(ix, iy, iz);

                    // Inlet Dirichlet (ix == 0)
                    if (ix == 0) {
                        A_mat.addValue(row, row, 1.0);
                        rhsU[row] = uIn;
                        rhsV[row] = 0.0;
                        rhsW[row] = 0.0;
                        aP_mom[row] = 1e6;
                        continue;
                    }

                    // No-slip walls on side walls (iy == 0, ny-1) and top/bottom duct plates (iz == 0, nz-1)
                    if (iy == 0 || iy == ny - 1 || iz == 0 || iz == nz - 1) {
                        A_mat.addValue(row, row, 1.0);
                        rhsU[row] = 0.0;
                        rhsV[row] = 0.0;
                        rhsW[row] = 0.0;
                        aP_mom[row] = 1e6;
                        continue;
                    }

                    double uP = u[row], vP = v[row], wP = w[row];
                    double diag = darcyDrag3D[row];

                    // X-convection & viscous diffusion
                    double fX = props.densityKgM3 * uP * areaYZ;
                    if (fX >= 0.0) {
                        diag += fX + diffMomX;
                        A_mat.addValue(row, idx3D(ix - 1, iy, iz), -(fX + diffMomX));
                    } else {
                        diag += diffMomX;
                        A_mat.addValue(row, idx3D(ix - 1, iy, iz), -diffMomX);
                    }
                    if (ix < nx - 1) {
                        if (fX < 0.0) {
                            diag += (-fX) + diffMomX;
                            A_mat.addValue(row, idx3D(ix + 1, iy, iz), -((-fX) + diffMomX));
                        } else {
                            diag += diffMomX;
                            A_mat.addValue(row, idx3D(ix + 1, iy, iz), -diffMomX);
                        }
                    }

                    // Y-convection & viscous diffusion (2x conductance at half-cell wall distance dy/2)
                    double dMomS = (iy == 1)      ? (2.0 * diffMomY) : diffMomY;
                    double dMomN = (iy == ny - 2) ? (2.0 * diffMomY) : diffMomY;
                    double fY = props.densityKgM3 * vP * areaXZ;
                    if (fY >= 0.0) {
                        diag += fY + dMomS;
                        A_mat.addValue(row, idx3D(ix, iy - 1, iz), -(fY + dMomS));
                    } else {
                        diag += dMomS;
                        A_mat.addValue(row, idx3D(ix, iy - 1, iz), -dMomS);
                    }
                    if (fY < 0.0) {
                        diag += (-fY) + dMomN;
                        A_mat.addValue(row, idx3D(ix, iy + 1, iz), -((-fY) + dMomN));
                    } else {
                        diag += dMomN;
                        A_mat.addValue(row, idx3D(ix, iy + 1, iz), -dMomN);
                    }

                    // Z-convection & viscous diffusion (2x conductance at half-cell wall distance dz/2)
                    double dMomB = (iz == 1)      ? (2.0 * diffMomZ) : diffMomZ;
                    double dMomT = (iz == nz - 2) ? (2.0 * diffMomZ) : diffMomZ;
                    double fZ = props.densityKgM3 * wP * areaXY;
                    if (fZ >= 0.0) {
                        diag += fZ + dMomB;
                        A_mat.addValue(row, idx3D(ix, iy, iz - 1), -(fZ + dMomB));
                    } else {
                        diag += dMomB;
                        A_mat.addValue(row, idx3D(ix, iy, iz - 1), -dMomB);
                    }
                    if (fZ < 0.0) {
                        diag += (-fZ) + dMomT;
                        A_mat.addValue(row, idx3D(ix, iy, iz + 1), -((-fZ) + dMomT));
                    } else {
                        diag += dMomT;
                        A_mat.addValue(row, idx3D(ix, iy, iz + 1), -dMomT);
                    }

                    // Patankar implicit under-relaxation
                    double aRelax = diag / alphaMom;
                    aP_mom[row] = aRelax;
                    A_mat.addValue(row, row, aRelax);

                    // Conservative Green-Gauss cell pressure gradient using face pressures:
                    // At outlet (ix == nx - 1), East face pressure is p_out = 0.0 Pa (Dirichlet)
                    double pFaceW = 0.5 * (p[idx3D(ix - 1, iy, iz)] + p[row]);
                    double pFaceE = (ix < nx - 1) ? 0.5 * (p[row] + p[idx3D(ix + 1, iy, iz)]) : 0.0;
                    double dpdx = (pFaceE - pFaceW) / dx;

                    double pFaceS = (iy > 1)      ? 0.5 * (p[idx3D(ix, iy - 1, iz)] + p[row]) : p[row];
                    double pFaceN = (iy < ny - 2) ? 0.5 * (p[row] + p[idx3D(ix, iy + 1, iz)]) : p[row];
                    double dpdy = (pFaceN - pFaceS) / dy;

                    double pFaceB = (iz > 1)      ? 0.5 * (p[idx3D(ix, iy, iz - 1)] + p[row]) : p[row];
                    double pFaceT = (iz < nz - 2) ? 0.5 * (p[row] + p[idx3D(ix, iy, iz + 1)]) : p[row];
                    double dpdz = (pFaceT - pFaceB) / dz;

                    // Boussinesq thermal buoyancy body force along +Z
                    double deltaT = std::max(0.0, T[row] - config.inletTempK);
                    double fBuoyancyZ = props.densityKgM3 * props.thermalExpansion1K * deltaT * GRAVITY * volCell;

                    double relaxInertia = ((1.0 - alphaMom) / alphaMom) * diag;
                    rhsU[row] = -dpdx * volCell + relaxInertia * uP;
                    rhsV[row] = -dpdy * volCell + relaxInertia * vP;
                    rhsW[row] = -dpdz * volCell + fBuoyancyZ + relaxInertia * wP;
                }
            }
        }

        solveSparseSystem3D(A_mat, kluSym, rhsU, uStar);
        solveSparseSystem3D(A_mat, kluSym, rhsV, vStar);
        solveSparseSystem3D(A_mat, kluSym, rhsW, wStar);

        // Precompute cell-center pressure gradients (must match Step 4A Green-Gauss formula identically)
        std::vector<double> dpdxCell(N3D, 0.0), dpdyCell(N3D, 0.0), dpdzCell(N3D, 0.0);
        for (int iz = 1; iz < nz - 1; ++iz) {
            for (int iy = 1; iy < ny - 1; ++iy) {
                for (int ix = 1; ix < nx; ++ix) {
                    int id = idx3D(ix, iy, iz);
                    double pFaceW = 0.5 * (p[idx3D(ix - 1, iy, iz)] + p[id]);
                    double pFaceE = (ix < nx - 1) ? 0.5 * (p[id] + p[idx3D(ix + 1, iy, iz)]) : 0.0;
                    dpdxCell[id] = (pFaceE - pFaceW) / dx;

                    double pFaceS = (iy > 1)      ? 0.5 * (p[idx3D(ix, iy - 1, iz)] + p[id]) : p[id];
                    double pFaceN = (iy < ny - 2) ? 0.5 * (p[id] + p[idx3D(ix, iy + 1, iz)]) : p[id];
                    dpdyCell[id] = (pFaceN - pFaceS) / dy;

                    double pFaceB = (iz > 1)      ? 0.5 * (p[idx3D(ix, iy, iz - 1)] + p[id]) : p[id];
                    double pFaceT = (iz < nz - 2) ? 0.5 * (p[id] + p[idx3D(ix, iy, iz + 1)]) : p[id];
                    dpdzCell[id] = (pFaceT - pFaceB) / dz;
                }
            }
        }

        // --- STEP 4B: Assemble & Solve 3D Pressure-Correction Poisson Equation (Rhie-Chow) ---
        A_mat.zero();
        std::fill(rhs.begin(), rhs.end(), 0.0);
        double maxImbalance = 0.0;
        double uInCore = uIn;

        for (int iz = 0; iz < nz; ++iz) {
            for (int iy = 0; iy < ny; ++iy) {
                for (int ix = 0; ix < nx; ++ix) {
                    int row = idx3D(ix, iy, iz);

                    // Outlet Dirichlet gauge pressure p' = 0 at ix == nx - 1
                    if (ix == nx - 1) {
                        A_mat.addValue(row, row, 1.0);
                        rhs[row] = 0.0;
                        continue;
                    }

                    // Inlet cell ix == 0: extrapolate p' from ix == 1
                    if (ix == 0) {
                        A_mat.addValue(row, row, 1.0);
                        A_mat.addValue(row, idx3D(1, iy, iz), -1.0);
                        rhs[row] = 0.0;
                        continue;
                    }

                    bool isWallRow = (iy == 0 || iy == ny - 1 || iz == 0 || iz == nz - 1);
                    double dP = isWallRow ? 0.0 : (volCell / std::max(aP_mom[row], 1e-12));
                    double diagP = 0.0;
                    double massImbalance = 0.0;

                    // East face (+X) with Rhie-Chow pressure dissipation
                    int idE = idx3D(ix + 1, iy, iz);
                    if (!isWallRow) {
                        double dE_coeff = 0.5 * (dP + volCell / std::max(aP_mom[idE], 1e-12));
                        double cE = props.densityKgM3 * dE_coeff * (areaYZ / dx);
                        diagP += cE;
                        A_mat.addValue(row, idE, -cE);

                        double uFaceE = 0.5 * (uStar[row] + uStar[idE])
                                      - dE_coeff * ((p[idE] - p[row]) / dx - 0.5 * (dpdxCell[row] + dpdxCell[idE]));
                        massImbalance += props.densityKgM3 * uFaceE * areaYZ;
                    }

                    // West face (-X): fixed Dirichlet inlet velocity at ix == 1 (u'_w = 0, so cW = 0)
                    if (ix > 0 && !isWallRow) {
                        if (ix == 1) {
                            massImbalance -= props.densityKgM3 * uInCore * areaYZ;
                        } else {
                            int idW = idx3D(ix - 1, iy, iz);
                            double dW_coeff = 0.5 * (dP + volCell / std::max(aP_mom[idW], 1e-12));
                            double cW = props.densityKgM3 * dW_coeff * (areaYZ / dx);
                            diagP += cW;
                            A_mat.addValue(row, idW, -cW);

                            double uFaceW = 0.5 * (uStar[idW] + uStar[row])
                                          - dW_coeff * ((p[row] - p[idW]) / dx - 0.5 * (dpdxCell[idW] + dpdxCell[row]));
                            massImbalance -= props.densityKgM3 * uFaceW * areaYZ;
                        }
                    }

                    // North face (+Y)
                    if (iy < ny - 1 && !isWallRow) {
                        int idN = idx3D(ix, iy + 1, iz);
                        bool isWallN = (iy + 1 == ny - 1);
                        if (!isWallN) {
                            double dN = 0.5 * (dP + volCell / std::max(aP_mom[idN], 1e-12));
                            double cN = props.densityKgM3 * dN * (areaXZ / dy);
                            diagP += cN;
                            A_mat.addValue(row, idN, -cN);
                            double vFaceN = 0.5 * (vStar[row] + vStar[idN])
                                          - dN * ((p[idN] - p[row]) / dy - 0.5 * (dpdyCell[row] + dpdyCell[idN]));
                            massImbalance += props.densityKgM3 * vFaceN * areaXZ;
                        }
                    }

                    // South face (-Y)
                    if (iy > 0 && !isWallRow) {
                        int idS = idx3D(ix, iy - 1, iz);
                        bool isWallS = (iy - 1 == 0);
                        if (!isWallS) {
                            double dS = 0.5 * (dP + volCell / std::max(aP_mom[idS], 1e-12));
                            double cS = props.densityKgM3 * dS * (areaXZ / dy);
                            diagP += cS;
                            A_mat.addValue(row, idS, -cS);
                            double vFaceS = 0.5 * (vStar[idS] + vStar[row])
                                          - dS * ((p[row] - p[idS]) / dy - 0.5 * (dpdyCell[idS] + dpdyCell[row]));
                            massImbalance -= props.densityKgM3 * vFaceS * areaXZ;
                        }
                    }

                    // Top face (+Z)
                    if (iz < nz - 1 && !isWallRow) {
                        int idT = idx3D(ix, iy, iz + 1);
                        bool isWallT = (iz + 1 == nz - 1);
                        if (!isWallT) {
                            double dT = 0.5 * (dP + volCell / std::max(aP_mom[idT], 1e-12));
                            double cT = props.densityKgM3 * dT * (areaXY / dz);
                            diagP += cT;
                            A_mat.addValue(row, idT, -cT);
                            double wFaceT = 0.5 * (wStar[row] + wStar[idT])
                                          - dT * ((p[idT] - p[row]) / dz - 0.5 * (dpdzCell[row] + dpdzCell[idT]));
                            massImbalance += props.densityKgM3 * wFaceT * areaXY;
                        }
                    }

                    // Bottom face (-Z)
                    if (iz > 0 && !isWallRow) {
                        int idB = idx3D(ix, iy, iz - 1);
                        bool isWallB = (iz - 1 == 0);
                        if (!isWallB) {
                            double dB = 0.5 * (dP + volCell / std::max(aP_mom[idB], 1e-12));
                            double cB = props.densityKgM3 * dB * (areaXY / dz);
                            diagP += cB;
                            A_mat.addValue(row, idB, -cB);
                            double wFaceB = 0.5 * (wStar[idB] + wStar[row])
                                          - dB * ((p[row] - p[idB]) / dz - 0.5 * (dpdzCell[idB] + dpdzCell[row]));
                            massImbalance -= props.densityKgM3 * wFaceB * areaXY;
                        }
                    }

                    if (diagP <= 1e-18) {
                        A_mat.addValue(row, row, 1.0);
                        rhs[row] = 0.0;
                    } else {
                        A_mat.addValue(row, row, diagP);
                        rhs[row] = -massImbalance;
                        maxImbalance = std::max(maxImbalance, std::abs(massImbalance));
                    }
                }
            }
        }

        solveSparseSystem3D(A_mat, kluSym, rhs, pPrime);
        double inletMassRef = std::max(1e-12, props.densityKgM3 * uInCore * areaYZ);
        finalMassRes = maxImbalance / inletMassRef;

        // --- STEP 4C: Correct Cell Pressure & Velocities ---
        for (int iz = 0; iz < nz; ++iz) {
            for (int iy = 0; iy < ny; ++iy) {
                for (int ix = 0; ix < nx; ++ix) {
                    int row = idx3D(ix, iy, iz);
                    bool isWallRow = (iy == 0 || iy == ny - 1 || iz == 0 || iz == nz - 1);

                    if (ix == nx - 1) {
                        p[row] = 0.0; // Fixed outlet gauge pressure p_out = 0 Pa
                    } else if (ix == 0 && !isWallRow) {
                        // Exact zero-gradient Neumann boundary (dp/dx = 0) at fixed-velocity inlet
                        p[row] = p[idx3D(1, iy, iz)];
                    } else if (!isWallRow) {
                        double dpStep = std::max(-5e4, std::min(5e4, alphaP * pPrime[row]));
                        p[row] += dpStep;
                    }

                    if (ix == 0 || isWallRow) {
                        u[row] = (ix == 0 && !isWallRow) ? uInCore : 0.0;
                        v[row] = 0.0;
                        w[row] = 0.0;
                        continue;
                    }

                    // Green-Gauss face p' gradient (at outlet ix == nx - 1, East face p'_out = 0)
                    double dP = volCell / std::max(aP_mom[row], 1e-12);
                    double ppFaceW = 0.5 * (pPrime[idx3D(ix - 1, iy, iz)] + pPrime[row]);
                    double ppFaceE = (ix < nx - 1) ? 0.5 * (pPrime[row] + pPrime[idx3D(ix + 1, iy, iz)]) : 0.0;
                    double dppx = (ppFaceE - ppFaceW) / dx;

                    double ppFaceS = (iy > 1)      ? 0.5 * (pPrime[idx3D(ix, iy - 1, iz)] + pPrime[row]) : pPrime[row];
                    double ppFaceN = (iy < ny - 2) ? 0.5 * (pPrime[row] + pPrime[idx3D(ix, iy + 1, iz)]) : pPrime[row];
                    double dppy = (ppFaceN - ppFaceS) / dy;

                    double ppFaceB = (iz > 1)      ? 0.5 * (pPrime[idx3D(ix, iy, iz - 1)] + pPrime[row]) : pPrime[row];
                    double ppFaceT = (iz < nz - 2) ? 0.5 * (pPrime[row] + pPrime[idx3D(ix, iy, iz + 1)]) : pPrime[row];
                    double dppz = (ppFaceT - ppFaceB) / dz;

                    u[row] = uStar[row] - dP * dppx;
                    v[row] = vStar[row] - dP * dppy;
                    w[row] = wStar[row] - dP * dppz;
                }
            }
        }

        // Zero normal pressure gradient (dp/dn = 0) at duct walls so GUI 3D pressure volume is smooth
        for (int iz = 0; iz < nz; ++iz) {
            for (int iy = 0; iy < ny; ++iy) {
                for (int ix = 0; ix < nx - 1; ++ix) {
                    int iyClamped = std::max(1, std::min(ny - 2, iy));
                    int izClamped = std::max(1, std::min(nz - 2, iz));
                    if (iy != iyClamped || iz != izClamped) {
                        p[idx3D(ix, iy, iz)] = p[idx3D(ix, iyClamped, izClamped)];
                    }
                }
            }
        }

        // --- STEP 4D: Solve 3D Coupled Advection-Diffusion Fluid Energy PDE ---
        A_mat.zero();
        std::fill(rhs.begin(), rhs.end(), 0.0);

        for (int iz = 0; iz < nz; ++iz) {
            for (int iy = 0; iy < ny; ++iy) {
                for (int ix = 0; ix < nx; ++ix) {
                    int row = idx3D(ix, iy, iz);
                    if (ix == 0) {
                        A_mat.addValue(row, row, 1.0);
                        rhs[row] = config.inletTempK;
                        continue;
                    }

                    // Couple outer wall shell cleanly to adjacent active fluid cells (adiabatic outer boundary)
                    if (iy == 0)      { A_mat.addValue(row, row, 1.0); A_mat.addValue(row, idx3D(ix, 1, iz), -1.0); continue; }
                    if (iy == ny - 1) { A_mat.addValue(row, row, 1.0); A_mat.addValue(row, idx3D(ix, ny - 2, iz), -1.0); continue; }
                    if (iz == 0)      { A_mat.addValue(row, row, 1.0); A_mat.addValue(row, idx3D(ix, iy, 1), -1.0); continue; }
                    if (iz == nz - 1) { A_mat.addValue(row, row, 1.0); A_mat.addValue(row, idx3D(ix, iy, nz - 2), -1.0); continue; }

                    double diag = 0.0;

                    // Conservative face-interpolated mass flow rates * cp
                    double uW_face = (ix == 1) ? uInCore : 0.5 * (u[idx3D(ix - 1, iy, iz)] + u[row]);
                    double uE_face = (ix < nx - 1) ? 0.5 * (u[row] + u[idx3D(ix + 1, iy, iz)]) : u[row];
                    double mCpW = rhoCp * uW_face * areaYZ;
                    double mCpE = rhoCp * uE_face * areaYZ;

                    if (mCpE >= 0.0) diag += mCpE;
                    else if (ix < nx - 1) A_mat.addValue(row, idx3D(ix + 1, iy, iz), mCpE);

                    if (mCpW >= 0.0) A_mat.addValue(row, idx3D(ix - 1, iy, iz), -mCpW);
                    else diag += -mCpW;

                    if (iy > 1) {
                        double mCpS = rhoCp * 0.5 * (v[idx3D(ix, iy - 1, iz)] + v[row]) * areaXZ;
                        if (mCpS >= 0.0) A_mat.addValue(row, idx3D(ix, iy - 1, iz), -mCpS);
                        else diag += -mCpS;
                    }
                    if (iy < ny - 2) {
                        double mCpN = rhoCp * 0.5 * (v[row] + v[idx3D(ix, iy + 1, iz)]) * areaXZ;
                        if (mCpN >= 0.0) diag += mCpN;
                        else A_mat.addValue(row, idx3D(ix, iy + 1, iz), mCpN);
                    }

                    if (iz > 1) {
                        double mCpB = rhoCp * 0.5 * (w[idx3D(ix, iy, iz - 1)] + w[row]) * areaXY;
                        if (mCpB >= 0.0) A_mat.addValue(row, idx3D(ix, iy, iz - 1), -mCpB);
                        else diag += -mCpB;
                    }
                    if (iz < nz - 2) {
                        double mCpT = rhoCp * 0.5 * (w[row] + w[idx3D(ix, iy, iz + 1)]) * areaXY;
                        if (mCpT >= 0.0) diag += mCpT;
                        else A_mat.addValue(row, idx3D(ix, iy, iz + 1), mCpT);
                    }

                    // Interior thermal conduction (zero-gradient at adiabatic walls & outlet)
                    if (ix > 1)      { diag += diffThX; A_mat.addValue(row, idx3D(ix - 1, iy, iz), -diffThX); }
                    if (ix < nx - 1) { diag += diffThX; A_mat.addValue(row, idx3D(ix + 1, iy, iz), -diffThX); }
                    if (iy > 1)      { diag += diffThY; A_mat.addValue(row, idx3D(ix, iy - 1, iz), -diffThY); }
                    if (iy < ny - 2) { diag += diffThY; A_mat.addValue(row, idx3D(ix, iy + 1, iz), -diffThY); }
                    if (iz > 1)      { diag += diffThZ; A_mat.addValue(row, idx3D(ix, iy, iz - 1), -diffThZ); }
                    if (iz < nz - 2) { diag += diffThZ; A_mat.addValue(row, idx3D(ix, iy, iz + 1), -diffThZ); }

                    A_mat.addValue(row, row, diag);

                    // Inject bottom-wall conjugate heat flux directly into first active fluid layer (iz == 1)
                    if (iz == 1) {
                        double qWall = wallHeatWatts[iy * nx + ix];
                        if (iy == 1)      qWall += wallHeatWatts[0 * nx + ix];
                        if (iy == ny - 2) qWall += wallHeatWatts[(ny - 1) * nx + ix];
                        rhs[row] = qWall;
                    }
                }
            }
        }

        // Solve Energy PDE every 5 SIMPLE steps (or on final step) since fluid properties are constant
        if ((iter % 5 == 0) || (iter == maxIters - 1) || (iter >= 25 && finalMassRes < 1e-5)) {
            solveSparseSystem3D(A_mat, kluSym, rhs, T, 1e-8);
        }

        if (iter >= 25 && finalMassRes < 1e-5) {
            res.simpleIterations = iter + 1;
            break;
        }
        res.simpleIterations = iter + 1;
    }

    res.converged = (finalMassRes < 1e-4);

    res.continuityResidual = finalMassRes;
    res.volumeFluidTempK = T;
    res.volumePressurePa = p;
    res.volumeSpeedMs.resize(N3D);

    double inletPSum = 0.0;
    int ioCount = 0;
    for (int iz = 1; iz < nz - 1; ++iz) {
        for (int iy = 1; iy < ny - 1; ++iy) {
            inletPSum += p[idx3D(0, iy, iz)];
            ++ioCount;
        }
    }
    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                int id = idx3D(ix, iy, iz);
                res.volumeSpeedMs[id] = std::sqrt(u[id] * u[id] + v[id] * v[id] + w[id] * w[id]);
            }
        }
    }

    res.pressureDropPa = std::max(0.0, inletPSum / std::max(1, ioCount)); // p_out = 0.0 Pa

    double volFlowRateM3s = uIn * (Ly * Hc);
    res.pumpingPowerMw = (res.pressureDropPa * volFlowRateM3s) * 1e3;

    // 5. Extract 2D Depth-Averaged Speed & Local Convective Heat Transfer Coefficient h(x,y)
    res.velocityMagMs.assign(N2D, 0.0);
    res.localConvCoeff.resize(N2D);
    double hSum = 0.0;

    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            int idx2D = iy * nx + ix;
            double sSum = 0.0;
            for (int iz = 0; iz < nz; ++iz) sSum += res.volumeSpeedMs[idx3D(ix, iy, iz)];
            double uAvgCol = std::max(0.05 * uIn, sSum / nz);
            res.velocityMagMs[idx2D] = uAvgCol;

            double finFactor = std::max(1.0, config.finDensityFactor);
            double dhEff = Dh / finFactor;
            double xPos = std::max(0.5 * dx, (ix + 0.5) * dx);
            double reLocal = (props.densityKgM3 * uIn * dhEff) / props.dynamicViscosityPas;
            double gz = reLocal * props.prandtlNumber * (dhEff / xPos);
            // Shah & London wide rectangular duct with one-sided bottom-wall heating (Nu_fd = 5.39)
            double nuLam = 5.39 + (0.024 * gz) / (1.0 + 0.065 * std::pow(gz, 0.75));
            double nuTurb = (reLocal > 2300.0)
                            ? (0.023 * std::pow(reLocal, 0.8) * std::pow(props.prandtlNumber, 0.4))
                            : 0.0;
            double nu = (config.medium == CfdCoolingMedium::LIQUID_WATER_MICROCHANNEL)
                        ? nuLam
                        : std::max(nuLam, nuTurb);

            double hLocal = (nu * props.thermalCondWmK / dhEff) * finFactor;

            res.localConvCoeff[idx2D] = hLocal;
            hSum += hLocal;
        }
    }
    res.avgConvectiveCoeffWm2K = hSum / N2D;

    double pkgThicknessM = std::max(0.1e-3, config.packageThicknessMm * 1e-3);
    res.thermalTimeConstantSec = (2.35e6 * pkgThicknessM) / std::max(res.avgConvectiveCoeffWm2K, 1.0);
    res.cooldownTime95Sec      = 3.0 * res.thermalTimeConstantSec;

    // 6. Mass-Flow-Weighted Bulk Outlet Temp & 2D Conjugate Solid Heat-Spreader PDE
    res.fluidTempK.resize(N2D);
    res.cooledDieTempK.assign(N2D, config.inletTempK);
    res.maxFluidTempK = config.inletTempK;
    res.peakDieTempCooledK = config.inletTempK;

    for (double tf : res.volumeFluidTempK) {
        res.maxFluidTempK = std::max(res.maxFluidTempK, tf);
    }

    // Cup-mixing mass-flow-weighted bulk temperature at outlet (ix == nx - 1)
    double outletMassFluxSum = 0.0;
    double outletEnthalpyFluxSum = 0.0;
    std::vector<double> wallAdjacentTempK(N2D, config.inletTempK);

    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            int idx2D = iy * nx + ix;
            double colMassSum = 0.0;
            double colEnthalpySum = 0.0;

            for (int iz = 1; iz < nz - 1; ++iz) {
                int id = idx3D(ix, iy, iz);
                double mDot = std::max(0.0, props.densityKgM3 * u[id] * areaYZ);
                colMassSum += mDot;
                colEnthalpySum += mDot * res.volumeFluidTempK[id];
                if (ix == nx - 1) {
                    outletMassFluxSum += mDot;
                    outletEnthalpyFluxSum += mDot * res.volumeFluidTempK[id];
                }
            }
            double tBulkCol = (colMassSum > 1e-18)
                ? (colEnthalpySum / colMassSum)
                : res.volumeFluidTempK[idx3D(ix, iy, 1)];
            res.fluidTempK[idx2D] = tBulkCol;
            wallAdjacentTempK[idx2D] = tBulkCol;
        }
    }

    res.outletAvgTempK = (outletMassFluxSum > 1e-18)
        ? (outletEnthalpyFluxSum / outletMassFluxSum)
        : config.inletTempK;

    // Solve 2D Conjugate Silicon/Copper Heat-Spreader Conduction Directly via Sparse LU / KLU:
    // -k_solid * t_pkg * div_2D(grad T_die) + h_local * (T_die - T_fluid_near_wall) = q''_die
    const double kSolidEff = 160.0; // Effective Si + Cu spreader thermal conductivity (W/mK)
    const double gCondX = (kSolidEff * pkgThicknessM * dy) / dx;
    const double gCondY = (kSolidEff * pkgThicknessM * dx) / dy;

    std::vector<std::pair<int, int>> pat2D;
    pat2D.reserve(static_cast<size_t>(N2D) * 5);
    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            int r = iy * nx + ix;
            pat2D.emplace_back(r, r);
            if (ix > 0)      pat2D.emplace_back(r, r - 1);
            if (ix < nx - 1) pat2D.emplace_back(r, r + 1);
            if (iy > 0)      pat2D.emplace_back(r, r - nx);
            if (iy < ny - 1) pat2D.emplace_back(r, r + nx);
        }
    }

    CsrMatrix A_solid;
    A_solid.initialize(N2D, pat2D);
    std::vector<double> rhsSolid(N2D, 0.0);

    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            int idx2D = iy * nx + ix;
            double gConv = res.localConvCoeff[idx2D] * areaXY;
            double diag = gConv;
            rhsSolid[idx2D] = wallHeatWatts[idx2D] + gConv * wallAdjacentTempK[idx2D];

            if (ix > 0)      { diag += gCondX; A_solid.addValue(idx2D, idx2D - 1,  -gCondX); }
            if (ix < nx - 1) { diag += gCondX; A_solid.addValue(idx2D, idx2D + 1,  -gCondX); }
            if (iy > 0)      { diag += gCondY; A_solid.addValue(idx2D, idx2D - nx, -gCondY); }
            if (iy < ny - 1) { diag += gCondY; A_solid.addValue(idx2D, idx2D + nx, -gCondY); }

            A_solid.addValue(idx2D, idx2D, diag);
        }
    }

    KluSymbolicContext kluSolid;
    if (N2D >= KluSolver::KLU_ACTIVATION_THRESHOLD &&
        N2D < IterativeLinearSolvers::ITERATIVE_ACTIVATION_THRESHOLD) {
        kluSolid = KluSolver::analyzeSymbolic(A_solid);
    }
    solveSparseSystem3D(A_solid, kluSolid, rhsSolid, res.cooledDieTempK);

    for (double td : res.cooledDieTempK) {
        res.peakDieTempCooledK = std::max(res.peakDieTempCooledK, td);
    }

    // 7. Trace 3D Lagrangian Streamlines (u, v, w) through Solved 3D Navier-Stokes Velocity Field
    int numStreamY = 7;
    int numStreamZ = 2;
    res.streamlines.clear();
    res.streamlines.reserve(numStreamY * numStreamZ);

    const std::vector<double> zSeeds = { 0.25, 0.60 };
    for (int sz = 0; sz < numStreamZ; ++sz) {
        for (int sy = 0; sy < numStreamY; ++sy) {
            std::vector<CfdStreamlinePoint> line;
            double uPos = 0.0;
            double vPos = 0.12 + 0.76 * (static_cast<double>(sy) / (numStreamY - 1));
            double wPos = zSeeds[sz];
            int maxSteps = nx * 2;
            double dtStep = 0.65 / std::max(1, nx - 1);

            for (int step = 0; step < maxSteps && uPos <= 1.0; ++step) {
                int gx = std::max(0, std::min(nx - 1, static_cast<int>(uPos * (nx - 1))));
                int gy = std::max(1, std::min(ny - 2, static_cast<int>(vPos * (ny - 1))));
                int gz = std::max(1, std::min(nz - 2, static_cast<int>(wPos * (nz - 1))));
                int id = idx3D(gx, gy, gz);

                line.push_back({ uPos, vPos, wPos, res.volumeFluidTempK[id], res.volumeSpeedMs[id] });

                double uNormVel = std::max(0.15, u[id] / uIn);
                double vNormVel = (v[id] / uIn) * (Lx / Ly);
                double wNormVel = (w[id] / uIn) * (Lx / Hc);

                uPos += uNormVel * dtStep;
                vPos = std::max(0.05, std::min(0.95, vPos + vNormVel * dtStep));
                wPos = std::max(0.08, std::min(0.92, wPos + wNormVel * dtStep));
            }
            res.streamlines.push_back(std::move(line));
        }
    }

    return res;
}

