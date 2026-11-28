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
    std::vector<double>& sol)
{
    int n = A.numRows;
    // Tier 3 (>= 1,500 cells): OpenMP-Parallel ILU(0)-BiCGSTAB with warm-start initial guess
    if (n >= IterativeLinearSolvers::ITERATIVE_ACTIVATION_THRESHOLD) {
        if (static_cast<int>(sol.size()) != n) {
            sol.assign(n, 0.0);
        }
        IterativeLinearSolvers::solveBiCgStabIlu0(A, rhs, sol, 600, 1e-6);
        // Accept best iterative state; never fall back to direct 3D LU on large 3D CFD grids
        return;
    }

    // Tier 2 (300 .. 1,499 cells): Cached BTF + AMD KLU direct sparse solver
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
    double dy = Ly / std::max(1, ny - 1);
    double dz = Hc / std::max(1, nz);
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

    CsrMatrix patternMat;
    patternMat.initialize(N3D, pattern);
    KluSymbolicContext kluSym;
    if (N3D >= KluSolver::KLU_ACTIVATION_THRESHOLD &&
        N3D < IterativeLinearSolvers::ITERATIVE_ACTIVATION_THRESHOLD) {
        kluSym = KluSolver::analyzeSymbolic(patternMat);
    }


    // 2. Map Chiplet Heat Sources onto Bottom Conjugate Wall (iz == 0) & Darcy Fin Resistance Field
    std::vector<double> wallHeatWatts(N2D, 0.0);
    std::vector<double> darcyDrag3D(N3D, 0.0);
    double totalInjectedW = 0.0;

    // Base Darcy-Brinkman porous fin drag across channel: S_darcy = (12 * mu / Dh^2) * (finDensity - 1)
    double baseDarcy = (12.0 * props.dynamicViscosityPas / (Dh * Dh)) * std::max(0.0, config.finDensityFactor - 1.0);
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

                    // Local pin-fin / chiplet pedestal drag in lower half of channel (iz <= nz/2)
                    for (int iz = 0; iz <= nz / 2; ++iz) {
                        darcyDrag3D[idx3D(gx, gy, iz)] += 2.5 * baseDarcy * volCell;
                    }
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
    std::vector<double> aP_mom(N3D, 1.0); // Diagonal momentum coefficient V_P / a_P for Rhie-Chow

    const double alphaMom = 0.65; // Momentum under-relaxation factor
    const double alphaP   = 0.30; // Pressure-correction under-relaxation factor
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
        // Shared momentum matrix coefficients (upwind convection + viscous diffusion + Darcy drag)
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

                    // Y-convection & viscous diffusion
                    double fY = props.densityKgM3 * vP * areaXZ;
                    if (fY >= 0.0) {
                        diag += fY + diffMomY;
                        A_mat.addValue(row, idx3D(ix, iy - 1, iz), -(fY + diffMomY));
                    } else {
                        diag += diffMomY;
                        A_mat.addValue(row, idx3D(ix, iy - 1, iz), -diffMomY);
                    }
                    if (fY < 0.0) {
                        diag += (-fY) + diffMomY;
                        A_mat.addValue(row, idx3D(ix, iy + 1, iz), -((-fY) + diffMomY));
                    } else {
                        diag += diffMomY;
                        A_mat.addValue(row, idx3D(ix, iy + 1, iz), -diffMomY);
                    }

                    // Z-convection & viscous diffusion
                    double fZ = props.densityKgM3 * wP * areaXY;
                    if (fZ >= 0.0) {
                        diag += fZ + diffMomZ;
                        A_mat.addValue(row, idx3D(ix, iy, iz - 1), -(fZ + diffMomZ));
                    } else {
                        diag += diffMomZ;
                        A_mat.addValue(row, idx3D(ix, iy, iz - 1), -diffMomZ);
                    }
                    if (fZ < 0.0) {
                        diag += (-fZ) + diffMomZ;
                        A_mat.addValue(row, idx3D(ix, iy, iz + 1), -((-fZ) + diffMomZ));
                    } else {
                        diag += diffMomZ;
                        A_mat.addValue(row, idx3D(ix, iy, iz + 1), -diffMomZ);
                    }

                    // Patankar implicit under-relaxation: (a_P / alpha) * u* = sum(a_nb u*_nb) + S + ((1-alpha)/alpha)*a_P * u^n
                    double aRelax = diag / alphaMom;
                    aP_mom[row] = aRelax;
                    A_mat.addValue(row, row, aRelax);

                    // Central pressure gradient force: -grad(p) * V_cell
                    double pW = p[idx3D(ix - 1, iy, iz)];
                    double pE = (ix < nx - 1) ? p[idx3D(ix + 1, iy, iz)] : 0.0; // Outlet p_out = 0 Pa gauge
                    double dpdx = (ix < nx - 1) ? (pE - pW) / (2.0 * dx) : (0.0 - pW) / dx;

                    double pS = p[idx3D(ix, iy - 1, iz)];
                    double pN = p[idx3D(ix, iy + 1, iz)];
                    double dpdy = (pN - pS) / (2.0 * dy);

                    double pB = p[idx3D(ix, iy, iz - 1)];
                    double pT = p[idx3D(ix, iy, iz + 1)];
                    double dpdz = (pT - pB) / (2.0 * dz);

                    // Boussinesq thermal buoyancy body force along +Z: f_bz = rho * beta * (T - T_in) * g * V_cell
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

        // --- STEP 4B: Assemble & Solve 3D Pressure-Correction Poisson Equation (div(u) = 0) ---
        A_mat.zero();
        std::fill(rhs.begin(), rhs.end(), 0.0);
        double maxImbalance = 0.0;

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

                    double dP = volCell / std::max(aP_mom[row], 1e-12);
                    double diagP = 0.0;
                    double massImbalance = 0.0;

                    // East face (+X)
                    int idE = idx3D(ix + 1, iy, iz);
                    double dE = 0.5 * (dP + volCell / std::max(aP_mom[idE], 1e-12));
                    double cE = props.densityKgM3 * dE * (areaYZ / dx);
                    diagP += cE;
                    A_mat.addValue(row, idE, -cE);
                    massImbalance += props.densityKgM3 * 0.5 * (uStar[row] + uStar[idE]) * areaYZ;

                    // West face (-X)
                    if (ix > 0) {
                        int idW = idx3D(ix - 1, iy, iz);
                        double dW = 0.5 * (dP + volCell / std::max(aP_mom[idW], 1e-12));
                        double cW = props.densityKgM3 * dW * (areaYZ / dx);
                        diagP += cW;
                        A_mat.addValue(row, idW, -cW);
                        massImbalance -= props.densityKgM3 * 0.5 * (uStar[idW] + uStar[row]) * areaYZ;
                    } else {
                        // Prescribed inlet mass flux ONLY on interior flow cross-section (0 on no-slip walls)
                        bool isDuctWall = (iy == 0 || iy == ny - 1 || iz == 0 || iz == nz - 1);
                        double uFaceIn = isDuctWall ? 0.0 : uIn;
                        massImbalance -= props.densityKgM3 * uFaceIn * areaYZ;
                    }

                    // North face (+Y)
                    if (iy < ny - 1) {
                        int idN = idx3D(ix, iy + 1, iz);
                        double dN = 0.5 * (dP + volCell / std::max(aP_mom[idN], 1e-12));
                        double cN = props.densityKgM3 * dN * (areaXZ / dy);
                        diagP += cN;
                        A_mat.addValue(row, idN, -cN);
                        massImbalance += props.densityKgM3 * 0.5 * (vStar[row] + vStar[idN]) * areaXZ;
                    }

                    // South face (-Y)
                    if (iy > 0) {
                        int idS = idx3D(ix, iy - 1, iz);
                        double dS = 0.5 * (dP + volCell / std::max(aP_mom[idS], 1e-12));
                        double cS = props.densityKgM3 * dS * (areaXZ / dy);
                        diagP += cS;
                        A_mat.addValue(row, idS, -cS);
                        massImbalance -= props.densityKgM3 * 0.5 * (vStar[idS] + vStar[row]) * areaXZ;
                    }

                    // Top face (+Z)
                    if (iz < nz - 1) {
                        int idT = idx3D(ix, iy, iz + 1);
                        double dT = 0.5 * (dP + volCell / std::max(aP_mom[idT], 1e-12));
                        double cT = props.densityKgM3 * dT * (areaXY / dz);
                        diagP += cT;
                        A_mat.addValue(row, idT, -cT);
                        massImbalance += props.densityKgM3 * 0.5 * (wStar[row] + wStar[idT]) * areaXY;
                    }

                    // Bottom face (-Z)
                    if (iz > 0) {
                        int idB = idx3D(ix, iy, iz - 1);
                        double dB = 0.5 * (dP + volCell / std::max(aP_mom[idB], 1e-12));
                        double cB = props.densityKgM3 * dB * (areaXY / dz);
                        diagP += cB;
                        A_mat.addValue(row, idB, -cB);
                        massImbalance -= props.densityKgM3 * 0.5 * (wStar[idB] + wStar[row]) * areaXY;
                    }

                    A_mat.addValue(row, row, std::max(diagP, 1e-18));
                    rhs[row] = -massImbalance;
                    maxImbalance = std::max(maxImbalance, std::abs(massImbalance));
                }
            }
        }

        solveSparseSystem3D(A_mat, kluSym, rhs, pPrime);
        double inletMassRef = std::max(1e-12, props.densityKgM3 * uIn * areaYZ);
        finalMassRes = maxImbalance / inletMassRef;

        // --- STEP 4C: Correct Cell Pressure & Velocities ---
        for (int iz = 0; iz < nz; ++iz) {
            for (int iy = 0; iy < ny; ++iy) {
                for (int ix = 0; ix < nx; ++ix) {
                    int row = idx3D(ix, iy, iz);
                    if (ix == nx - 1) {
                        p[row] = 0.0; // Fixed outlet gauge pressure
                    } else {
                        double dpStep = std::max(-5e4, std::min(5e4, alphaP * pPrime[row]));
                        p[row] += dpStep;
                    }

                    if (ix == 0 || iy == 0 || iy == ny - 1 || iz == 0 || iz == nz - 1) {
                        u[row] = (ix == 0) ? uIn : 0.0;
                        v[row] = 0.0;
                        w[row] = 0.0;
                        continue;
                    }

                    double dP = volCell / std::max(aP_mom[row], 1e-12);
                    double ppW = pPrime[idx3D(ix - 1, iy, iz)];
                    double ppE = (ix < nx - 1) ? pPrime[idx3D(ix + 1, iy, iz)] : 0.0;
                    double dppx = (ix < nx - 1) ? (ppE - ppW) / (2.0 * dx) : (0.0 - ppW) / dx;

                    double dppy = (pPrime[idx3D(ix, iy + 1, iz)] - pPrime[idx3D(ix, iy - 1, iz)]) / (2.0 * dy);
                    double dppz = (pPrime[idx3D(ix, iy, iz + 1)] - pPrime[idx3D(ix, iy, iz - 1)]) / (2.0 * dz);

                    u[row] = uStar[row] - dP * dppx;
                    v[row] = vStar[row] - dP * dppy;
                    w[row] = wStar[row] - dP * dppz;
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

                    double diag = 0.0;
                    double uVel = u[row], vVel = v[row], wVel = w[row];

                    double advX = rhoCp * std::abs(uVel) * areaYZ;
                    if (uVel >= 0.0) {
                        diag += advX;
                        A_mat.addValue(row, idx3D(ix - 1, iy, iz), -advX);
                    } else if (ix < nx - 1) {
                        diag += advX;
                        A_mat.addValue(row, idx3D(ix + 1, iy, iz), -advX);
                    }

                    double advY = rhoCp * std::abs(vVel) * areaXZ;
                    if (vVel >= 0.0 && iy > 0) {
                        diag += advY;
                        A_mat.addValue(row, idx3D(ix, iy - 1, iz), -advY);
                    } else if (vVel < 0.0 && iy < ny - 1) {
                        diag += advY;
                        A_mat.addValue(row, idx3D(ix, iy + 1, iz), -advY);
                    }

                    double advZ = rhoCp * std::abs(wVel) * areaXY;
                    if (wVel >= 0.0 && iz > 0) {
                        diag += advZ;
                        A_mat.addValue(row, idx3D(ix, iy, iz - 1), -advZ);
                    } else if (wVel < 0.0 && iz < nz - 1) {
                        diag += advZ;
                        A_mat.addValue(row, idx3D(ix, iy, iz + 1), -advZ);
                    }

                    diag += diffThX;
                    A_mat.addValue(row, idx3D(ix - 1, iy, iz), -diffThX);
                    if (ix < nx - 1) { diag += diffThX; A_mat.addValue(row, idx3D(ix + 1, iy, iz), -diffThX); }
                    if (iy > 0)      { diag += diffThY; A_mat.addValue(row, idx3D(ix, iy - 1, iz), -diffThY); }
                    if (iy < ny - 1) { diag += diffThY; A_mat.addValue(row, idx3D(ix, iy + 1, iz), -diffThY); }
                    // Effective vertical thermal conductance (enhanced at bottom wall iz==0 by convective boundary layer)
                    double effDiffZ = diffThZ;
                    if (iz == 0) {
                        double xPosEst = std::max(dx * 0.5, ix * dx);
                        double reEst = (props.densityKgM3 * uIn * Dh) / props.dynamicViscosityPas;
                        double gzEst = reEst * props.prandtlNumber * (Dh / xPosEst);
                        double nuEst = 3.66 + (0.0668 * gzEst) / (1.0 + 0.04 * std::pow(gzEst, 2.0 / 3.0));
                        double hEst  = (nuEst * props.thermalCondWmK / Dh) * config.finDensityFactor;
                        effDiffZ = std::max(diffThZ, hEst * areaXY);
                    }

                    if (iz > 0)      { diag += diffThZ;  A_mat.addValue(row, idx3D(ix, iy, iz - 1), -diffThZ); }
                    if (iz < nz - 1) { diag += effDiffZ; A_mat.addValue(row, idx3D(ix, iy, iz + 1), -effDiffZ); }

                    A_mat.addValue(row, row, diag);
                    if (iz == 0) {
                        rhs[row] = wallHeatWatts[iy * nx + ix];
                    }
                }
            }
        }

        solveSparseSystem3D(A_mat, kluSym, rhs, T);

        if (iter >= 6 && finalMassRes < 5e-3) {
            res.simpleIterations = iter + 1;
            break;
        }
        res.simpleIterations = iter + 1;
    }

    res.converged = true;
    res.continuityResidual = finalMassRes;
    res.volumeFluidTempK = T;
    res.volumePressurePa = p;
    res.volumeSpeedMs.resize(N3D);

    double inletPSum = 0.0, outletPSum = 0.0;
    int ioCount = ny * nz;
    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            inletPSum  += p[idx3D(0, iy, iz)];
            outletPSum += p[idx3D(nx - 1, iy, iz)];
            for (int ix = 0; ix < nx; ++ix) {
                int id = idx3D(ix, iy, iz);
                res.volumeSpeedMs[id] = std::sqrt(u[id] * u[id] + v[id] * v[id] + w[id] * w[id]);
            }
        }
    }

    res.pressureDropPa = std::max(0.0, (inletPSum - outletPSum) / std::max(1, ioCount));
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

            double xPos = std::max(dx * 0.5, ix * dx);
            double reLocal = (props.densityKgM3 * uAvgCol * Dh) / props.dynamicViscosityPas;
            double gz = reLocal * props.prandtlNumber * (Dh / xPos);
            double nuLam = 3.66 + (0.0668 * gz) / (1.0 + 0.04 * std::pow(gz, 2.0 / 3.0));
            double nuTurb = (reLocal > 2300.0)
                            ? (0.023 * std::pow(reLocal, 0.8) * std::pow(props.prandtlNumber, 0.4))
                            : 0.0;
            double nu = std::max(nuLam, nuTurb);

            double hLocal = (nu * props.thermalCondWmK / Dh) * config.finDensityFactor;
            res.localConvCoeff[idx2D] = hLocal;
            hSum += hLocal;
        }
    }
    res.avgConvectiveCoeffWm2K = hSum / N2D;

    double pkgThicknessM = std::max(0.1e-3, config.packageThicknessMm * 1e-3);
    res.thermalTimeConstantSec = (2.35e6 * pkgThicknessM) / std::max(res.avgConvectiveCoeffWm2K, 1.0);
    res.cooldownTime95Sec      = 3.0 * res.thermalTimeConstantSec;

    // 6. Conjugate Interface Jump T_die(x,y) = T_fluid(x,y,z=0) + q''(x,y) / h(x,y)
    res.fluidTempK.resize(N2D);
    res.cooledDieTempK.resize(N2D);
    res.maxFluidTempK = config.inletTempK;
    res.peakDieTempCooledK = config.inletTempK;

    for (double tf : res.volumeFluidTempK) {
        res.maxFluidTempK = std::max(res.maxFluidTempK, tf);
    }

    double outletTempSum = 0.0;
    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            int idx2D = iy * nx + ix;
            double tWallFluid = res.volumeFluidTempK[idx3D(ix, iy, 0)];
            res.fluidTempK[idx2D] = tWallFluid;

            if (ix == nx - 1) {
                double colSum = 0.0;
                for (int iz = 0; iz < nz; ++iz) colSum += res.volumeFluidTempK[idx3D(ix, iy, iz)];
                outletTempSum += (colSum / nz);
            }

            double qFlux = wallHeatWatts[idx2D] / areaXY;
            double filmDeltaT = qFlux / std::max(res.localConvCoeff[idx2D], 1.0);
            res.cooledDieTempK[idx2D] = tWallFluid + filmDeltaT;
        }
    }
    res.outletAvgTempK = outletTempSum / ny;

    // Lateral silicon heat-spreader diffusion smoothing
    for (int sPass = 0; sPass < 2; ++sPass) {
        std::vector<double> smoothed = res.cooledDieTempK;
        for (int iy = 1; iy < ny - 1; ++iy) {
            for (int ix = 1; ix < nx - 1; ++ix) {
                int idx = iy * nx + ix;
                smoothed[idx] = 0.52 * res.cooledDieTempK[idx] +
                                0.12 * (res.cooledDieTempK[idx - 1] + res.cooledDieTempK[idx + 1] +
                                        res.cooledDieTempK[idx - nx] + res.cooledDieTempK[idx + nx]);
            }
        }
        res.cooledDieTempK = std::move(smoothed);
    }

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
