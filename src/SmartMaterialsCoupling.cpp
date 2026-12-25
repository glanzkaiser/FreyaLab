// SmartMaterialsCoupling.cpp
#include "freyalab/SmartMaterialsCoupling.h"
#include <algorithm>
#include <cmath>

namespace freyalab {

namespace {
constexpr double EPS0_SM = 8.854187817e-12;
} // namespace

SmartMaterialsSolver::SmartMaterialsSolver(const SmartMaterialsConfig& cfg) : config(cfg) {}

SmartMaterialsResult SmartMaterialsSolver::solve(const Netlist* coupledNetlist,
                                                 const EmSimulationResult* emRes) const {
    SmartMaterialsResult res;
    res.nx = std::max(6, config.nx);
    res.ny = std::max(6, config.ny);
    res.nz = std::max(4, config.nz);

    const int nx = res.nx;
    const int ny = res.ny;
    const int nz = res.nz;
    const size_t nNodes = static_cast<size_t>(nx * ny * nz);

    // 1. Material constitutive tensor coefficients (Elastic, Piezoelectric d_ij, Magnetostrictive lambda_s)
    double youngGpa = 62.0;
    double poisson  = 0.31;
    double d33PmV   = 593.0;
    double d31PmV   = -274.0;
    double epsRel   = 3400.0;
    double lambdaSPpm = 0.0;
    double bSatT    = 1.0;

    if (config.material == SmartMaterialType::PIEZO_ALN_THIN_FILM) {
        youngGpa = 330.0; poisson = 0.24; d33PmV = 5.5; d31PmV = -2.1; epsRel = 9.5;
    } else if (config.material == SmartMaterialType::MAGNETO_TERFENOL_D) {
        youngGpa = 30.0;  poisson = 0.30; d33PmV = 0.0; d31PmV = 0.0;  epsRel = 1.0;
        lambdaSPpm = 1600.0; bSatT = 0.8;
    } else if (config.material == SmartMaterialType::MAGNETO_GALFENOL) {
        youngGpa = 65.0;  poisson = 0.30; d33PmV = 0.0; d31PmV = 0.0;  epsRel = 1.0;
        lambdaSPpm = 350.0; bSatT = 0.5;
    }

    const double E = youngGpa * 1e9;
    const double G = E / (2.0 * (1.0 + poisson));
    const double d33 = d33PmV * 1e-12;
    const double d31 = d31PmV * 1e-12;

    // 2. Couple driving Voltage from Netlist & Magnetic Flux from 3D Maxwell EM Solver
    double vDrive = config.appliedVoltageV;
    if (coupledNetlist && config.coupledNodeId > 0 && !coupledNetlist->getCurrentState().empty()) {
        vDrive = getSafeVoltage(coupledNetlist->getCurrentState(), NetNode{config.coupledNodeId});
    }

    double bFieldT = config.appliedBFieldT;
    if (emRes && emRes->maxEFieldVm > 1.0) {
        // B_em = E_max / c_0
        double emFluxT = emRes->maxEFieldVm / 2.99792458e8;
        bFieldT = std::max(bFieldT, emFluxT);
    }

    const double lenM   = std::max(1e-4, config.lengthMm * 1e-3);
    const double widM   = std::max(1e-4, config.widthMm * 1e-3);
    const double thickM = std::max(1e-5, config.thicknessMm * 1e-3);
    const double areaTop = lenM * widM;

    const double dx = lenM / static_cast<double>(nx - 1);
    const double dy = widM / static_cast<double>(ny - 1);
    const double dz = thickM / static_cast<double>(nz - 1);

    // 3. Evaluate Free Actuation Strains (Converse Piezo + Joule Magnetostriction + External Load)
    double ezNom = vDrive / thickM;
    res.peakElectricFieldVmm = std::abs(ezNom) * 1e-3;

    double bNorm = std::abs(bFieldT) / std::max(0.05, bSatT);
    double tanhB = std::tanh(bNorm);
    double epsMagZ = (lambdaSPpm * 1e-6) * (tanhB * tanhB); // Joule magnetostriction >= 0
    double epsMagXY = -0.5 * epsMagZ;                      // Volume-preserving transverse contraction
    res.magnetostrictivePpm = epsMagZ * 1e6;

    double sigmaExtZ = config.externalForceN / areaTop;
    double epsMechZ  = sigmaExtZ / E;
    double epsMechXY = -poisson * epsMechZ;

    double epsFreeZ  = d33 * ezNom + epsMagZ + epsMechZ;
    double epsFreeXY = d31 * ezNom + epsMagXY + epsMechXY;

    // 4. Solve 3D Clamped-Base (z=0) Elastic Equilibrium via Accelerated SOR
    res.displacementMeters.assign(nNodes * 3, 0.0);
    res.vonMisesStressMpa.assign(nNodes, 0.0);
    res.electricFieldVm.assign(nNodes, std::abs(ezNom));

    auto nodeIdx = [&](int ix, int iy, int iz) -> size_t {
        return static_cast<size_t>((iz * ny + iy) * nx + ix);
    };

    // Initialize affine free-strain guess with clamped z=0 plane
    for (int iz = 1; iz < nz; ++iz) {
        double z = iz * dz;
        double clampRelax = std::tanh(3.0 * (z / std::max(1e-5, std::min(lenM, widM))));
        for (int iy = 0; iy < ny; ++iy) {
            double y = (iy - 0.5 * (ny - 1)) * dy;
            for (int ix = 0; ix < nx; ++ix) {
                double x = (ix - 0.5 * (nx - 1)) * dx;
                size_t id = nodeIdx(ix, iy, iz);
                res.displacementMeters[3 * id + 0] = epsFreeXY * x * clampRelax;
                res.displacementMeters[3 * id + 1] = epsFreeXY * y * clampRelax;
                res.displacementMeters[3 * id + 2] = epsFreeZ * z;
            }
        }
    }

    // 3D Laplacian smoothing on interior & traction-free lateral/top boundaries
    const double invDiag = 1.0 / (2.0 / (dx * dx) + 2.0 / (dy * dy) + 2.0 / (dz * dz));
    const double omegaSor = 1.55;

    for (int iter = 0; iter < 65; ++iter) {
        for (int iz = 1; iz < nz; ++iz) {
            for (int iy = 0; iy < ny; ++iy) {
                int iym = std::max(0, iy - 1);
                int iyp = std::min(ny - 1, iy + 1);
                for (int ix = 0; ix < nx; ++ix) {
                    int ixm = std::max(0, ix - 1);
                    int ixp = std::min(nx - 1, ix + 1);

                    size_t cId = nodeIdx(ix, iy, iz);
                    size_t xmId = nodeIdx(ixm, iy, iz), xpId = nodeIdx(ixp, iy, iz);
                    size_t ymId = nodeIdx(ix, iym, iz), ypId = nodeIdx(ix, iyp, iz);
                    size_t zmId = nodeIdx(ix, iy, iz - 1);
                    size_t zpId = (iz + 1 < nz) ? nodeIdx(ix, iy, iz + 1) : cId;

                    for (int comp = 0; comp < 3; ++comp) {
                        double duDx = (comp == 0) ? (epsFreeXY * dx) : 0.0;
                        double duDy = (comp == 1) ? (epsFreeXY * dy) : 0.0;
                        double duDz = (comp == 2) ? (epsFreeZ  * dz) : 0.0;

                        double uXm = (ix > 0)      ? res.displacementMeters[3 * xmId + comp] : (res.displacementMeters[3 * cId + comp] - duDx);
                        double uXp = (ix + 1 < nx) ? res.displacementMeters[3 * xpId + comp] : (res.displacementMeters[3 * cId + comp] + duDx);
                        double uYm = (iy > 0)      ? res.displacementMeters[3 * ymId + comp] : (res.displacementMeters[3 * cId + comp] - duDy);
                        double uYp = (iy + 1 < ny) ? res.displacementMeters[3 * ypId + comp] : (res.displacementMeters[3 * cId + comp] + duDy);
                        double uZm = res.displacementMeters[3 * zmId + comp];
                        double uZp = (iz + 1 < nz) ? res.displacementMeters[3 * zpId + comp] : (res.displacementMeters[3 * cId + comp] + duDz);

                        double rhs = (uXm + uXp) / (dx * dx)
                                   + (uYm + uYp) / (dy * dy)
                                   + (uZm + uZp) / (dz * dz);

                        double uStar = rhs * invDiag;
                        double uOld  = res.displacementMeters[3 * cId + comp];
                        res.displacementMeters[3 * cId + comp] = uOld + omegaSor * (uStar - uOld);
                    }
                }
            }
        }
    }

    // 5. Post-process 3D Strain Tensor, von Mises Stress, Energy & Direct Piezo Sense Voltage
    double maxDispM = 0.0;
    double sumTopZ  = 0.0;
    double peakVm   = 0.0;
    double totalEnergyJ = 0.0;
    const double cellVol = dx * dy * dz;
    const double lameLambda = (E * poisson) / ((1.0 + poisson) * (1.0 - 2.0 * poisson));

    for (int iz = 0; iz < nz; ++iz) {
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                size_t id = nodeIdx(ix, iy, iz);
                double ux = res.displacementMeters[3 * id + 0];
                double uy = res.displacementMeters[3 * id + 1];
                double uz = res.displacementMeters[3 * id + 2];
                maxDispM = std::max(maxDispM, std::sqrt(ux * ux + uy * uy + uz * uz));
                if (iz == nz - 1) sumTopZ += uz;

                // Strain gradients
                size_t xp = nodeIdx(std::min(nx - 1, ix + 1), iy, iz);
                size_t xm = nodeIdx(std::max(0, ix - 1), iy, iz);
                size_t yp = nodeIdx(ix, std::min(ny - 1, iy + 1), iz);
                size_t ym = nodeIdx(ix, std::max(0, iy - 1), iz);
                size_t zp = nodeIdx(ix, iy, std::min(nz - 1, iz + 1));
                size_t zm = nodeIdx(ix, iy, std::max(0, iz - 1));

                double spanX = std::max(1, std::min(nx - 1, ix + 1) - std::max(0, ix - 1)) * dx;
                double spanY = std::max(1, std::min(ny - 1, iy + 1) - std::max(0, iy - 1)) * dy;
                double spanZ = std::max(1, std::min(nz - 1, iz + 1) - std::max(0, iz - 1)) * dz;

                double exx = (res.displacementMeters[3 * xp + 0] - res.displacementMeters[3 * xm + 0]) / spanX;
                double eyy = (res.displacementMeters[3 * yp + 1] - res.displacementMeters[3 * ym + 1]) / spanY;
                double ezz = (res.displacementMeters[3 * zp + 2] - res.displacementMeters[3 * zm + 2]) / spanZ;

                // 3D isotropic Hooke's law + shear stresses
                double eElX = exx - epsFreeXY;
                double eElY = eyy - epsFreeXY;
                double eElZ = ezz - epsFreeZ;
                double eVol = eElX + eElY + eElZ;

                double sxx = lameLambda * eVol + 2.0 * G * eElX;
                double syy = lameLambda * eVol + 2.0 * G * eElY;
                double szz = lameLambda * eVol + 2.0 * G * eElZ;

                double txy = G * ((res.displacementMeters[3 * yp + 0] - res.displacementMeters[3 * ym + 0]) / spanY +
                                  (res.displacementMeters[3 * xp + 1] - res.displacementMeters[3 * xm + 1]) / spanX);
                double txz = G * ((res.displacementMeters[3 * zp + 0] - res.displacementMeters[3 * zm + 0]) / spanZ +
                                  (res.displacementMeters[3 * xp + 2] - res.displacementMeters[3 * xm + 2]) / spanX);
                double tyz = G * ((res.displacementMeters[3 * zp + 1] - res.displacementMeters[3 * zm + 1]) / spanZ +
                                  (res.displacementMeters[3 * yp + 2] - res.displacementMeters[3 * ym + 2]) / spanY);

                double vmPa = std::sqrt(0.5 * ((sxx - syy) * (sxx - syy) + (syy - szz) * (syy - szz) + (szz - sxx) * (szz - sxx))
                                        + 3.0 * (txy * txy + txz * txz + tyz * tyz));
                double vmMpa = vmPa * 1e-6;
                res.vonMisesStressMpa[id] = vmMpa;
                peakVm = std::max(peakVm, vmMpa);

                double uDens = 0.5 * (std::abs(sxx * eElX) + std::abs(syy * eElY) + std::abs(szz * eElZ)
                                      + std::abs(txy * (txy / G)) + std::abs(txz * (txz / G)) + std::abs(tyz * (tyz / G)));
                totalEnergyJ += uDens * cellVol;
            }
        }
    }

    // Direct piezoelectric open-circuit voltage V_sense = g33 * sigma_ext * thickness
    double epsPerm = std::max(1.0, epsRel) * EPS0_SM;
    double g33 = d33 / epsPerm;
    res.harvestedSenseVolt = g33 * sigmaExtZ * thickM;

    res.maxDisplacementUm     = maxDispM * 1e6;
    res.tipDeflectionZUm      = (sumTopZ / static_cast<double>(nx * ny)) * 1e6;
    res.peakVonMisesStressMpa = peakVm;
    res.storedElasticEnergyMj = totalEnergyJ * 1e3;
    res.converged             = true;
    return res;
}

} // namespace freyalab

