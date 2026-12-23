// ElectroThermal.cpp
#include "freyalab/ElectroThermal.h"
#include "freyalab/IterativeLinearSolvers.h"
#include "freyalab/KLU.h"
#include "freyalab/math.h"
#include <algorithm>
#include <cmath>
#include <set>

namespace {

struct ZSliceMaterial {
    double dz = 100.0e-6;
    double kInPlane = 148.0;
    double kThroughPlane = 148.0;
    double rhoCp = 1.63e6;
    bool isFinLayer = false;
    double finAreaMult = 1.0;
};

} // namespace

ElectroThermalSolver::ElectroThermalSolver(const ThermalGridConfig& cfg)
    : config(cfg), minTempK(cfg.ambientTempK), maxTempK(cfg.ambientTempK)
{
    rebuildSliceMetadata();
    int totalCells = std::max(1, config.nx * config.ny * totalSlicesZ);
    tempFieldK.assign(totalCells, config.ambientTempK);
}

void ElectroThermalSolver::setConfig(const ThermalGridConfig& newCfg) {
    config = newCfg;
    patternCached = false;
    rebuildSliceMetadata();
    int totalCells = std::max(1, config.nx * config.ny * totalSlicesZ);
    tempFieldK.assign(totalCells, config.ambientTempK);
    minTempK = config.ambientTempK;
    maxTempK = config.ambientTempK;
}

void ElectroThermalSolver::rebuildSliceMetadata() {
    layerStartSliceZ.clear();
    if (!config.stackup.empty()) {
        int zCount = 0;
        for (const auto& layer : config.stackup) {
            layerStartSliceZ.push_back(zCount);
            zCount += std::max(1, layer.zSubdivisions);
        }
        totalSlicesZ = std::max(1, zCount);
        config.nz = totalSlicesZ;
    } else {
        totalSlicesZ = std::max(1, config.nz);
        for (int k = 0; k < totalSlicesZ; ++k) {
            layerStartSliceZ.push_back(k);
        }
    }
}

void ElectroThermalSolver::resetToAmbient() {
    std::fill(tempFieldK.begin(), tempFieldK.end(), config.ambientTempK);
    minTempK = config.ambientTempK;
    maxTempK = config.ambientTempK;
}

std::vector<double> ElectroThermalSolver::getLayerSliceK(int layerZ) const {
    int nzEff = std::max(1, totalSlicesZ);
    int clampedZ = std::max(0, std::min(layerZ, nzEff - 1));
    int sliceSize = config.nx * config.ny;
    std::vector<double> slice(sliceSize, config.ambientTempK);
    int offset = clampedZ * sliceSize;
    for (int i = 0; i < sliceSize && (offset + i) < static_cast<int>(tempFieldK.size()); ++i) {
        slice[i] = tempFieldK[offset + i];
    }
    return slice;
}

std::vector<double> ElectroThermalSolver::solveSteadyStateThermal(const std::vector<ThermalHeatSource>& sources) {
    return assembleAndSolveFvm(sources, 0.0);
}

std::vector<double> ElectroThermalSolver::stepTransientThermal(const std::vector<ThermalHeatSource>& sources, double dt) {
    double safeDt = std::max(dt, 1e-15);
    return assembleAndSolveFvm(sources, safeDt);
}

std::vector<double> ElectroThermalSolver::assembleAndSolveFvm(
    const std::vector<ThermalHeatSource>& sources,
    double dtTransient)
{
    const int nx = std::max(2, config.nx);
    const int ny = std::max(2, config.ny);
    const int nz = std::max(1, totalSlicesZ);
    const int totalCells = nx * ny * nz;

    if (static_cast<int>(tempFieldK.size()) != totalCells) {
        tempFieldK.assign(totalCells, config.ambientTempK);
    }

    // Build per-Z-slice material properties (supports both N-layer stackup & legacy 2-layer config)
    std::vector<ZSliceMaterial> slices(nz);
    if (!config.stackup.empty()) {
        int zCursor = 0;
        for (const auto& layer : config.stackup) {
            int sub = std::max(1, layer.zSubdivisions);
            double dzSub = std::max(1e-9, layer.thicknessM / static_cast<double>(sub));
            for (int s = 0; s < sub && zCursor < nz; ++s, ++zCursor) {
                slices[zCursor].dz            = dzSub;
                slices[zCursor].kInPlane      = std::max(1e-6, layer.kInPlaneWmK);
                slices[zCursor].kThroughPlane = std::max(1e-6, layer.kThroughPlaneWmK);
                slices[zCursor].rhoCp         = std::max(1.0, layer.rhoCpJm3K);
                slices[zCursor].isFinLayer    = layer.isHeatsinkFinLayer;
                slices[zCursor].finAreaMult   = std::max(1.0, layer.finAreaMultiplier);
            }
        }
    } else {
        for (int iz = 0; iz < nz; ++iz) {
            bool isDie = (iz == 0);
            slices[iz].dz            = std::max(1e-9, config.layerThickM);
            slices[iz].kInPlane      = isDie ? config.kSilicon : config.kPackage;
            slices[iz].kThroughPlane = isDie ? config.kSilicon : config.kPackage;
            slices[iz].rhoCp         = isDie ? config.rhoCpSilicon : config.rhoCpPackage;
            slices[iz].isFinLayer    = (iz == nz - 1);
            slices[iz].finAreaMult   = 1.0;
        }
    }

    // Lateral voxel dimensions [m]
    const double dx = config.dieWidthM / static_cast<double>(nx);
    const double dy = config.dieHeightM / static_cast<double>(ny);
    const double areaZ = dx * dy; // Horizontal XY interface area [m^2]

    auto cellIndex = [nx, ny](int ix, int iy, int iz) -> int {
        return (iz * ny + iy) * nx + ix;
    };

    // 1. Build or reuse 7-point FVM CSR sparsity pattern & KLU symbolic analysis
    if (!patternCached || cachedTotalCells != totalCells) {
        cachedPattern = CsrMatrix{};
        cachedPattern.numRows = totalCells;
        cachedPattern.rowPointers.resize(totalCells + 1, 0);

        std::vector<std::set<int>> rowColSets(totalCells);
        for (int iz = 0; iz < nz; ++iz) {
            for (int iy = 0; iy < ny; ++iy) {
                for (int ix = 0; ix < nx; ++ix) {
                    int p = cellIndex(ix, iy, iz);
                    rowColSets[p].insert(p);
                    if (ix > 0)      rowColSets[p].insert(cellIndex(ix - 1, iy, iz));
                    if (ix < nx - 1) rowColSets[p].insert(cellIndex(ix + 1, iy, iz));
                    if (iy > 0)      rowColSets[p].insert(cellIndex(ix, iy - 1, iz));
                    if (iy < ny - 1) rowColSets[p].insert(cellIndex(ix, iy + 1, iz));
                    if (iz > 0)      rowColSets[p].insert(cellIndex(ix, iy, iz - 1));
                    if (iz < nz - 1) rowColSets[p].insert(cellIndex(ix, iy, iz + 1));
                }
            }
        }

        int nnz = 0;
        for (int r = 0; r < totalCells; ++r) {
            cachedPattern.rowPointers[r] = nnz;
            for (int c : rowColSets[r]) {
                cachedPattern.colIndices.push_back(c);
                nnz++;
            }
        }
        cachedPattern.rowPointers[totalCells] = nnz;
        cachedPattern.values.assign(nnz, 0.0);

        cachedTotalCells = totalCells;
        patternCached = true;

        if (totalCells >= KluSolver::KLU_ACTIVATION_THRESHOLD &&
            totalCells < IterativeLinearSolvers::ITERATIVE_ACTIVATION_THRESHOLD) {
            cachedKluSymbolic = KluSolver::analyzeSymbolic(cachedPattern);
        } else {
            cachedKluSymbolic = KluSymbolicContext{};
        }

    }

    CsrMatrix G_th;
    G_th.initializeFromPattern(cachedPattern);
    G_th.zero();

    // 2. Stamp 3D Anisotropic FVM Conductances (Harmonic interface resistance across N layers)
    // State unknown is temperature rise dT = T - T_ambient [K]
    std::vector<double> rhsPower(totalCells, 0.0);

    for (int iz = 0; iz < nz; ++iz) {
        const auto& sl = slices[iz];
        const double dz = sl.dz;
        const double areaX = dy * dz; // Face area normal to X
        const double areaY = dx * dz; // Face area normal to Y
        const double voxelVol = dx * dy * dz;

        const double gx = (sl.kInPlane * areaX) / dx;
        const double gy = (sl.kInPlane * areaY) / dy;

        // Exact harmonic series thermal conductance across vertical Z-interfaces:
        // R_z = (dz_this / (2 * k_z_this)) + (dz_neighbor / (2 * k_z_neighbor))
        double gzDown = 0.0;
        if (iz > 0) {
            const auto& slDown = slices[iz - 1];
            double rDown = (0.5 * dz / sl.kThroughPlane) + (0.5 * slDown.dz / slDown.kThroughPlane);
            gzDown = areaZ / std::max(rDown, 1e-18);
        }

        double gzUp = 0.0;
        if (iz < nz - 1) {
            const auto& slUp = slices[iz + 1];
            double rUp = (0.5 * dz / sl.kThroughPlane) + (0.5 * slUp.dz / slUp.kThroughPlane);
            gzUp = areaZ / std::max(rUp, 1e-18);
        }

        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                int p = cellIndex(ix, iy, iz);
                double diagSum = 0.0;

                // -X and +X neighbors
                if (ix > 0) {
                    int w = cellIndex(ix - 1, iy, iz);
                    G_th.addValue(p, w, -gx);
                    diagSum += gx;
                }
                if (ix < nx - 1) {
                    int e = cellIndex(ix + 1, iy, iz);
                    G_th.addValue(p, e, -gx);
                    diagSum += gx;
                }

                // -Y and +Y neighbors
                if (iy > 0) {
                    int s = cellIndex(ix, iy - 1, iz);
                    G_th.addValue(p, s, -gy);
                    diagSum += gy;
                }
                if (iy < ny - 1) {
                    int n = cellIndex(ix, iy + 1, iz);
                    G_th.addValue(p, n, -gy);
                    diagSum += gy;
                }

                // -Z neighbor (toward Silicon active layer)
                if (iz > 0) {
                    int b = cellIndex(ix, iy, iz - 1);
                    G_th.addValue(p, b, -gzDown);
                    diagSum += gzDown;
                }

                // +Z neighbor or Top Convective Heatsink Boundary (with Fin Area Multiplier)
                if (iz < nz - 1) {
                    int t = cellIndex(ix, iy, iz + 1);
                    G_th.addValue(p, t, -gzUp);
                    diagSum += gzUp;
                } else {
                    double hEff = config.hConvection * (sl.isFinLayer ? sl.finAreaMult : 1.0);
                    double gConv = hEff * areaZ;
                    diagSum += gConv;
                }

                // Subtle lateral edge convection so even single-layer grids remain strictly SPD
                double edgeMult = sl.isFinLayer ? sl.finAreaMult : 1.0;
                if (ix == 0 || ix == nx - 1) diagSum += (0.05 * config.hConvection * edgeMult * areaX);
                if (iy == 0 || iy == ny - 1) diagSum += (0.05 * config.hConvection * edgeMult * areaY);

                // Optional transient thermal capacitance term: C_th / dt
                if (dtTransient > 0.0) {
                    double cTh = sl.rhoCp * voxelVol;
                    double gCap = cTh / dtTransient;
                    diagSum += gCap;
                    double prevRise = tempFieldK[p] - config.ambientTempK;
                    rhsPower[p] += gCap * prevRise;
                }

                G_th.addValue(p, p, diagSum);
            }
        }
    }

    // 3. Inject Functional-Block Joule Power over a physical footprint (mesh-independent heat flux q'')
    for (const auto& src : sources) {
        if (src.powerWatts <= 0.0) continue;

        int iz = 0;
        if (!config.stackup.empty() && src.layerIdx >= 0 &&
            src.layerIdx < static_cast<int>(layerStartSliceZ.size())) {
            iz = layerStartSliceZ[src.layerIdx];
        } else {
            iz = std::max(0, std::min(src.layerIdx, nz - 1));
        }

        // Physical macro-block half-width (scales cleanly from 2 mm GUI chiplet to 10+ mm 3D-IC die)
        double blockHalfW = std::max(dx, std::min(1.5e-3, 0.15 * config.dieWidthM));
        double blockHalfH = std::max(dy, std::min(1.5e-3, 0.15 * config.dieHeightM));
        double cx = std::max(0.0, std::min(src.normX, 1.0)) * config.dieWidthM;
        double cy = std::max(0.0, std::min(src.normY, 1.0)) * config.dieHeightM;

        double xMin = std::max(0.0, cx - blockHalfW);
        double xMax = std::min(config.dieWidthM, cx + blockHalfW);
        double yMin = std::max(0.0, cy - blockHalfH);
        double yMax = std::min(config.dieHeightM, cy + blockHalfH);

        // Compute exact overlap area between each FVM cell [x0,x1]x[y0,y1] and the physical block
        double totalOverlapArea = 0.0;
        std::vector<std::pair<int, double>> cellOverlaps;
        for (int iy = 0; iy < ny; ++iy) {
            double cy0 = iy * dy;
            double cy1 = (iy + 1) * dy;
            double oy = std::max(0.0, std::min(cy1, yMax) - std::max(cy0, yMin));
            if (oy <= 0.0) continue;

            for (int ix = 0; ix < nx; ++ix) {
                double cx0 = ix * dx;
                double cx1 = (ix + 1) * dx;
                double ox = std::max(0.0, std::min(cx1, xMax) - std::max(cx0, xMin));
                if (ox <= 0.0) continue;

                double area = ox * oy;
                cellOverlaps.emplace_back(cellIndex(ix, iy, iz), area);
                totalOverlapArea += area;
            }
        }

        if (totalOverlapArea > 0.0) {
            for (const auto& kv : cellOverlaps) {
                rhsPower[kv.first] += src.powerWatts * (kv.second / totalOverlapArea);
            }
        }
    }
    // 4. Solve Sparse FVM System G_th * dT = P
    // Three-Tier Hybrid Sparse Architecture:
    //   Tier 3 (>= 1,500 cells): OpenMP-Parallel ILU(0)-BiCGSTAB with warm-start dT
    //   Tier 2 (300 .. 1,499):   Cached BTF + AMD KLU direct sparse solver
    //   Tier 1 (< 300 cells):     Left-Looking Gilbert-Peierls CSR LU
    std::vector<double> deltaT(totalCells, 0.0);
    bool solved = false;
    if (totalCells >= IterativeLinearSolvers::ITERATIVE_ACTIVATION_THRESHOLD) {
	for (int i = 0; i < totalCells; ++i) {
          deltaT[i] = std::max(0.0, tempFieldK[i] - config.ambientTempK);
	}
	IterativeLinearSolvers::solveBiCgStabIlu0(
          G_th, rhsPower, deltaT, 600, 1e-7);
	solved = true;
    }

    if (!solved &&
        totalCells >= KluSolver::KLU_ACTIVATION_THRESHOLD &&
        cachedKluSymbolic.isAnalyzed &&
        KluSolver::factorizeNumeric(G_th, cachedKluSymbolic))
    {
        deltaT = KluSolver::solveNumeric(cachedKluSymbolic, rhsPower);
        solved = true;
    }

    if (!solved) {
        CsrMatrix L, U;
        std::vector<int> P(totalCells, 0);
        L.initializeFromPattern(cachedPattern);
        U.initializeFromPattern(cachedPattern);
        if (CircuitMath::luFactorize(G_th, L, U, P)) {
            deltaT = CircuitMath::luSolve(L, U, P, rhsPower);
            solved = true;
        }
    }

    // 5. Convert Temperature Rise dT back to Absolute Kelvin T(x, y, z) and track extrema
    minTempK = 1e30;
    maxTempK = -1e30;
    for (int i = 0; i < totalCells; ++i) {
        double rise = (solved && std::isfinite(deltaT[i])) ? std::max(0.0, deltaT[i]) : 0.0;
        double absK = config.ambientTempK + rise;
        tempFieldK[i] = absK;
        if (absK < minTempK) minTempK = absK;
        if (absK > maxTempK) maxTempK = absK;
    }

    if (minTempK > maxTempK) {
        minTempK = config.ambientTempK;
        maxTempK = config.ambientTempK;
    }

    return tempFieldK;
}
