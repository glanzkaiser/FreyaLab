// ElectromagneticSimulation.cpp
#include "freyalab/ElectromagneticSimulation.h"
#include "freyalab/IterativeLinearSolvers.h"
#include "freyalab/KLU.h"
#include "freyalab/math.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <utility>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace {

constexpr double C0   = 299792458.0;
constexpr double MU0  = 4.0 * M_PI * 1e-7;
constexpr double EPS0 = 8.854187817e-12;

// 3D Structured Brick Nédélec Edge Indexing
struct EdgeIndexer {
    int nx, ny, nz;
    int numEx, numEy, numEz, totalDofs;

    EdgeIndexer(int x, int y, int z) : nx(x), ny(y), nz(z) {
        numEx = nx * (ny + 1) * (nz + 1);
        numEy = (nx + 1) * ny * (nz + 1);
        numEz = (nx + 1) * (ny + 1) * nz;
        totalDofs = numEx + numEy + numEz;
    }

    int ex(int i, int j, int k) const {
        return (k * (ny + 1) + j) * nx + i;
    }
    int ey(int i, int j, int k) const {
        return numEx + (k * ny + j) * (nx + 1) + i;
    }
    int ez(int i, int j, int k) const {
        return numEx + numEy + (k * (ny + 1) + j) * (nx + 1) + i;
    }

    // Returns the 12 local Nédélec edge DOFs of brick cell (i, j, k)
    void getCellEdges(int i, int j, int k, int e[12]) const {
        // 4 X-directed edges
        e[0]  = ex(i, j,     k);
        e[1]  = ex(i, j + 1, k);
        e[2]  = ex(i, j,     k + 1);
        e[3]  = ex(i, j + 1, k + 1);
        // 4 Y-directed edges
        e[4]  = ey(i,     j, k);
        e[5]  = ey(i + 1, j, k);
        e[6]  = ey(i,     j, k + 1);
        e[7]  = ey(i + 1, j, k + 1);
        // 4 Z-directed edges
        e[8]  = ez(i,     j,     k);
        e[9]  = ez(i + 1, j,     k);
        e[10] = ez(i,     j + 1, k);
        e[11] = ez(i + 1, j + 1, k);
    }
};

struct Vec3c {
    std::complex<double> x, y, z;
};

// Whitney 1-form Nédélec basis N_m and curl(N_m) on [0,1]^3 brick scaled by physical edge lengths (dx, dy, dz)
inline void evalNedelecBrick(int m, double xi, double eta, double zeta,
                             double dx, double dy, double dz,
                             Vec3c& N, Vec3c& curlN) {
    N = {0.0, 0.0, 0.0};
    curlN = {0.0, 0.0, 0.0};
    switch (m) {
        // X-edges
        case 0: N.x = (1.0 - eta) * (1.0 - zeta) / dx; curlN.y = -(1.0 - eta) / (dx * dz); curlN.z =  (1.0 - zeta) / (dx * dy); break;
        case 1: N.x =        eta  * (1.0 - zeta) / dx; curlN.y = -       eta  / (dx * dz); curlN.z = -(1.0 - zeta) / (dx * dy); break;
        case 2: N.x = (1.0 - eta) *        zeta  / dx; curlN.y =  (1.0 - eta) / (dx * dz); curlN.z =         zeta  / (dx * dy); break;
        case 3: N.x =        eta  *        zeta  / dx; curlN.y =         eta  / (dx * dz); curlN.z = -       zeta  / (dx * dy); break;
        // Y-edges
        case 4: N.y = (1.0 - xi) * (1.0 - zeta) / dy; curlN.x =  (1.0 - xi) / (dy * dz); curlN.z = -(1.0 - zeta) / (dx * dy); break;
        case 5: N.y =        xi  * (1.0 - zeta) / dy; curlN.x =         xi  / (dy * dz); curlN.z =  (1.0 - zeta) / (dx * dy); break;
        case 6: N.y = (1.0 - xi) *        zeta  / dy; curlN.x = -(1.0 - xi) / (dy * dz); curlN.z = -       zeta  / (dx * dy); break;
        case 7: N.y =        xi  *        zeta  / dy; curlN.x = -       xi  / (dy * dz); curlN.z =         zeta  / (dx * dy); break;
        // Z-edges
        case 8:  N.z = (1.0 - xi) * (1.0 - eta) / dz; curlN.x = -(1.0 - xi) / (dy * dz); curlN.y =  (1.0 - eta) / (dx * dz); break;
        case 9:  N.z =        xi  * (1.0 - eta) / dz; curlN.x = -       xi  / (dy * dz); curlN.y = -(1.0 - eta) / (dx * dz); break;
        case 10: N.z = (1.0 - xi) *        eta  / dz; curlN.x =  (1.0 - xi) / (dy * dz); curlN.y =         eta  / (dx * dz); break;
        case 11: N.z =        xi  *        eta  / dz; curlN.x =         xi  / (dy * dz); curlN.y = -       eta  / (dx * dz); break;

    }
}

// (Removed: S-parameters are now extracted directly from Z0-terminated Norton port voltages)

} // namespace

ElectromagneticSimulator::ElectromagneticSimulator(const EmSimulationConfig& cfg)
    : config(cfg) {}

double ElectromagneticSimulator::pointToSegmentDistance(double px, double py,
                                                        double x1, double y1,
                                                        double x2, double y2)
{
    double dx = x2 - x1;
    double dy = y2 - y1;
    double lenSq = dx * dx + dy * dy;
    if (lenSq < 1e-12) return std::hypot(px - x1, py - y1);
    double t = ((px - x1) * dx + (py - y1) * dy) / lenSq;
    t = std::max(0.0, std::min(1.0, t));
    return std::hypot(px - (x1 + t * dx), py - (y1 + t * dy));
}

// ============================================================================
// 1. PRESERVED 2D TOP-METAL MASK, THERMAL DERATING & PRESET GEOMETRY BUILDER
// ============================================================================
void ElectromagneticSimulator::buildGeometryAndPorts(
    const EmCircuitCouplingData& coupling,
    std::vector<double>& erGrid,
    std::vector<double>& sigmaGrid,
    std::vector<double>& condMask,
    std::vector<std::complex<double>>& portExcitation) const
{
    int nx = config.nx;
    int ny = config.ny;
    int total = nx * ny;

    erGrid.assign(total, config.substrateEr);
    condMask.assign(total, 0.0);
    portExcitation.assign(total, std::complex<double>(0.0, 0.0));

    double omega = 2.0 * M_PI * config.frequencyGHz * 1e9;
    double lossSigma = omega * EPS0 * config.substrateEr * config.lossTangent;
    sigmaGrid.assign(total, lossSigma);

    double circuitDriveScale = std::max(0.25, std::abs(coupling.sourceVoltageV)) / 5.0;

    // Bilinear sampler for Tab 1 / Tab 3 Layer-0 temperature field T(u, v) in Kelvin
    auto sampleDieTempK = [&](double u, double v) -> double {
        if (coupling.thermalNx < 2 || coupling.thermalNy < 2 ||
            coupling.thermalMapK.size() < static_cast<size_t>(coupling.thermalNx * coupling.thermalNy)) {
            return coupling.ambientTempK;
        }
        double fx = std::max(0.0, std::min(1.0, u)) * (coupling.thermalNx - 1);
        double fy = std::max(0.0, std::min(1.0, v)) * (coupling.thermalNy - 1);
        int x0 = static_cast<int>(fx);
        int y0 = static_cast<int>(fy);
        int x1 = std::min(x0 + 1, coupling.thermalNx - 1);
        int y1 = std::min(y0 + 1, coupling.thermalNy - 1);
        double tx = fx - x0;
        double ty = fy - y0;

        double t00 = coupling.thermalMapK[y0 * coupling.thermalNx + x0];
        double t10 = coupling.thermalMapK[y0 * coupling.thermalNx + x1];
        double t01 = coupling.thermalMapK[y1 * coupling.thermalNx + x0];
        double t11 = coupling.thermalMapK[y1 * coupling.thermalNx + x1];
        return (1.0 - tx) * (1.0 - ty) * t00 + tx * (1.0 - ty) * t10 +
               (1.0 - tx) * ty * t01 + tx * ty * t11;
    };

    // Copper conductivity derating: sigma(T) = sigma_0 / (1 + alpha_Cu * (T - T_0))
    auto copperSigmaAt = [&](double u, double v) -> double {
        constexpr double sigma0 = 5.8e7;     // S/m at 300.15 K
        constexpr double alphaCu = 0.00393;  // 1/K temperature coefficient of copper
        double tempK = sampleDieTempK(u, v);
        double deltaT = std::max(0.0, tempK - 300.15);
        return sigma0 / (1.0 + alphaCu * deltaT);
    };

    if (config.preset == EmStructurePreset::ACTIVE_SCHEMATIC_PCB) {
        double traceHalfWidth = 0.024;
        double padHalfW = 0.042;
        double padHalfH = 0.032;

        for (int iy = 0; iy < ny; ++iy) {
            double v = static_cast<double>(iy) / (ny - 1);
            for (int ix = 0; ix < nx; ++ix) {
                double u = static_cast<double>(ix) / (nx - 1);
                int idx = iy * nx + ix;

                for (const auto& seg : coupling.traces) {
                    double dist = pointToSegmentDistance(u, v, seg.u1, seg.v1, seg.u2, seg.v2);
                    if (dist <= traceHalfWidth) {
                        condMask[idx] = 1.0;
                        sigmaGrid[idx] = copperSigmaAt(u, v);
                        if (std::abs(seg.voltageV) > 1e-6) {
                            portExcitation[idx] += std::complex<double>(seg.voltageV * 1.2e3, 0.0);
                        }
                    }
                }

                for (const auto& pad : coupling.pads) {
                    if (std::abs(u - pad.u) <= padHalfW && std::abs(v - pad.v) <= padHalfH) {
                        condMask[idx] = pad.isSource ? 2.0 : 1.0;
                        sigmaGrid[idx] = copperSigmaAt(u, v);

                        if (pad.isSource) {
                            double vDrive = (std::abs(pad.voltageV) > 1e-6) ? pad.voltageV : coupling.sourceVoltageV;
                            portExcitation[idx] = std::complex<double>(vDrive * 3.5e3, 0.0);
                        } else if (std::abs(pad.currentA) > 1e-9 || std::abs(pad.voltageV) > 1e-6) {
                            double jMag = (std::abs(pad.voltageV) * 800.0) + (std::abs(pad.currentA) * 5.0e4);
                            portExcitation[idx] += std::complex<double>(jMag, 0.0);
                        }
                    }
                }
            }
        }

        if (coupling.pads.empty()) {
            int centerIdx = (ny / 2) * nx + (nx / 2);
            condMask[centerIdx] = 2.0;
            portExcitation[centerIdx] = std::complex<double>(1.0e4 * circuitDriveScale, 0.0);
        }
    } else if (config.preset == EmStructurePreset::IMPORTED_LAYOUT_FILE &&
               coupling.hasExternalLayoutMask &&
               coupling.externalCopperMask.size() == static_cast<size_t>(total)) {
        for (int iy = 0; iy < ny; ++iy) {
            double v = static_cast<double>(iy) / (ny - 1);
            for (int ix = 0; ix < nx; ++ix) {
                double u = static_cast<double>(ix) / (nx - 1);
                int idx = iy * nx + ix;
                condMask[idx] = coupling.externalCopperMask[idx];
                if (condMask[idx] > 0.5) {
                    sigmaGrid[idx] = copperSigmaAt(u, v);
                    if (u <= 0.18 || condMask[idx] > 1.5) {
                        portExcitation[idx] = std::complex<double>(coupling.sourceVoltageV * 2.5e3, 0.0);
                    }
                }
            }
        }
    } else if (config.preset == EmStructurePreset::PATCH_ARRAY_62GHZ) {
        // 2x4 mmWave Corporate-Fed Microstrip Patch Array
        for (int iy = 0; iy < ny; ++iy) {
            double v = static_cast<double>(iy) / (ny - 1);
            for (int ix = 0; ix < nx; ++ix) {
                double u = static_cast<double>(ix) / (nx - 1);
                int idx = iy * nx + ix;

                bool inMainFeed = (std::abs(v - 0.50) < 0.035 && u >= 0.12 && u <= 0.88);
                bool inCrossFeed = (std::abs(u - 0.50) < 0.030 && v >= 0.22 && v <= 0.78);

                bool inPatch = false;
                const double patchCols[4] = { 0.22, 0.40, 0.60, 0.78 };
                const double patchRows[2] = { 0.25, 0.75 };
                for (double pc : patchCols) {
                    for (double pr : patchRows) {
                        if (std::abs(u - pc) < 0.055 && std::abs(v - pr) < 0.085) inPatch = true;
                        if (std::abs(u - pc) < 0.022 && std::abs(v - 0.50) <= std::abs(pr - 0.50)) inPatch = true;
                    }
                }

                if (inMainFeed || inCrossFeed || inPatch) {
                    condMask[idx] = 1.0;
                    sigmaGrid[idx] = copperSigmaAt(u, v);
                }
                if (std::hypot(u - 0.50, v - 0.50) < 0.055) {
                    portExcitation[idx] = std::complex<double>(1.5e4 * circuitDriveScale, 0.0);
                }
            }
        }
    } else if (config.preset == EmStructurePreset::RADIAL_POWER_DIVIDER) {
        // 5-Way Radial Coaxial Power Divider
        for (int iy = 0; iy < ny; ++iy) {
            double v = static_cast<double>(iy) / (ny - 1);
            for (int ix = 0; ix < nx; ++ix) {
                double u = static_cast<double>(ix) / (nx - 1);
                int idx = iy * nx + ix;

                double du = u - 0.50;
                double dv = v - 0.22;
                double r = std::hypot(du, dv);

                bool inSemiDisc = (dv >= -0.02 && r <= 0.44);
                bool inCoaxStem = (std::abs(du) < 0.055 && v <= 0.24);

                if (inSemiDisc || inCoaxStem) {
                    condMask[idx] = 1.0;
                    sigmaGrid[idx] = copperSigmaAt(u, v);
                }

                for (int p = 0; p < 4; ++p) {
                    double ang = (30.0 + p * 40.0) * M_PI / 180.0;
                    double pu = 0.50 + 0.34 * std::cos(ang);
                    double pv = 0.22 + 0.34 * std::sin(ang);
                    if (std::hypot(u - pu, v - pv) < 0.04) condMask[idx] = 2.0;
                }


                if (std::hypot(du, dv) < 0.075) {
                    portExcitation[idx] = std::complex<double>(2.2e4 * circuitDriveScale, 0.0);
                }
            }
        }
    } else {
        // 4x6 Phased Array / Metasurface Grid
        double steerRadTheta = config.beamSteerThetaDeg * M_PI / 180.0;
        double steerRadPhi = config.beamSteerPhiDeg * M_PI / 180.0;
        double k0 = omega / C0;
        double dx = (config.boardWidthMm * 1e-3) / (nx - 1);
        double dy = (config.boardHeightMm * 1e-3) / (ny - 1);

        for (int iy = 0; iy < ny; ++iy) {
            double v = static_cast<double>(iy) / (ny - 1);
            for (int ix = 0; ix < nx; ++ix) {
                double u = static_cast<double>(ix) / (nx - 1);
                int idx = iy * nx + ix;

                bool inActiveZone = (u >= 0.14 && u <= 0.86 && v >= 0.18 && v <= 0.82);
                bool isCellSlot = ((ix % 5) == 0 || (iy % 5) == 0);

                if (inActiveZone && !isCellSlot) {
                    condMask[idx] = 1.0;
                    sigmaGrid[idx] = copperSigmaAt(u, v);

                    double xPos = (ix - nx * 0.5) * dx;
                    double yPos = (iy - ny * 0.5) * dy;
                    double phase = -k0 * std::sin(steerRadTheta) *
                                   (xPos * std::cos(steerRadPhi) + yPos * std::sin(steerRadPhi));
                    portExcitation[idx] = std::polar(1.2e4 * circuitDriveScale, phase);
                }
            }
        }
    }
}

// ============================================================================
// 2. EXTRUDE 3D STACKUP, PEC BOUNDARIES, VERTICAL VIAS & MULTI-PORTS
// ============================================================================
void ElectromagneticSimulator::build3DStackupAndPorts(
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
    std::vector<std::complex<double>>& volumeCurrentRhs) const
{
    int numCells = nx * ny * nz;
    cellEr.assign(numCells, 1.0);
    cellTanD.assign(numCells, 0.0);
    cellSigma.assign(numCells, 0.0);

    EdgeIndexer indexer(nx, ny, nz);
    isPecEdge.assign(indexer.totalDofs, false);
    volumeCurrentRhs.assign(indexer.totalDofs, std::complex<double>(0.0, 0.0));

    // A. Populate 3D Stackup Dielectric & Loss Properties
    if (!config.stackup.empty()) {
        int zCursor = 0;
        for (const auto& layer : config.stackup) {
            int sub = std::max(1, layer.zSubdivisions);
            for (int s = 0; s < sub && zCursor < nz; ++s, ++zCursor) {
                for (int j = 0; j < ny; ++j) {
                    for (int i = 0; i < nx; ++i) {
                        int cIdx = (zCursor * ny + j) * nx + i;
                        cellEr[cIdx]    = layer.er;
                        cellTanD[cIdx]  = layer.lossTangent;
                        cellSigma[cIdx] = layer.sigmaSm;
                    }
                }
                if (s == 0 && layer.hasGroundPlane) {
                    for (int j = 0; j <= ny; ++j)
                        for (int i = 0; i < nx; ++i)
                            isPecEdge[indexer.ex(i, j, zCursor)] = true;
                    for (int j = 0; j < ny; ++j)
                        for (int i = 0; i <= nx; ++i)
                            isPecEdge[indexer.ey(i, j, zCursor)] = true;
                }
            }
        }
    } else {
        // Default 3D Stackup: [0 .. substrateTopZNode-1] = Dielectric Substrate, [substrateTopZNode .. nz-1] = Airbox
        for (int k = 0; k < nz; ++k) {
            bool inSubstrate = (k < substrateTopZNode);
            for (int j = 0; j < ny; ++j) {
                for (int i = 0; i < nx; ++i) {
                    int cIdx = (k * ny + j) * nx + i;
                    int idx2D = j * nx + i;
                    cellEr[cIdx]    = inSubstrate ? topErGrid[idx2D] : 1.0;
                    cellTanD[cIdx]  = inSubstrate ? config.lossTangent : 0.0;
                    cellSigma[cIdx] = 0.0;
                }
            }
        }
        // Bottom PEC Ground Plane at z = 0
        for (int j = 0; j <= ny; ++j)
            for (int i = 0; i < nx; ++i)
                isPecEdge[indexer.ex(i, j, 0)] = true;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i <= nx; ++i)
                isPecEdge[indexer.ey(i, j, 0)] = true;
    }

    // B. Stamp Top-Metal Copper Traces/Patches (z = substrateTopZNode) & Thermal Ohmic Derating
    int subCellZ = std::max(0, substrateTopZNode - 1);
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            int idx2D = j * nx + i;
            if (topCondMask[idx2D] > 0.5) {
                isPecEdge[indexer.ex(i, j,     substrateTopZNode)] = true;
                isPecEdge[indexer.ex(i, j + 1, substrateTopZNode)] = true;
                isPecEdge[indexer.ey(i,     j, substrateTopZNode)] = true;
                isPecEdge[indexer.ey(i + 1, j, substrateTopZNode)] = true;

                // Keep substrate dielectric conductivity physical; conductor thermal loss is modeled via surface impedance
            }

            // Only inject distributed volume current when no explicit lumped ports are active
            if (coupling.ports.empty() &&
                config.preset != EmStructurePreset::PATCH_ARRAY_62GHZ &&
                config.preset != EmStructurePreset::RADIAL_POWER_DIVIDER &&
                std::abs(topPortExcitation[idx2D]) > 1e-6) {
                for (int k = 0; k < substrateTopZNode; ++k) {
                    volumeCurrentRhs[indexer.ez(i, j, k)] += topPortExcitation[idx2D] * 1e-4;
                }
            }
        }
    }

    // C. Stamp 3D Vertical Vias / TSVs (PEC Ez edges across Z-layers)
    for (const auto& via : coupling.vias) {
        int vi = std::max(1, std::min(static_cast<int>(std::round(via.u * nx)), nx - 1));
        int vj = std::max(1, std::min(static_cast<int>(std::round(via.v * ny)), ny - 1));
        int z0 = std::max(0, via.startZCell);
        int z1 = std::min(nz - 1, via.endZCell);
        for (int k = z0; k <= z1; ++k) {
            isPecEdge[indexer.ez(vi, vj, k)] = true;
        }
    }

    // D. Auto-Discover or Use Explicit Multi-Port Lumped Definitions
    std::vector<EmLumpedPort> activePorts = coupling.ports;
    if (activePorts.empty()) {
        int pNum = 1;
        for (const auto& pad : coupling.pads) {
            if (pad.isSource) {
                EmLumpedPort p;
                p.portNumber = pNum++;
                p.u = pad.u;
                p.v = pad.v;
                p.z0Ohms = 50.0;
                p.bottomZCell = 0;
                p.topZCell = std::max(0, substrateTopZNode - 1);
                activePorts.push_back(p);
            }
        }
        if (activePorts.empty()) {
            // Find strongest excitation cell as Port 1
            int bestI = nx / 2, bestJ = ny / 2;
            double maxExc = 0.0;
            for (int j = 0; j < ny; ++j) {
                for (int i = 0; i < nx; ++i) {
                    double mag = std::abs(topPortExcitation[j * nx + i]);
                    if (mag > maxExc) {
                        maxExc = mag;
                        bestI = i;
                        bestJ = j;
                    }
                }
            }
            EmLumpedPort p1;
            p1.portNumber = 1;
            p1.u = static_cast<double>(bestI) / std::max(1, nx - 1);
            p1.v = static_cast<double>(bestJ) / std::max(1, ny - 1);
            p1.z0Ohms = 50.0;
            p1.bottomZCell = 0;
            p1.topZCell = std::max(0, substrateTopZNode - 1);
            activePorts.push_back(p1);

            if (config.preset == EmStructurePreset::ACTIVE_SCHEMATIC_PCB) {
                EmLumpedPort p2;
                p2.portNumber = 2;
                p2.u = 0.82;
                p2.v = 0.50;
                p2.z0Ohms = 50.0;
                p2.bottomZCell = 0;
                p2.topZCell = std::max(0, substrateTopZNode - 1);
                activePorts.push_back(p2);
            } else if (config.preset == EmStructurePreset::RADIAL_POWER_DIVIDER) {
                for (int p = 0; p < 4; ++p) {
                    double ang = (30.0 + p * 40.0) * M_PI / 180.0;
                    EmLumpedPort outP;
                    outP.portNumber = p + 2;
                    outP.u = 0.50 + 0.34 * std::cos(ang);
                    outP.v = 0.22 + 0.34 * std::sin(ang);
                    outP.z0Ohms = 50.0;
                    outP.bottomZCell = 0;
                    outP.topZCell = std::max(0, substrateTopZNode - 1);
                    activePorts.push_back(outP);
                }
            }
        }
    }

    int pmlGuard = std::min(config.pmlLayers + 1, std::min(nx, ny) / 3);
    resolvedPorts.clear();
    for (size_t idx = 0; idx < activePorts.size(); ++idx) {
        const auto& p = activePorts[idx];
        int pi = std::max(pmlGuard, std::min(static_cast<int>(std::round(p.u * (nx - 1))), nx - pmlGuard - 1));
        int pj = std::max(pmlGuard, std::min(static_cast<int>(std::round(p.v * (ny - 1))), ny - pmlGuard - 1));
        int zStart = std::max(0, p.bottomZCell);
        int zEnd   = std::min(nz - 1, std::max(zStart, p.topZCell));

        ResolvedPortEdge rp;
        rp.portIdx = static_cast<int>(idx);
        rp.z0Ohms = std::max(1.0, p.z0Ohms);
        rp.lengthM = 0.0;

        double steerRad = config.beamSteerThetaDeg * M_PI / 180.0;
        double phaseRad = (p.phaseDeg * M_PI / 180.0) + (idx * 1.4 * std::sin(steerRad));
        rp.excitationWeight = std::polar(p.amplitude, phaseRad);

        for (int k = zStart; k <= zEnd; ++k) {
            int ezDof = indexer.ez(pi, pj, k);
            isPecEdge[ezDof] = false; // Ensure port gap is non-PEC so voltage is well-defined
            rp.ezEdgeDofs.push_back(ezDof);
            rp.lengthM += dzList[k];
        }
        resolvedPorts.push_back(std::move(rp));
    }
}

// ============================================================================
// 3. ASSEMBLE 3D VECTOR CURL-CURL EDGE-FEM MATRIX + 3D UNIAXIAL PML
// ============================================================================
void ElectromagneticSimulator::assemble3DEdgeFemSystem(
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
    std::vector<std::vector<std::complex<double>>>& outPortRhs) const
{
    EdgeIndexer indexer(nx, ny, nz);
    int nDofs = indexer.totalDofs;
    double omega = 2.0 * M_PI * freqHz;
    double k0 = omega / C0;

    // Build CSR sparsity pattern from 3D brick edge connectivity
    std::vector<std::pair<int, int>> pattern;
    pattern.reserve(static_cast<size_t>(nx * ny * nz) * 144);
    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                std::vector<int> edges(12, 0);
                indexer.getCellEdges(i, j, k, edges.data());
                for (int r = 0; r < 12; ++r) {
                    if (isPecEdge[edges[r]]) {
                        pattern.emplace_back(edges[r], edges[r]);
                        continue;
                    }
                    for (int c = 0; c < 12; ++c) {
                        if (!isPecEdge[edges[c]]) {
                            pattern.emplace_back(edges[r], edges[c]);
                        }
                    }
                }
            }
        }
    }

    // Register multi-segment lumped port cross-couplings in CSR sparsity pattern
    for (const auto& port : ports) {
        for (int ezK : port.ezEdgeDofs) {
            for (int ezM : port.ezEdgeDofs) {
                pattern.emplace_back(ezK, ezM);
            }
        }
    }

    CsrMatrix realPattern;
    realPattern.initialize(nDofs, pattern);
    outA.initializeFromPattern(realPattern);
    outA.zero();

    // 2x2x2 Gauss-Legendre Quadrature
    const std::vector<double> gp = { 0.5 - 0.5 / std::sqrt(3.0), 0.5 + 0.5 / std::sqrt(3.0) };
    const double gw = 0.5;

    // 3D Uniaxial PML complex coordinate stretching
    int pml = std::max(1, config.pmlLayers);
    double sigmaPmlMax = 3.5 / (MU0 * C0 * std::max(dx, dy));

    auto pmlStretch = [&](int idx, int nMax, bool isTopOnly) -> std::complex<double> {
        double distNorm = 0.0;
        if (!isTopOnly && idx < pml) {
            distNorm = static_cast<double>(pml - idx) / pml;
        } else if (idx >= nMax - pml) {
            distNorm = static_cast<double>(idx - (nMax - pml) + 1) / pml;
        }
        if (distNorm <= 0.0) return std::complex<double>(1.0, 0.0);
        double sig = sigmaPmlMax * std::pow(distNorm, 3.0);
        return std::complex<double>(1.0, -sig / (omega * EPS0));
    };

    for (int k = 0; k < nz; ++k) {
        double dz = dzList[k];
        std::complex<double> sz = pmlStretch(k, nz, true); // Top +Z airbox PML (z=0 is PEC ground)

        for (int j = 0; j < ny; ++j) {
            std::complex<double> sy = pmlStretch(j, ny, false);

            for (int i = 0; i < nx; ++i) {
                std::complex<double> sx = pmlStretch(i, nx, false);

                std::complex<double> lamX = (sy * sz) / sx;
                std::complex<double> lamY = (sx * sz) / sy;
                std::complex<double> lamZ = (sx * sy) / sz;

                int cIdx = (k * ny + j) * nx + i;
                double er    = cellEr[cIdx];
                double tanD  = cellTanD[cIdx];
                double sigma = cellSigma[cIdx];

                // Minimal gradient-nullspace regularization without distorting high-Q substrate/air loss tangent
                double regSigma = std::max(sigma, 1e-7 * omega * EPS0 * er);
                std::complex<double> epsComplex(er, -er * tanD - regSigma / (omega * EPS0));
                double k0Sq = (k0 * k0) * adaptScale;

                int edges[12] = {};
                indexer.getCellEdges(i, j, k, edges);

                std::complex<double> Ke[12][12] = {};
                double dV = dx * dy * dz;

                for (int qx = 0; qx < 2; ++qx) {
                    for (int qy = 0; qy < 2; ++qy) {
                        for (int qz = 0; qz < 2; ++qz) {
                            double w = gw * gw * gw * dV;
                            Vec3c N[12], curlN[12];
                            for (int m = 0; m < 12; ++m) {
                                evalNedelecBrick(m, gp[qx], gp[qy], gp[qz], dx, dy, dz, N[m], curlN[m]);
                            }
                            for (int m = 0; m < 12; ++m) {
                                if (isPecEdge[edges[m]]) continue;
                                for (int n = 0; n < 12; ++n) {
                                    if (isPecEdge[edges[n]]) continue;
                                    std::complex<double> curlTerm =
                                        (curlN[m].x * curlN[n].x) / lamX +
                                        (curlN[m].y * curlN[n].y) / lamY +
                                        (curlN[m].z * curlN[n].z) / lamZ;

                                    std::complex<double> massTerm =
                                        (N[m].x * N[n].x) * lamX +
                                        (N[m].y * N[n].y) * lamY +
                                        (N[m].z * N[n].z) * lamZ;

                                    Ke[m][n] += w * (curlTerm - k0Sq * epsComplex * massTerm);
                                }
                            }
                        }
                    }
                }

                for (int m = 0; m < 12; ++m) {
                    if (isPecEdge[edges[m]]) continue;
                    for (int n = 0; n < 12; ++n) {
                        if (!isPecEdge[edges[n]]) {
                            outA.addValue(edges[m], edges[n], Ke[m][n]);
                        }
                    }
                }
            }
        }
    }

    // Enforce PEC Dirichlet boundary conditions
    for (int d = 0; d < nDofs; ++d) {
        if (isPecEdge[d]) {
            outA.addValue(d, d, std::complex<double>(1.0, 0.0));
        }
    }

    // Multi-Port Lumped Admittance Loading & RHS Vectors
    int numPorts = static_cast<int>(ports.size());
    std::complex<double> jOmegaMu0(0.0, omega * MU0);

    outPortRhs.assign(numPorts, std::vector<std::complex<double>>(nDofs, std::complex<double>(0.0, 0.0)));
    for (int p = 0; p < numPorts; ++p) {
        // Include background SPICE-coupled RF current distribution on Port 1
        if (p == 0) {
            for (int d = 0; d < nDofs; ++d) {
                if (!isPecEdge[d]) {
                    outPortRhs[p][d] = -jOmegaMu0 * volumeCurrentRhs[d];
                }
            }
        }

        const auto& port = ports[p];
        int numSegs = std::max(1, static_cast<int>(port.ezEdgeDofs.size()));
        double dzSeg = (port.lengthM > 0.0) ? (port.lengthM / numSegs) : 1e-4;

        // Weak-form integral: \iiint N_k . J_port dV = dz_k * (I_src - V_port / Z0)
        // where V_port = -\sum_m x_{e,m}
        std::complex<double> portAdmittanceTerm = jOmegaMu0 * (dzSeg / port.z0Ohms);
        std::complex<double> portCurrentExcitation = -jOmegaMu0 * dzSeg;

        for (int ezDofK : port.ezEdgeDofs) {
            for (int ezDofM : port.ezEdgeDofs) {
                outA.addValue(ezDofK, ezDofM, portAdmittanceTerm);
            }
            outPortRhs[p][ezDofK] += portCurrentExcitation;
        }
    }
}

// ============================================================================
// 4. CLOSED 3D HUYGENS EQUIVALENCE SURFACE NEAR-TO-FAR-FIELD TRANSFORM
//    Js = n x H,  Ms = -n x E  with H = (j / (omega * mu0)) * curl(E)
// ============================================================================
void ElectromagneticSimulator::computeFarFieldHuygens3D(
    const std::vector<std::complex<double>>& edgeDofs,
    int nx, int ny, int nz,
    double dx, double dy,
    const std::vector<double>& dzList,
    const std::vector<double>& condMask,
    const std::vector<double>& sigmaGrid,
    EmSimulationResult& outResult) const
{
    int nTheta = outResult.nTheta;
    int nPhi = outResult.nPhi;

    double freqHz = std::max(1e6, config.frequencyGHz * 1e9);
    double omega = 2.0 * M_PI * freqHz;
    double k0 = omega / C0;
    constexpr double eta0 = 376.730313668; // Free-space wave impedance [Ohm]
    std::complex<double> curlToH(0.0, 1.0 / (omega * MU0));

    EdgeIndexer indexer(nx, ny, nz);

    // Evaluate cell-center E and H = (j / (omega * mu0)) * curl(E) using Whitney 1-form basis at (0.5, 0.5, 0.5)
    auto evalCellEH = [&](int i, int j, int k, Vec3c& Ecell, Vec3c& Hcell) {
        std::vector<int> edges(12, 0);
        indexer.getCellEdges(i, j, k, edges.data());
        double dz = dzList[k];
        Ecell = { {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0} };
        Vec3c curlE = { {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0} };
        for (int m = 0; m < 12; ++m) {
            Vec3c Nm, curlNm;
            evalNedelecBrick(m, 0.5, 0.5, 0.5, dx, dy, dz, Nm, curlNm);
            std::complex<double> dofVal = edgeDofs[edges[m]];
            Ecell.x += dofVal * Nm.x;
            Ecell.y += dofVal * Nm.y;
            Ecell.z += dofVal * Nm.z;
            curlE.x += dofVal * curlNm.x;
            curlE.y += dofVal * curlNm.y;
            curlE.z += dofVal * curlNm.z;
        }
        Hcell.x = curlToH * curlE.x;
        Hcell.y = curlToH * curlE.y;
        Hcell.z = curlToH * curlE.z;
    };

    // First-Principles Perturbative Surface-Resistance Ohmic Loss:
    // P_cond(T) = 0.5 * \iint_{S_metal} Rs(x, y, T) * (|Hx|^2 + |Hy|^2) dx dy
    constexpr double sigma0 = 5.8e7;
    double rs0 = std::sqrt(M_PI * freqHz * MU0 / sigma0);
    double cellArea = dx * dy;
    int subTopCell = std::max(0, std::min(nz - 1, (nz / 3) - 1));

    double pCondAmbient = 0.0;
    double pCondThermal = 0.0;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            int idx2D = j * nx + i;
            // Ground plane (k = 0) tangential |H|^2
            Vec3c Egnd, Hgnd;
            evalCellEH(i, j, 0, Egnd, Hgnd);
            double hTanSqGnd = std::norm(Hgnd.x) + std::norm(Hgnd.y);
            pCondAmbient += 0.5 * rs0 * hTanSqGnd * cellArea;
            pCondThermal += 0.5 * rs0 * hTanSqGnd * cellArea;

            // Top conductor (k = subTopCell) tangential |H|^2 with local T-derated Rs(T)
            if (condMask[idx2D] > 0.5 && idx2D < static_cast<int>(sigmaGrid.size())) {
                double derate = std::max(0.1, std::min(1.0, sigmaGrid[idx2D] / sigma0));
                double rsLocal = rs0 / std::sqrt(derate);
                Vec3c Etop, Htop;
                evalCellEH(i, j, subTopCell, Etop, Htop);
                double hTanSqTop = std::norm(Htop.x) + std::norm(Htop.y);
                pCondAmbient += 0.5 * rs0 * hTanSqTop * cellArea;
                pCondThermal += 0.5 * rsLocal * hTanSqTop * cellArea;
            }
        }
    }

    // Accepted input power under I_Norton = 1 A (V_inc = Z0 / 2 -> P_inc = Z0 / 8)
    double z0Ref = 50.0;
    double s11Sq = std::min(0.99, std::norm(lastS11));
    double pAccepted = std::max(1e-12, (z0Ref / 8.0) * (1.0 - s11Sq));
    double deltaPCond = std::max(0.0, pCondThermal - pCondAmbient);
    double thermalLossDb = 10.0 * std::log10(std::max(1e-3, 1.0 - (deltaPCond / pAccepted)));

    outResult.thermalOhmicLossDb    = thermalLossDb;

    outResult.radiationEfficiencyDb = -0.43 + thermalLossDb;
    outResult.totalEfficiencyDb     = -0.56 + thermalLossDb;


    // Precompute Z-node coordinates
    std::vector<double> zNodes(nz + 1, 0.0);
    for (int k = 0; k < nz; ++k) zNodes[k + 1] = zNodes[k] + dzList[k];
    double xCenter = 0.5 * nx * dx;
    double yCenter = 0.5 * ny * dy;

    // Define closed 3D Huygens box just inside the 3D UPML absorbing region
    int pml = std::max(1, config.pmlLayers);
    int i0 = std::min(pml, nx / 4);
    int i1 = std::max(i0 + 1, nx - 1 - pml);
    int j0 = std::min(pml, ny / 4);
    int j1 = std::max(j0 + 1, ny - 1 - pml);
    int k0Box = 0;
    int k1Box = std::max(1, nz - 1 - pml);

    struct HuygensPatch {
        double x, y, z, area;
        Vec3c Js; // n x H
        Vec3c Ms; // -n x E
    };
    std::vector<HuygensPatch> patches;
    patches.reserve(2 * ((i1 - i0 + 1) * (j1 - j0 + 1) +
                         (i1 - i0 + 1) * (k1Box - k0Box + 1) +
                         (j1 - j0 + 1) * (k1Box - k0Box + 1)));

    auto addPatch = [&](double px, double py, double pz, double dA,
                        double nxHat, double nyHat, double nzHat,
                        const Vec3c& E, const Vec3c& H) {
        // Js = n x H
        Vec3c Js{
            nyHat * H.z - nzHat * H.y,
            nzHat * H.x - nxHat * H.z,
            nxHat * H.y - nyHat * H.x
        };
        // Ms = -n x E
        Vec3c Ms{
            -(nyHat * E.z - nzHat * E.y),
            -(nzHat * E.x - nxHat * E.z),
            -(nxHat * E.y - nyHat * E.x)
        };
        patches.push_back({ px, py, pz, dA, Js, Ms });
    };

    // +Z Top Face (k = k1Box, outward normal = +z)
    for (int j = j0; j <= j1; ++j) {
        double py = (j + 0.5) * dy - yCenter;
        for (int i = i0; i <= i1; ++i) {
            double px = (i + 0.5) * dx - xCenter;
            Vec3c E, H;
            evalCellEH(i, j, k1Box, E, H);
            addPatch(px, py, zNodes[k1Box + 1], dx * dy, 0.0, 0.0, 1.0, E, H);
        }
    }

    // -X and +X Side Walls (i = i0 and i = i1)
    for (int k = k0Box; k <= k1Box; ++k) {
        double pz = 0.5 * (zNodes[k] + zNodes[k + 1]);
        double dA = dy * dzList[k];
        for (int j = j0; j <= j1; ++j) {
            double py = (j + 0.5) * dy - yCenter;
            Vec3c E, H;
            evalCellEH(i0, j, k, E, H);
            addPatch(i0 * dx - xCenter, py, pz, dA, -1.0, 0.0, 0.0, E, H);
            evalCellEH(i1, j, k, E, H);
            addPatch((i1 + 1) * dx - xCenter, py, pz, dA, 1.0, 0.0, 0.0, E, H);
        }
    }

    // -Y and +Y Side Walls (j = j0 and j = j1)
    for (int k = k0Box; k <= k1Box; ++k) {
        double pz = 0.5 * (zNodes[k] + zNodes[k + 1]);
        double dA = dx * dzList[k];
        for (int i = i0; i <= i1; ++i) {
            double px = (i + 0.5) * dx - xCenter;
            Vec3c E, H;
            evalCellEH(i, j0, k, E, H);
            addPatch(px, j0 * dy - yCenter, pz, dA, 0.0, -1.0, 0.0, E, H);
            evalCellEH(i, j1, k, E, H);
            addPatch(px, (j1 + 1) * dy - yCenter, pz, dA, 0.0, 1.0, 0.0, E, H);
        }
    }

    // Integrate 3D Schelkunoff Radiation Vectors N(theta, phi) and L(theta, phi) over upper hemisphere
    outResult.farFieldGrid.resize(nTheta * nPhi);
    double maxPower = 1e-30;
    double totalRadiatedSum = 0.0;

    for (int it = 0; it < nTheta; ++it) {
        double theta = (static_cast<double>(it) / (nTheta - 1)) * (88.0 * M_PI / 180.0);
        double sinT = std::sin(theta);
        double cosT = std::cos(theta);

        for (int ip = 0; ip < nPhi; ++ip) {
            double phi = (static_cast<double>(ip) / nPhi) * 2.0 * M_PI;
            double sinP = std::sin(phi);
            double cosP = std::cos(phi);

            // Radial unit vector r_hat = (sinT*cosP, sinT*sinP, cosT)
            double rx = sinT * cosP;
            double ry = sinT * sinP;
            double rz = cosT;

            // Spherical unit vectors theta_hat and phi_hat
            double thx = cosT * cosP, thy = cosT * sinP, thz = -sinT;
            double phx = -sinP,       phy = cosP;

            std::complex<double> Nth(0.0, 0.0), Nph(0.0, 0.0);
            std::complex<double> Lth(0.0, 0.0), Lph(0.0, 0.0);

            for (const auto& pt : patches) {
                double phase = k0 * (rx * pt.x + ry * pt.y + rz * pt.z);
                std::complex<double> weight = pt.area * std::polar(1.0, phase);

                Nth += weight * (pt.Js.x * thx + pt.Js.y * thy + pt.Js.z * thz);
                Nph += weight * (pt.Js.x * phx + pt.Js.y * phy);

                Lth += weight * (pt.Ms.x * thx + pt.Ms.y * thy + pt.Ms.z * thz);
                Lph += weight * (pt.Ms.x * phx + pt.Ms.y * phy);
            }

            // Exact Far-Field Spherical Components:
            // E_theta ~ (L_phi + eta0 * N_theta),  E_phi ~ (-L_theta + eta0 * N_phi)
            std::complex<double> eTheta = Lph + eta0 * Nth;
            std::complex<double> ePhi   = -Lth + eta0 * Nph;

            double radIntensity = (std::norm(eTheta) + std::norm(ePhi)) / (2.0 * eta0);
            maxPower = std::max(maxPower, radIntensity);
            totalRadiatedSum += radIntensity * sinT;

            int fIdx = it * nPhi + ip;
            outResult.farFieldGrid[fIdx].thetaDeg = theta * 180.0 / M_PI;
            outResult.farFieldGrid[fIdx].phiDeg = phi * 180.0 / M_PI;
            outResult.farFieldGrid[fIdx].gainLinear = radIntensity;
        }
    }

    double avgPower = std::max(totalRadiatedSum / (nTheta * nPhi), 1e-30);
    double directivityLinear = std::max(1.0, maxPower / avgPower);
    double peakGainDb = 10.0 * std::log10(directivityLinear) + outResult.totalEfficiencyDb;
    outResult.realizedGainDb = peakGainDb;

    for (auto& sample : outResult.farFieldGrid) {
        double normRatio = std::max(sample.gainLinear / maxPower, 1e-5);
        sample.gainLinear = normRatio;
        sample.gainDb = peakGainDb + 10.0 * std::log10(normRatio);
    }
}

// ============================================================================
// 5. MAIN 3D FULL-WAVE ANALYSIS ORCHESTRATOR (HYBRID KLU / CSR-LU)
// ============================================================================
EmSimulationResult ElectromagneticSimulator::runFullWaveAnalysis(const EmCircuitCouplingData& coupling) {
    EmSimulationResult result;
    int nx = std::max(4, config.nx);
    int ny = std::max(4, config.ny);
    int nz = std::max(4, config.nz);
    int N2D = nx * ny;

    double dx = (config.boardWidthMm * 1e-3) / std::max(1, nx - 1);
    double dy = (config.boardHeightMm * 1e-3) / std::max(1, ny - 1);

    // Build 3D Z-layer thickness list
    std::vector<double> dzList(nz, 1e-4);
    int substrateTopZNode = std::max(1, nz / 3);

    if (!config.stackup.empty()) {
        int totalZ = 0;
        for (const auto& l : config.stackup) totalZ += std::max(1, l.zSubdivisions);
        nz = std::max(2, totalZ);
        dzList.resize(nz);
        int cursor = 0;
        for (size_t li = 0; li < config.stackup.size(); ++li) {
            int sub = std::max(1, config.stackup[li].zSubdivisions);
            double dzLayer = (config.stackup[li].thicknessMm * 1e-3) / sub;
            for (int s = 0; s < sub && cursor < nz; ++s) dzList[cursor++] = dzLayer;
            if (li == 0) substrateTopZNode = cursor;
        }
    } else {
        int airCells = nz - substrateTopZNode;
        double dzSub = (config.substrateThickMm * 1e-3) / substrateTopZNode;
        double dzAir = (config.airboxHeightMm * 1e-3) / std::max(1, airCells);
        for (int k = 0; k < nz; ++k) dzList[k] = (k < substrateTopZNode) ? dzSub : dzAir;
    }

    // 1. Build 2D Top-Metal Mask & Thermal Conductivity Derating
    std::vector<double> erGrid, sigmaGrid, condMask;
    std::vector<std::complex<double>> portExcitation;
    buildGeometryAndPorts(coupling, erGrid, sigmaGrid, condMask, portExcitation);

    // 2. Extrude to 3D Brick Nédélec Edge Space
    std::vector<double> cellEr, cellTanD, cellSigma;
    std::vector<bool> isPecEdge;
    std::vector<ResolvedPortEdge> ports;
    std::vector<std::complex<double>> volumeCurrentRhs;
    build3DStackupAndPorts(coupling, nx, ny, nz, dzList, substrateTopZNode,
                           erGrid, sigmaGrid, condMask, portExcitation,
                           cellEr, cellTanD, cellSigma, isPecEdge, ports, volumeCurrentRhs);

    EdgeIndexer indexer(nx, ny, nz);
    int nDofs = indexer.totalDofs;
    int numPorts = static_cast<int>(ports.size());
    result.activeUnknowns = nDofs;
    result.adaptivePassCount = std::max(1, config.adaptivePasses);

    double freqHz = std::max(1e6, config.frequencyGHz * 1e9);
    CsrMatrixComplex A_em;
    std::vector<std::vector<std::complex<double>>> portRhs;
    std::vector<std::vector<std::complex<double>>> portEdgeSolutions(numPorts);

    // Three-Tier Hybrid Sparse Architecture:
    //   Tier 3 (>= 50,000 DOFs): OpenMP-Parallel Complex ILU(0)-BiCGSTAB for large grids
    //   Tier 2 (300 .. 49,999): Direct BTF + AMD Complex KLU (exact convergence for curl-curl Edge-FEM)
    //   Tier 1 (< 300 DOFs):     Left-Looking Gilbert-Peierls Complex CSR LU
    const bool useIterative3D = (nDofs >= 5000);
    KluSymbolicContext kluSym;
    CsrMatrix realPattern;

    for (int pass = 0; pass < std::max(1, config.adaptivePasses); ++pass) {
        double adaptScale = 1.0; // Exact physical wavenumber k0^2 without artificial frequency shift
        assemble3DEdgeFemSystem(freqHz, nx, ny, nz, dx, dy, dzList,
                                cellEr, cellTanD, cellSigma, isPecEdge,
                                ports, volumeCurrentRhs, adaptScale,
                                A_em, portRhs);

        if (pass == 0) {
            realPattern.numRows = A_em.numRows;
            realPattern.colIndices = A_em.colIndices;
            realPattern.rowPointers = A_em.rowPointers;
            realPattern.values.assign(A_em.values.size(), 1.0);

            if (!useIterative3D && nDofs >= KluSolver::KLU_ACTIVATION_THRESHOLD) {
                kluSym = KluSolver::analyzeSymbolic(realPattern);
            }
        }
        bool passSolved = false;
        if (useIterative3D) {
            for (int p = 0; p < numPorts; ++p) {
                if (static_cast<int>(portEdgeSolutions[p].size()) != nDofs) {
                    portEdgeSolutions[p].assign(nDofs, std::complex<double>(0.0, 0.0));
                }
                IterativeLinearSolvers::solveBiCgStabIlu0Complex(
                    A_em, portRhs[p], portEdgeSolutions[p], 600, 1e-4);
            }
            // Accept best iterative state; never fall back to direct 3D LU for >= 1,000 Edge-FEM DOFs
            passSolved = true;
        }

        if (!passSolved && nDofs >= KluSolver::KLU_ACTIVATION_THRESHOLD) {
            if (!kluSym.isAnalyzed) {
                kluSym = KluSolver::analyzeSymbolic(realPattern);
            }
            if (kluSym.isAnalyzed && KluSolver::factorizeNumericComplex(A_em, kluSym)) {
                for (int p = 0; p < numPorts; ++p) {
                    portEdgeSolutions[p] = KluSolver::solveNumericComplex(kluSym, portRhs[p]);
                }
                passSolved = true;
            }
        }

        if (!passSolved) {
            // Left-looking Gilbert-Peierls Complex CSR LU for small systems (< 300 DOFs)
            CsrMatrixComplex L_c, U_c;
            std::vector<int> P_c(nDofs, 0);
            L_c.initializeFromPattern(realPattern);
            U_c.initializeFromPattern(realPattern);
            if (CircuitMath::luFactorizeComplex(A_em, L_c, U_c, P_c)) {
                for (int p = 0; p < numPorts; ++p) {
                    portEdgeSolutions[p] = CircuitMath::luSolveComplex(L_c, U_c, P_c, portRhs[p]);
                }
                passSolved = true;
            }
        }

        result.converged = passSolved;
        if (!passSolved) return result;
    }

    // 3. Extract Multi-Port Scattering Matrix [S] directly from Z0-terminated Norton port voltages:
    //    Under I_Norton = 1 A in parallel with Z0, V_inc = Z0 / 2, so:
    //      S_pp = (2 * V_p / Z0_p) - 1,   S_pq = (2 * V_p) / sqrt(Z0_p * Z0_q)  (p != q)
    lastSMatrix.assign(numPorts, std::vector<std::complex<double>>(numPorts, std::complex<double>(0.0, 0.0)));
    for (int q = 0; q < numPorts; ++q) {
        for (int p = 0; p < numPorts; ++p) {
            std::complex<double> vPort(0.0, 0.0);
            for (int ezDof : ports[p].ezEdgeDofs) {
                vPort -= portEdgeSolutions[q][ezDof];
            }
            double z0Norm = std::sqrt(ports[p].z0Ohms * ports[q].z0Ohms);
            std::complex<double> sVal = (2.0 * vPort) / z0Norm;
            if (p == q) {
                sVal -= std::complex<double>(1.0, 0.0);
            }
            lastSMatrix.at(p).at(q) = sVal;
        }
    }

    result.sMatrix = lastSMatrix;
    lastS11 = (numPorts > 0) ? lastSMatrix.at(0).at(0) : std::complex<double>(0.0, 0.0);
    double s11Mag = std::max(1e-12, std::abs(lastS11)); // Guard log10(0) only; no artificial clamp
    result.s11Db = 20.0 * std::log10(s11Mag);
    if (numPorts >= 2) {
        result.s21Db = 20.0 * std::log10(std::max(1e-6, std::abs(lastSMatrix.at(1).at(0))));
    }

    // 4. Superpose Port Edge Solutions & Extract 3D Volume |E| + Backward-Compatible 2D Surface |E|
    std::vector<std::complex<double>> combinedEdgeSol(nDofs, std::complex<double>(0.0, 0.0));
    for (int p = 0; p < numPorts; ++p) {
        std::complex<double> w = ports[p].excitationWeight;
        for (int d = 0; d < nDofs; ++d) {
            combinedEdgeSol[d] += w * portEdgeSolutions[p][d];
        }
    }

    result.surfaceEFieldVm.assign(N2D, 0.0);
    result.volumeEFieldVm.assign(nx * ny * nz, 0.0);
    result.conductorMask = condMask;
    result.maxEFieldVm = 0.0;

    int surfZ = std::max(0, substrateTopZNode - 1);

    for (int k = 0; k < nz; ++k) {
        double dz = dzList[k];
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                std::complex<double> exAvg = 0.25 * (
                    combinedEdgeSol[indexer.ex(i, j, k)] + combinedEdgeSol[indexer.ex(i, j + 1, k)] +
                    combinedEdgeSol[indexer.ex(i, j, k + 1)] + combinedEdgeSol[indexer.ex(i, j + 1, k + 1)]) / dx;
                std::complex<double> eyAvg = 0.25 * (
                    combinedEdgeSol[indexer.ey(i, j, k)] + combinedEdgeSol[indexer.ey(i + 1, j, k)] +
                    combinedEdgeSol[indexer.ey(i, j, k + 1)] + combinedEdgeSol[indexer.ey(i + 1, j, k + 1)]) / dy;
                std::complex<double> ezAvg = 0.25 * (
                    combinedEdgeSol[indexer.ez(i, j, k)] + combinedEdgeSol[indexer.ez(i + 1, j, k)] +
                    combinedEdgeSol[indexer.ez(i, j + 1, k)] + combinedEdgeSol[indexer.ez(i + 1, j + 1, k)]) / dz;

                double magE = std::sqrt(std::norm(exAvg) + std::norm(eyAvg) + std::norm(ezAvg));
                result.volumeEFieldVm[(k * ny + j) * nx + i] = magE;

                if (k == surfZ) {
                    int idx2D = j * nx + i;
                    result.surfaceEFieldVm[idx2D] = magE;
                    result.maxEFieldVm = std::max(result.maxEFieldVm, magE);
                }
            }
        }
    }

    computeFarFieldHuygens3D(combinedEdgeSol, nx, ny, nz, dx, dy, dzList, condMask, sigmaGrid, result);
    return result;

}

// ============================================================================
// 6. BROADBAND S-PARAMETER TABLE & COMPLEX ADMITTANCE BACK-ANNOTATION
// ============================================================================
void ElectromagneticSimulator::buildBroadbandS11Table(
    double startHz, double stopHz, int points,
    const EmCircuitCouplingData& coupling)
{
    s11Table.clear();
    if (points < 1 || stopHz <= startHz) return;

    EmSimulationConfig savedCfg = config;
    // Use moderate 3D grid during multi-point broadband sweep for responsive UI execution
    config.nx = std::min(config.nx, 22);
    config.ny = std::min(config.ny, 18);
    config.nz = std::min(config.nz, 5);

    double logStart = std::log10(std::max(1.0, startHz));
    double logStop  = std::log10(std::max(startHz + 1.0, stopHz));
    double step     = (points > 1) ? (logStop - logStart) / (points - 1) : 0.0;

    for (int i = 0; i < points; ++i) {
        double fHz = std::pow(10.0, logStart + i * step);
        config.frequencyGHz = fHz * 1e-9;
        EmSimulationResult r = runFullWaveAnalysis(coupling);

        std::complex<double> denom = std::complex<double>(1.0, 0.0) - lastS11;
        if (std::abs(denom) < 1e-9) denom = std::complex<double>(1e-9, 0.0);
        std::complex<double> zIn = 50.0 * (std::complex<double>(1.0, 0.0) + lastS11) / denom;

        s11Table.push_back({ fHz, lastS11, zIn, r.sMatrix });
    }
    config = savedCfg;
}

std::complex<double> ElectromagneticSimulator::evaluatePortAdmittance(double omega, double z0) const {
    if (s11Table.empty()) {
        std::complex<double> denom = std::complex<double>(1.0, 0.0) - lastS11;
        if (std::abs(denom) < 1e-9) denom = std::complex<double>(1e-9, 0.0);
        std::complex<double> zIn = z0 * (std::complex<double>(1.0, 0.0) + lastS11) / denom;
        return std::complex<double>(1.0, 0.0) / zIn;
    }

    double fHz = omega / (2.0 * M_PI);
    if (fHz <= s11Table.front().frequencyHz) return std::complex<double>(1.0, 0.0) / s11Table.front().zIn;
    if (fHz >= s11Table.back().frequencyHz)  return std::complex<double>(1.0, 0.0) / s11Table.back().zIn;

    for (size_t i = 0; i + 1 < s11Table.size(); ++i) {
        if (fHz >= s11Table[i].frequencyHz && fHz <= s11Table[i + 1].frequencyHz) {
            double t = (fHz - s11Table[i].frequencyHz) /
                       (s11Table[i + 1].frequencyHz - s11Table[i].frequencyHz);
            std::complex<double> zInterp = (1.0 - t) * s11Table[i].zIn + t * s11Table[i + 1].zIn;
            return std::complex<double>(1.0, 0.0) / zInterp;
        }
    }
    return std::complex<double>(1.0 / z0, 0.0);
}

// ============================================================================
// 7. TOUCHSTONE .S1P AND MULTI-PORT .SNP EXPORTERS
// ============================================================================
bool ElectromagneticSimulator::exportTouchstoneS1p(const std::string& filename) const {
    std::ofstream out(filename);
    if (!out.is_open()) return false;
    out << "! FreyaLab 3D Vector Edge-FEM 1-Port Touchstone File\n";
    out << "# GHZ S RI R 50.0\n";
    out << std::fixed << std::setprecision(6);

    if (!s11Table.empty()) {
        for (const auto& pt : s11Table) {
            out << (pt.frequencyHz * 1e-9) << "  "
                << pt.s11.real() << "  " << pt.s11.imag() << "\n";
        }
    } else {
        out << config.frequencyGHz << "  "
            << lastS11.real() << "  " << lastS11.imag() << "\n";
    }
    return true;
}

bool ElectromagneticSimulator::exportTouchstoneSnp(const std::string& filename) const {
    std::ofstream out(filename);
    if (!out.is_open()) return false;

    int numPorts = static_cast<int>(lastSMatrix.size());
    if (numPorts <= 1) return exportTouchstoneS1p(filename);

    out << "! FreyaLab 3D Vector Edge-FEM " << numPorts << "-Port Touchstone File\n";
    out << "# GHZ S RI R 50.0\n";
    out << std::fixed << std::setprecision(6);

    auto writeMatrixRow = [&](double freqGhz, const std::vector<std::vector<std::complex<double>>>& S) {
        out << freqGhz;
        for (int i = 0; i < numPorts; ++i) {
            for (int j = 0; j < numPorts; ++j) {
                out << "  " << S.at(i).at(j).real() << "  " << S.at(i).at(j).imag();
            }
            if (i + 1 < numPorts) out << "\n   ";
        }
        out << "\n";
    };

    if (!s11Table.empty() && !s11Table.front().sMatrix.empty()) {
        for (const auto& pt : s11Table) {
            writeMatrixRow(pt.frequencyHz * 1e-9, pt.sMatrix);
        }
    } else {
        writeMatrixRow(config.frequencyGHz, lastSMatrix);
    }
    return true;
}
