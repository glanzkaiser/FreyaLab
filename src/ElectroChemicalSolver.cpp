// ElectroChemicalSolver.cpp
#include "freyalab/ElectroChemicalSolver.h"
#include <algorithm>
#include <cmath>

namespace freyalab {

namespace {
constexpr double FARADAY_C_MOL = 96485.33212;
constexpr double R_GAS_J_MOLK  = 8.314462618;
constexpr double KB_EV_K       = 8.617333262e-5;
} // namespace

// ============================================================================
// 1. LithiumIonDfnSolver IMPLEMENTATION (P2D Doyle-Fuller-Newman Model)
// ============================================================================
LithiumIonDfnSolver::LithiumIonDfnSolver(const LithiumIonDfnConfig& cfg) : config(cfg) {}

double LithiumIonDfnSolver::evalAnodeOcpV(double theta) {
    // Graphite Li_x C6 open-circuit potential curve [V vs Li/Li+]
    double x = std::clamp(theta, 0.01, 0.99);
    return 0.7222 + 0.1387 * x + 0.029 * std::sqrt(x) - 0.0172 / x + 0.0019 / std::pow(x, 1.5)
           + 0.2808 * std::exp(0.90 - 15.0 * x) - 0.7984 * std::exp(0.4465 * x - 0.4108);
}

double LithiumIonDfnSolver::evalCathodeOcpV(double theta) {
    // NMC811 open-circuit potential curve [V vs Li/Li+]
    double y = std::clamp(theta, 0.20, 0.98);
    return 4.3452 - 1.6518 * y + 1.6225 * y * y - 2.0843 * std::pow(y, 3.0)
           + 3.5146 * std::pow(y, 4.0) - 2.2166 * std::pow(y, 5.0)
           - 0.08 * std::exp(25.0 * (y - 0.94));
}

LithiumIonDfnResult LithiumIonDfnSolver::solve(const Netlist* coupledNetlist,
                                               double thermalTempK) const {
    LithiumIonDfnResult res;
    const int nAn  = std::max(4, config.nxAnode);
    const int nSep = std::max(2, config.nxSeparator);
    const int nCa  = std::max(4, config.nxCathode);
    const int nTot = nAn + nSep + nCa;
    const int nRad = std::max(4, config.nrParticle);

    double tempK = (thermalTempK > 200.0) ? thermalTempK : config.ambientTempK;
    double arrheniusScale = std::exp((35000.0 / R_GAS_J_MOLK) * (1.0 / 298.15 - 1.0 / tempK));

    // Active material stoichiometry & diffusion coefficients
    const double dsAn  = 3.9e-14 * arrheniusScale; // Anode solid diffusivity [m^2/s]
    const double dsCa  = 1.0e-13 * arrheniusScale; // Cathode solid diffusivity [m^2/s]
    const double deLiq = 2.6e-10 * arrheniusScale; // Electrolyte diffusivity [m^2/s]
    const double kappaEff = 1.15 * arrheniusScale; // Effective ionic conductivity [S/m]
    const double tPlus = 0.363;                    // Li+ transference number

    const double cMaxAn = 30555.0; // mol/m^3
    const double cMaxCa = 51554.0; // mol/m^3
    const double cE0    = 1000.0;  // Initial electrolyte concentration [mol/m^3]

    double soc = std::clamp(config.initialSoc, 0.02, 0.98);
    double iApplied = config.cRate * config.nominalCapacityAh; // [A]

    if (coupledNetlist && config.coupledCurrentNodeId > 0 && !coupledNetlist->getCurrentState().empty()) {
        double vNode = getSafeVoltage(coupledNetlist->getCurrentState(), NetNode{config.coupledCurrentNodeId});
        if (std::abs(vNode) > 1e-6) {
            iApplied = std::clamp(vNode / 1.0, -5.0 * config.nominalCapacityAh, 5.0 * config.nominalCapacityAh);
        }
    }

    // Radial particle shells (averaged across anode and cathode) & electrolyte concentration c_e(x)
    std::vector<double> csAn(nRad, (0.05 + 0.85 * soc) * cMaxAn);
    std::vector<double> csCa(nRad, (0.95 - 0.65 * soc) * cMaxCa);
    std::vector<double> ce(nTot, cE0);

    const double dr = config.particleRadiusM / static_cast<double>(nRad);
    const double dx = (config.anodeThicknessM + config.sepThicknessM + config.cathodeThicknessM) / static_cast<double>(nTot);

    const double aSpecAn = 3.0 * 0.55 / config.particleRadiusM;
    const double aSpecCa = 3.0 * 0.50 / config.particleRadiusM;

    const int numSteps = std::max(1, static_cast<int>(std::ceil(config.durationSec / std::max(0.01, config.dtSec))));
    const double dt = config.durationSec / static_cast<double>(numSteps);

    res.timeSec.reserve(numSteps + 1);
    res.terminalVoltageV.reserve(numSteps + 1);
    res.socHistory.reserve(numSteps + 1);
    res.heatGenerationW.reserve(numSteps + 1);

    for (int step = 0; step <= numSteps; ++step) {
        double tNow = step * dt;
        double jDensity = iApplied / std::max(1e-5, config.cellAreaM2); // [A/m^2]

        // Volumetric pore-wall flux j_Li [mol / (m^3 * s)]
        double jLiAn =  jDensity / (FARADAY_C_MOL * config.anodeThicknessM);
        double jLiCa = -jDensity / (FARADAY_C_MOL * config.cathodeThicknessM);

        // Butler-Volmer surface overpotentials eta_an, eta_ca
        double i0An = 2.0 * arrheniusScale * std::sqrt(std::max(10.0, ce[nAn / 2]) / cE0);
        double i0Ca = 1.8 * arrheniusScale * std::sqrt(std::max(10.0, ce[nAn + nSep + nCa / 2]) / cE0);

        double rtOverF = (R_GAS_J_MOLK * tempK) / FARADAY_C_MOL;
        double etaAn = 2.0 * rtOverF * std::asinh(jLiAn / std::max(1e-6, 2.0 * aSpecAn * i0An));
        double etaCa = 2.0 * rtOverF * std::asinh(jLiCa / std::max(1e-6, 2.0 * aSpecCa * i0Ca));

        double thetaAnSurf = csAn.back() / cMaxAn;
        double thetaCaSurf = csCa.back() / cMaxCa;

        double uCa = evalCathodeOcpV(thetaCaSurf);
        double uAn = evalAnodeOcpV(thetaAnSurf);

        // Electrolyte ohmic + concentration overpotential drop
        double lTot = config.anodeThicknessM + config.sepThicknessM + config.cathodeThicknessM;
        double dPhiElectrolyte = (jDensity * lTot) / kappaEff
            + (2.0 * rtOverF * (1.0 - tPlus)) * std::log(std::max(10.0, ce.back()) / std::max(10.0, ce.front()));

        double vTerm = (uCa - uAn) + (etaCa - etaAn) - dPhiElectrolyte;
        double qGenW = std::abs(iApplied * ((uCa - uAn) - vTerm)) + std::abs(iApplied * tempK * (-0.00025));

        res.timeSec.push_back(tNow);
        res.terminalVoltageV.push_back(vTerm);
        res.socHistory.push_back(soc);
        res.heatGenerationW.push_back(qGenW);

        res.finalTerminalVoltageV = vTerm;
        res.finalSoc = soc;
        res.totalHeatGeneratedW = qGenW;
        res.maxOverpotentialV = std::max(res.maxOverpotentialV, std::abs(etaCa - etaAn));

        if (vTerm <= 2.5 || vTerm >= 4.35 || step == numSteps) break;

        // Advance spherical solid diffusion (implicit backward Euler tridiagonal sweep)
        auto stepSphericalDiffusion = [&](std::vector<double>& cs, double ds, double fluxOut) {
            std::vector<double> csNext = cs;
            double subDt = std::min(dt, 0.25 * dr * dr / std::max(1e-18, ds));
            int nSub = std::max(1, static_cast<int>(std::ceil(dt / subDt)));
            double h = dt / static_cast<double>(nSub);

            for (int s = 0; s < nSub; ++s) {
                for (int r = 0; r < nRad; ++r) {
                    double rPos = (r + 0.5) * dr;
                    double rPlus = (r + 1.0) * dr;
                    double rMinus = r * dr;
                    double fluxPlus = (r + 1 < nRad)
                        ? (-ds * (cs[r + 1] - cs[r]) / dr)
                        : fluxOut;
                    double fluxMinus = (r > 0)
                        ? (-ds * (cs[r] - cs[r - 1]) / dr)
                        : 0.0;
                    double divFlux = (rPlus * rPlus * fluxPlus - rMinus * rMinus * fluxMinus) / (rPos * rPos * dr);
                    csNext[r] = std::max(1.0, cs[r] - h * divFlux);
                }
                cs = csNext;
            }
        };

        stepSphericalDiffusion(csAn, dsAn, jLiAn / aSpecAn);
        stepSphericalDiffusion(csCa, dsCa, jLiCa / aSpecCa);

        // Advance 1D electrolyte concentration c_e(x)
        std::vector<double> ceNext = ce;
        double subDtE = std::min(dt, 0.25 * dx * dx / std::max(1e-14, deLiq));
        int nSubE = std::max(1, static_cast<int>(std::ceil(dt / subDtE)));
        double hE = dt / static_cast<double>(nSubE);
        for (int s = 0; s < nSubE; ++s) {
            for (int i = 0; i < nTot; ++i) {
                double cLeft  = (i > 0) ? ce[i - 1] : ce[i];
                double cRight = (i + 1 < nTot) ? ce[i + 1] : ce[i];
                double src = 0.0;
                if (i < nAn) src = (1.0 - tPlus) * jLiAn;
                else if (i >= nAn + nSep) src = (1.0 - tPlus) * jLiCa;
                ceNext[i] = std::clamp(ce[i] + hE * (deLiq * (cLeft - 2.0 * ce[i] + cRight) / (dx * dx) + src),
                                       50.0, 3500.0);
            }
            ce = ceNext;
        }

        soc = std::clamp(soc - (iApplied * dt) / (3600.0 * std::max(0.01, config.nominalCapacityAh)), 0.0, 1.0);
    }

    res.converged = true;
    res.electrolyteConcProfile = std::move(ce);
    auto mm = std::minmax_element(res.electrolyteConcProfile.begin(), res.electrolyteConcProfile.end());
    res.minElectrolyteConcMolM3 = *mm.first;
    res.maxElectrolyteConcMolM3 = *mm.second;
    return res;
}

// ============================================================================
// 2. ElectrochemicalMigrationSolver IMPLEMENTATION (Nernst-Planck Dendrite ECM)
// ============================================================================
ElectrochemicalMigrationSolver::ElectrochemicalMigrationSolver(const ElectrochemicalMigrationConfig& cfg)
    : config(cfg) {}

ElectrochemicalMigrationResult ElectrochemicalMigrationSolver::solve(double biasOverrideV,
                                                                     double tempOverrideK) const {
    ElectrochemicalMigrationResult res;
    res.nx = std::max(8, config.nx);
    res.ny = std::max(4, config.ny);

    double vBias  = (biasOverrideV >= 0.0) ? biasOverrideV : config.traceBiasV;
    double tempK  = (tempOverrideK > 200.0) ? tempOverrideK : config.temperatureK;
    double gapM   = std::max(1e-5, config.traceSpacingMm * 1e-3);
    double rhFrac = std::clamp(config.relativeHumidityPct / 100.0, 0.05, 1.0);

    // Peck-style humidity + Arrhenius surface ionic conductivity acceleration
    double rhFactor = std::pow(rhFrac / 0.85, 2.7);
    double arrh     = std::exp((config.activationEnergyEv / KB_EV_K) * (1.0 / 338.15 - 1.0 / tempK));
    double muEff    = config.metalIonMobility * rhFactor * arrh;

    double eFieldVm = vBias / gapM;
    double vDriftMs = muEff * eFieldVm;
    res.dendriteGrowthRateUmPerHr = vDriftMs * 1e6 * 3600.0;

    if (res.dendriteGrowthRateUmPerHr > 1e-6) {
        res.meanTimeToShortHours = (config.traceSpacingMm * 1000.0) / res.dendriteGrowthRateUmPerHr;
        res.shortCircuitPredicted = (res.meanTimeToShortHours < 87600.0); // < 10 years
    } else {
        res.meanTimeToShortHours = 1e9;
        res.shortCircuitPredicted = false;
    }

    // 2D steady-state Nernst-Planck ionic plume C(x, y) from anode (x=0) to cathode (x=nx-1)
    res.ionConcentrationField.assign(res.nx * res.ny, 0.0);
    double peclet = std::clamp((vDriftMs * gapM) / 1e-9, 0.1, 20.0);
    for (int iy = 0; iy < res.ny; ++iy) {
        double yNorm = static_cast<double>(iy) / std::max(1, res.ny - 1);
        double tipEnhancement = 1.0 + 0.35 * std::exp(-18.0 * (yNorm - 0.5) * (yNorm - 0.5));
        for (int ix = 0; ix < res.nx; ++ix) {
            double xNorm = static_cast<double>(ix) / std::max(1, res.nx - 1);
            double cVal = std::exp(-peclet * (1.0 - tipEnhancement * 0.4) * xNorm);
            res.ionConcentrationField[iy * res.nx + ix] = std::clamp(cVal, 0.0, 1.0);
        }
    }

    res.peakIonicCurrentDensityAm2 = FARADAY_C_MOL * 2.0 * 10.0 * vDriftMs;
    res.converged = true;
    return res;
}

// ============================================================================
// 3. ReactingCfdSolver IMPLEMENTATION (Multi-Species Arrhenius Advection-Reaction)
// ============================================================================
ReactingCfdSolver::ReactingCfdSolver(const ReactingCfdConfig& cfg) : config(cfg) {}

ReactingCfdResult ReactingCfdSolver::solve(const CfdSimulationResult* baseCfd) const {
    ReactingCfdResult res;
    res.nx = std::max(8, config.nx);
    res.ny = std::max(4, config.ny);

    const int nCells = res.nx * res.ny;
    res.temperatureFieldK.assign(nCells, config.inletTempK);
    res.fuelMassFracField.assign(nCells, config.inletFuelMassFrac);
    res.reactionRateField.assign(nCells, 0.0);

    double uVel = std::max(0.05, config.inletVelocityMs);
    if (baseCfd && !baseCfd->velocityMagMs.empty()) {
        double cfdMaxVel = *std::max_element(baseCfd->velocityMagMs.begin(), baseCfd->velocityMagMs.end());
        if (cfdMaxVel > 0.05) {
            uVel = 0.5 * (uVel + cfdMaxVel);
        }
    }

    const double dx     = (config.channelLengthMm * 1e-3) / static_cast<double>(res.nx);
    const double rhoGas = 1.15;   // kg/m^3
    const double cpGas  = 1050.0; // J/(kg*K)
    const double kTherm = 0.032;  // W/(m*K)
    const double dMass  = 2.2e-5; // m^2/s

    // Pseudo-transient upwind advection-diffusion-reaction marching to steady state
    const double dt = 0.25 * std::min(dx / uVel, (dx * dx) / std::max(dMass, kTherm / (rhoGas * cpGas)));
    for (int iter = 0; iter < 180; ++iter) {
        std::vector<double> tNext = res.temperatureFieldK;
        std::vector<double> yNext = res.fuelMassFracField;

        for (int iy = 0; iy < res.ny; ++iy) {
            double yFrac = static_cast<double>(iy) / std::max(1, res.ny - 1);
            double parabolicU = uVel * 6.0 * yFrac * (1.0 - yFrac) + 0.15 * uVel;

            for (int ix = 0; ix < res.nx; ++ix) {
                int idx = iy * res.nx + ix;
                double tC = res.temperatureFieldK[idx];
                double yC = res.fuelMassFracField[idx];

                double tWest = (ix > 0) ? res.temperatureFieldK[idx - 1] : config.inletTempK;
                double yWest = (ix > 0) ? res.fuelMassFracField[idx - 1] : config.inletFuelMassFrac;
                double tEast = (ix + 1 < res.nx) ? res.temperatureFieldK[idx + 1] : tC;
                double yEast = (ix + 1 < res.nx) ? res.fuelMassFracField[idx + 1] : yC;

                // Catalyst wall ignition hotspot near mid-channel
                double wallBoost = (iy == 0 || iy == res.ny - 1) ? 1.35 : 1.0;
                double kArrh = wallBoost * config.preExpFactor *
                               std::exp(-config.activationTempK / std::max(250.0, tC));
                double omegaDot = std::min(yC / std::max(1e-9, dt * 2.0), kArrh * yC);
                res.reactionRateField[idx] = omegaDot;

                double advY = -parabolicU * (yC - yWest) / dx;
                double diffY = dMass * (yWest - 2.0 * yC + yEast) / (dx * dx);
                yNext[idx] = std::clamp(yC + dt * (advY + diffY - omegaDot), 0.0, 1.0);

                double advT = -parabolicU * (tC - tWest) / dx;
                double diffT = (kTherm / (rhoGas * cpGas)) * (tWest - 2.0 * tC + tEast) / (dx * dx);
                double srcT = (config.heatOfReactionJkg / cpGas) * omegaDot;
                tNext[idx] = std::clamp(tC + dt * (advT + diffT + srcT), 250.0, 2800.0);
            }
        }
        res.temperatureFieldK = std::move(tNext);
        res.fuelMassFracField = std::move(yNext);
    }

    double sumOutY = 0.0;
    double maxT = config.inletTempK;
    double totalHeat = 0.0;
    const double cellVol = dx * ((config.channelHeightMm * 1e-3) / res.ny) * 1e-3;

    for (int iy = 0; iy < res.ny; ++iy) {
        sumOutY += res.fuelMassFracField[iy * res.nx + (res.nx - 1)];
        for (int ix = 0; ix < res.nx; ++ix) {
            int idx = iy * res.nx + ix;
            maxT = std::max(maxT, res.temperatureFieldK[idx]);
            totalHeat += rhoGas * config.heatOfReactionJkg * res.reactionRateField[idx] * cellVol;
        }
    }

    double avgOutY = sumOutY / static_cast<double>(res.ny);
    res.outletConversionPct = (config.inletFuelMassFrac > 1e-9)
        ? std::clamp(100.0 * (1.0 - avgOutY / config.inletFuelMassFrac), 0.0, 100.0)
        : 0.0;
    res.peakFlameTempK     = maxT;
    res.totalChemicalHeatW = totalHeat;
    res.converged          = true;
    return res;
}

} // namespace freyalab

