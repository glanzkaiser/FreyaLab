// PeriodicAnalysis.cpp
#include "freyalab/PeriodicAnalysis.h"
#include "freyalab/DCCircuit.h"
#include "freyalab/math.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace freyalab {

PeriodicAnalyzer::PeriodicAnalyzer(Netlist& net) : netlist(net) {}

std::vector<double> PeriodicAnalyzer::integrateOnePeriod(
    const std::vector<double>& initState,
    double tStart,
    double periodSec,
    int numSamples,
    std::vector<double>* outTimes,
    std::vector<std::vector<double>>* outTrajectory)
{
    netlist.getStateV()    = initState;
    netlist.getHistoricV() = initState;
    netlist.getMidpointV() = initState;

    // Initialize dynamic device histories at tStart from initState
    MnaMatrixContext initCtx{
        netlist.getGMatrix(), netlist.getBVector(),
        &netlist.getStateV(), &netlist.getHistoricV(), &netlist.getMidpointV(),
        tStart, 0.0, 0, MnaIndex{},
        netlist.getTemperatureCelsius(),
        netlist.getThermalVoltage()
    };
    netlist.inspectComponents([&initCtx](Component& comp, MnaIndex extraIdx) {
        initCtx.assignedExtraIdx = extraIdx;
        comp.updateHistory(initCtx);
    });

    if (outTimes) {
        outTimes->clear();
        outTimes->reserve(numSamples);
    }
    if (outTrajectory) {
        outTrajectory->clear();
        outTrajectory->reserve(numSamples);
    }

    const double stepSpan = periodSec / static_cast<double>(numSamples);
    for (int m = 0; m < numSamples; ++m) {
        double segStart = tStart + m * stepSpan;
        double segStop  = segStart + stepSpan;

        if (outTimes) outTimes->push_back(m * stepSpan);
        if (outTrajectory) outTrajectory->push_back(netlist.getCurrentState());

        NetlistSimulationOptions segOpts;
        segOpts.startTime            = segStart;
        segOpts.stopTime             = segStop;
        segOpts.initialDt            = stepSpan * 0.5;
        segOpts.minDt                = std::max(1e-18, stepSpan * 1e-6);
        segOpts.maxDt                = stepSpan;
        segOpts.relTol               = 1e-3;
        segOpts.absTol               = 1e-6;
        segOpts.maxIterations        = 35;
        segOpts.useInitialConditions = true;

        netlist.simulate(segOpts);
    }

    return netlist.getCurrentState();
}

PssResult PeriodicAnalyzer::runPss(const PssOptions& opts) {
    PssResult res;
    res.fundamentalHz = std::max(1.0, opts.fundamentalHz);
    res.periodSec     = 1.0 / res.fundamentalHz;

    netlist.buildSparsityPattern();
    const int sysSize = netlist.getTotalSystemSize();
    if (sysSize <= 0) return res;

    // Ensure power-of-2 sample count for exact FFT conversion in PNOISE
    int nSamples = 16;
    while (nSamples < opts.numTimeSamples) {
        nSamples <<= 1;
    }

    // 1. Seed initial state from DC Operating Point + optional tstab transient settle
    try {
        DCCircuit dc(netlist);
        dc.solveMna();
    } catch (...) {}

    double tCursor = 0.0;
    if (opts.tstab > 0.0) {
        NetlistSimulationOptions stabOpts;
        stabOpts.startTime = 0.0;
        stabOpts.stopTime  = opts.tstab;
        stabOpts.initialDt = res.periodSec / 32.0;
        stabOpts.minDt     = std::max(1e-16, res.periodSec * 1e-5);
        stabOpts.maxDt     = res.periodSec / 8.0;
        netlist.simulate(stabOpts);
        tCursor = opts.tstab;
    }

    std::vector<double> x0 = netlist.getCurrentState();

    auto norm2 = [](const std::vector<double>& v) -> double {
        double s = 0.0;
        for (double x : v) s += x * x;
        return std::sqrt(s);
    };

    // Save initial device checkpoints so every shooting trial starts identically
    netlist.inspectComponents([](Component& comp, MnaIndex) {
        comp.saveCheckpoint();
    });

    auto evalShootingResidual = [&](const std::vector<double>& candX0,
                                    std::vector<double>& outShootRes,
                                    std::vector<double>* outTimes = nullptr,
                                    std::vector<std::vector<double>>* outTraj = nullptr) {
        netlist.inspectComponents([](Component& comp, MnaIndex) {
            comp.restoreCheckpoint();
        });
        std::vector<double> xT = integrateOnePeriod(candX0, tCursor, res.periodSec, nSamples, outTimes, outTraj);
        outShootRes.resize(sysSize);
        for (int i = 0; i < sysSize; ++i) {
            outShootRes[i] = xT[i] - candX0[i];
        }
    };

    std::vector<double> fShoot;
    evalShootingResidual(x0, fShoot);
    double rNorm = norm2(fShoot);

    // 2. Shooting Newton-GMRES Loop: solve (Phi(T0, 0) - I) * dx0 = -(x(T0) - x0)
    for (int iter = 0; iter < opts.maxShootingIters; ++iter) {
        res.shootingIterations = iter + 1;
        res.finalShootingResidual = rNorm;

        if (rNorm <= opts.absTol) {
            res.converged = true;
            break;
        }

        int mMax = std::min(opts.gmresRestart, sysSize);
        std::vector<double> dx0(sysSize, 0.0);
        std::vector<double> r0(sysSize);
        for (int i = 0; i < sysSize; ++i) r0[i] = -fShoot[i];

        double beta = norm2(r0);
        if (beta < 1e-30) break;

        std::vector<std::vector<double>> V(mMax + 1, std::vector<double>(sysSize, 0.0));
        for (int i = 0; i < sysSize; ++i) V[0][i] = r0[i] / beta;

        std::vector<std::vector<double>> H(mMax + 1, std::vector<double>(mMax, 0.0));
        std::vector<double> cs(mMax, 0.0), sn(mMax, 0.0), g(mMax + 1, 0.0);
        g[0] = beta;

        int mUsed = 0;
        for (int j = 0; j < mMax; ++j) {
            mUsed = j + 1;
            double vNorm = norm2(V[j]);
            double eps = (vNorm > 1e-20) ? (1e-6 * std::max(1.0, norm2(x0)) / vNorm) : 1e-6;

            std::vector<double> xPert(sysSize);
            for (int i = 0; i < sysSize; ++i) xPert[i] = x0[i] + eps * V[j][i];

            std::vector<double> fPert;
            evalShootingResidual(xPert, fPert);

            // Matrix-free Monodromy directional derivative: (Phi - I) * V[j]
            std::vector<double> w(sysSize);
            for (int i = 0; i < sysSize; ++i) {
                w[i] = (fPert[i] - fShoot[i]) / eps;
            }

            for (int i = 0; i <= j; ++i) {
                double hij = 0.0;
                for (int idx = 0; idx < sysSize; ++idx) hij += V[i][idx] * w[idx];
                H[i][j] = hij;
                for (int idx = 0; idx < sysSize; ++idx) w[idx] -= hij * V[i][idx];
            }
            double wNorm = norm2(w);
            H[j + 1][j] = wNorm;
            if (wNorm > 1e-24) {
                for (int idx = 0; idx < sysSize; ++idx) V[j + 1][idx] = w[idx] / wNorm;
            }

            for (int i = 0; i < j; ++i) {
                double temp = cs[i] * H[i][j] + sn[i] * H[i + 1][j];
                H[i + 1][j] = -sn[i] * H[i][j] + cs[i] * H[i + 1][j];
                H[i][j] = temp;
            }
            double denom = std::hypot(H[j][j], H[j + 1][j]);
            if (denom < 1e-24) denom = 1e-24;
            cs[j] = H[j][j] / denom;
            sn[j] = H[j + 1][j] / denom;
            H[j][j] = cs[j] * H[j][j] + sn[j] * H[j + 1][j];
            H[j + 1][j] = 0.0;

            g[j + 1] = -sn[j] * g[j];
            g[j]     =  cs[j] * g[j];

            if (std::abs(g[j + 1]) <= 1e-3 * beta) break;
        }

        std::vector<double> y(mUsed, 0.0);
        for (int i = mUsed - 1; i >= 0; --i) {
            double sum = g[i];
            for (int j = i + 1; j < mUsed; ++j) sum -= H[i][j] * y[j];
            y[i] = (std::abs(H[i][i]) > 1e-24) ? (sum / H[i][i]) : 0.0;
        }
        for (int j = 0; j < mUsed; ++j) {
            for (int idx = 0; idx < sysSize; ++idx) dx0[idx] += y[j] * V[j][idx];
        }

        // Armijo damping line search
        double lambda = 1.0;
        std::vector<double> xTrial, fTrial;
        double rTrial = rNorm;
        for (int ls = 0; ls < 6; ++ls) {
            xTrial.resize(sysSize);
            for (int i = 0; i < sysSize; ++i) xTrial[i] = x0[i] + lambda * dx0[i];
            evalShootingResidual(xTrial, fTrial);
            rTrial = norm2(fTrial);
            if (rTrial < rNorm || lambda <= 0.0625) break;
            lambda *= 0.5;
        }

        x0 = std::move(xTrial);
        fShoot = std::move(fTrial);
        rNorm = rTrial;

        if (norm2(dx0) * lambda <= opts.absTol + opts.relTol * norm2(x0) && rNorm <= opts.absTol * 50.0) {
            res.converged = true;
            res.finalShootingResidual = rNorm;
            break;
        }
    }

    // 3. Record converged periodic trajectory & compute harmonic spectrum via Radix-2 FFT
    evalShootingResidual(x0, fShoot, &res.sampleTimes, &res.periodicStates);

    int maxHarm = nSamples / 2;
    res.stateHarmonics.assign(maxHarm + 1, std::vector<std::complex<double>>(sysSize));
    for (int idx = 0; idx < sysSize; ++idx) {
        std::vector<std::complex<double>> buf(nSamples);
        for (int m = 0; m < nSamples; ++m) {
            buf[m] = std::complex<double>(res.periodicStates[m][idx], 0.0);
        }
        HarmonicBalanceSolver::fftRadix2(buf, false);
        double invN = 1.0 / static_cast<double>(nSamples);
        res.stateHarmonics[0][idx] = buf[0] * invN;
        for (int k = 1; k <= maxHarm; ++k) {
            res.stateHarmonics[k][idx] = 2.0 * buf[k] * invN;
        }
    }

    if (opts.exportCsv && !opts.csvPath.empty()) {
        std::ofstream csv(opts.csvPath);
        if (csv.is_open()) {
            csv << "Time_s";
            int nNodes = netlist.getNumNodes();
            for (int nid = 1; nid <= nNodes; ++nid) {
                csv << ",V(" << netlist.getNodeName(NetNode{nid}) << ")";
            }
            csv << "\n";
            for (int m = 0; m < nSamples; ++m) {
                csv << std::scientific << std::setprecision(6) << res.sampleTimes[m];
                for (int nid = 1; nid <= nNodes; ++nid) {
                    MnaIndex mIdx = MnaIndex::fromNetNode(NetNode{nid});
                    csv << "," << (mIdx.isValid() ? res.periodicStates[m][mIdx.idx] : 0.0);
                }
                csv << "\n";
            }
        }
    }

    return res;
}

PnoiseResult PeriodicAnalyzer::runPnoise(const PssResult& pss, const PnoiseOptions& opts) {
    PnoiseResult pRes;
    const int sysSize = netlist.getTotalSystemSize();
    const int nSamples = static_cast<int>(pss.periodicStates.size());
    if (sysSize <= 0 || nSamples < 4) return pRes;

    const int M = std::max(1, std::min(opts.maxSideband, nSamples / 2 - 1));
    const int numSidebands = 2 * M + 1; // Sideband indices p in [-M, +M] -> slot s = p + M
    const int floquetDim   = numSidebands * sysSize;
    const double omega0    = 2.0 * M_PI * pss.fundamentalHz;
    const double kB        = 1.380649e-23;
    const double qE          = 1.602176634e-19;
    const double activeTempC = netlist.getTemperatureCelsius();
    const double tempK       = netlist.getTemperatureKelvin();

    // 1. Sample time-varying small-signal conductance G(t_m) & capacitance C(t_m) along PSS trajectory
    std::vector<CsrMatrix> G_time(nSamples);
    std::vector<CsrMatrix> C_time(nSamples);
    std::vector<double> timeAvgNoisePsd(sysSize, 0.0);

    for (int m = 0; m < nSamples; ++m) {
        G_time[m].initializeFromPattern(netlist.getGMatrix());
        C_time[m].initializeFromPattern(netlist.getGMatrix());

        // Extract G(t_m) at omega=0 and Im(Y(1 rad/s)) = C(t_m) via stampAC around periodicStates[m]
        CsrMatrixComplex Y_dc, Y_cap;
        Y_dc.initializeFromPattern(netlist.getGMatrix());
        Y_cap.initializeFromPattern(netlist.getGMatrix());
        std::vector<std::complex<double>> dummyB(sysSize);

        netlist.inspectComponents([&](Component& comp, MnaIndex) {
            comp.stampAC(Y_dc,  dummyB, 0.0, pss.periodicStates[m], activeTempC);
            comp.stampAC(Y_cap, dummyB, 1.0, pss.periodicStates[m], activeTempC);
        });

        for (size_t idx = 0; idx < G_time[m].values.size(); ++idx) {
            G_time[m].values[idx] = Y_dc.values[idx].real();
            C_time[m].values[idx] = Y_cap.values[idx].imag();
        }

        // Accumulate cyclostationary thermal noise from G(t_m) + shot noise from active junctions only
        for (int r = 0; r < sysSize; ++r) {
            double gDiag = 0.0;
            for (int nz = G_time[m].rowPointers[r]; nz < G_time[m].rowPointers[r + 1]; ++nz) {
                if (G_time[m].colIndices[nz] == r) {
                    gDiag = std::max(0.0, G_time[m].values[nz]);
                    break;
                }
            }
            timeAvgNoisePsd[r] += (4.0 * kB * tempK * gDiag) / static_cast<double>(nSamples);
        }

	netlist.inspectComponents([&](Component& comp, MnaIndex extraIdx) {
            ComponentType cType = comp.getType();
            if (cType == ComponentType::DIODE || cType == ComponentType::BJT || cType == ComponentType::MOSFET) {
                SimulationContext sCtx = netlist.makeSimulationContext(
                    pss.periodicStates[m], 0.0, 0, pss.sampleTimes[m]);
                double iBranch = std::abs(comp.calculateCurrent(sCtx, extraIdx));
                double psdShot = 2.0 * qE * iBranch;
                for (NetNode nd : comp.getNodes()) {
                    MnaIndex mIdx = MnaIndex::fromNetNode(nd);
                    if (mIdx.isValid()) {
                        timeAvgNoisePsd[mIdx.idx] += psdShot / static_cast<double>(nSamples);
                    }
                }
            }
        });
    }

    // 2. Transform G(t_m) and C(t_m) into harmonic Fourier matrix blocks G_harm[k], C_harm[k]
    const int nnz = static_cast<int>(netlist.getGMatrix().values.size());
    std::vector<std::vector<std::complex<double>>> G_harm(nSamples, std::vector<std::complex<double>>(nnz));
    std::vector<std::vector<std::complex<double>>> C_harm(nSamples, std::vector<std::complex<double>>(nnz));

    for (int nz = 0; nz < nnz; ++nz) {
        std::vector<std::complex<double>> gSeq(nSamples), cSeq(nSamples);
        for (int m = 0; m < nSamples; ++m) {
            gSeq[m] = std::complex<double>(G_time[m].values[nz], 0.0);
            cSeq[m] = std::complex<double>(C_time[m].values[nz], 0.0);
        }
        HarmonicBalanceSolver::fftRadix2(gSeq, false);
        HarmonicBalanceSolver::fftRadix2(cSeq, false);
        double invN = 1.0 / static_cast<double>(nSamples);
        for (int k = 0; k < nSamples; ++k) {
            G_harm[k][nz] = gSeq[k] * invN;
            C_harm[k][nz] = cSeq[k] * invN;
        }
    }

    // Build offset frequency grid
    int nPts = std::max(2, opts.points);
    pRes.offsetFrequenciesHz.resize(nPts);
    for (int i = 0; i < nPts; ++i) {
        double frac = static_cast<double>(i) / static_cast<double>(nPts - 1);
        if (opts.scaleType == "LIN") {
            pRes.offsetFrequenciesHz[i] = opts.startOffsetHz + frac * (opts.stopOffsetHz - opts.startOffsetHz);
        } else {
            double logStart = std::log10(std::max(1e-3, opts.startOffsetHz));
            double logStop  = std::log10(std::max(1e-2, opts.stopOffsetHz));
            pRes.offsetFrequenciesHz[i] = std::pow(10.0, logStart + frac * (logStop - logStart));
        }
    }

    pRes.outputNoisePsdV2Hz.assign(nPts, 0.0);
    pRes.outputNoiseDensity.assign(nPts, 0.0);
    pRes.phaseNoiseDbcHz.assign(nPts, -200.0);

    MnaIndex idxOutP = MnaIndex::fromNetNode(opts.outPos);
    MnaIndex idxOutN = MnaIndex::fromNetNode(opts.outNeg);

    // Estimate fundamental carrier power (V^2 / 2) at output node for dBc/Hz phase noise
    double carrierV2 = 1e-12;
    if (pss.stateHarmonics.size() > 1) {
        std::complex<double> v1p = idxOutP.isValid() ? pss.stateHarmonics[1][idxOutP.idx] : std::complex<double>(0.0, 0.0);
        std::complex<double> v1n = idxOutN.isValid() ? pss.stateHarmonics[1][idxOutN.idx] : std::complex<double>(0.0, 0.0);
        carrierV2 = std::max(1e-12, 0.5 * std::norm(v1p - v1n));
    }

    const CsrMatrix& basePattern = netlist.getGMatrix();

    // 3. Pre-build structural sparsity pattern of H^H once before the frequency loop
    std::vector<std::vector<int>> patternCols(floquetDim);
    for (int p = -M; p <= M; ++p) {
        int rowSb = p + M;
        for (int q = -M; q <= M; ++q) {
            int colSb = q + M;
            int harmDiff = ((p - q) % nSamples + nSamples) % nSamples;
            for (int r = 0; r < sysSize; ++r) {
                int globalRow = rowSb * sysSize + r;
                for (int nz = basePattern.rowPointers[r]; nz < basePattern.rowPointers[r + 1]; ++nz) {
                    int c = basePattern.colIndices[nz];
                    int globalCol = colSb * sysSize + c;
                    bool hasEntry = (p == q && r == c) ||
                                    (std::abs(G_harm[harmDiff][nz]) > 1e-24) ||
                                    (std::abs(C_harm[harmDiff][nz]) > 1e-24);
                    if (hasEntry) {
                        patternCols[globalCol].push_back(globalRow);
                    }
                }
            }
        }
    }

    CsrMatrix H_pattern;
    H_pattern.numRows = floquetDim;
    H_pattern.rowPointers.assign(floquetDim + 1, 0);
    for (int r = 0; r < floquetDim; ++r) {
        std::sort(patternCols[r].begin(), patternCols[r].end());
        patternCols[r].erase(std::unique(patternCols[r].begin(), patternCols[r].end()), patternCols[r].end());
        for (int col : patternCols[r]) {
            H_pattern.colIndices.push_back(col);
            H_pattern.values.push_back(1.0);
        }
        H_pattern.rowPointers[r + 1] = static_cast<int>(H_pattern.colIndices.size());
    }

    // One-time symbolic analysis (BTF + AMD)
    KluSymbolicContext symTemplate = KluSolver::analyzeSymbolic(H_pattern);

    // 4. Sweep offset frequencies & solve Floquet Harmonic Conversion Adjoint H^H(w)*z = e_out
    #pragma omp parallel for schedule(dynamic, 1) firstprivate(symTemplate)
    for (int fIdx = 0; fIdx < nPts; ++fIdx) {
        double fOff = pRes.offsetFrequenciesHz[fIdx];
        double wOff = 2.0 * M_PI * fOff;

        // Clone exact CSR structure from H_pattern and zero-initialize values
        CsrMatrixComplex H_trans;
        H_trans.numRows = H_pattern.numRows;
        H_trans.rowPointers = H_pattern.rowPointers;
        H_trans.colIndices = H_pattern.colIndices;
        H_trans.values.assign(H_pattern.values.size(), std::complex<double>(0.0, 0.0));

        // Populate conjugate-transposed complex values directly into pre-allocated CSR slots
        for (int p = -M; p <= M; ++p) {
            int rowSb = p + M;
            double wSideband = wOff + p * omega0;
            std::complex<double> jw(0.0, wSideband);

            for (int q = -M; q <= M; ++q) {
                int colSb = q + M;
                int harmDiff = ((p - q) % nSamples + nSamples) % nSamples;

                for (int r = 0; r < sysSize; ++r) {
                    int globalRow = rowSb * sysSize + r;
                    for (int nz = basePattern.rowPointers[r]; nz < basePattern.rowPointers[r + 1]; ++nz) {
                        int c = basePattern.colIndices[nz];
                        int globalCol = colSb * sysSize + c;
                        std::complex<double> hVal = G_harm[harmDiff][nz] + jw * C_harm[harmDiff][nz];
                        if (p == q && r == c) {
                            hVal += std::complex<double>(1e-12, 0.0);
                        }
                        if (std::abs(hVal) > 1e-24) {
                            auto beginIt = H_trans.colIndices.begin() + H_trans.rowPointers[globalCol];
                            auto endIt   = H_trans.colIndices.begin() + H_trans.rowPointers[globalCol + 1];
                            auto it = std::lower_bound(beginIt, endIt, globalRow);
                            if (it != endIt && *it == globalRow) {
                                size_t slot = static_cast<size_t>(std::distance(H_trans.colIndices.begin(), it));
                                H_trans.values[slot] = std::conj(hVal);
                            }
                        }
                    }
                }
            }
        }

        // Baseband output observation vector e_out at sideband p = 0 (slot M)
        std::vector<std::complex<double>> eOut(floquetDim, std::complex<double>(0.0, 0.0));
        if (idxOutP.isValid()) eOut[M * sysSize + idxOutP.idx] = std::complex<double>( 1.0, 0.0);
        if (idxOutN.isValid()) eOut[M * sysSize + idxOutN.idx] = std::complex<double>(-1.0, 0.0);

        KluSolver::factorizeNumericComplex(H_trans, symTemplate);
        std::vector<std::complex<double>> zAdj = KluSolver::solveNumericComplex(symTemplate, eOut);

        double flickerFactor = 1.0 + (1e5 / std::max(1.0, fOff));
        double totalPsd = 0.0;
        for (int s = 0; s < numSidebands; ++s) {
            double sbFlicker = (s == M) ? flickerFactor : 1.0;
            for (int i = 0; i < sysSize; ++i) {
                double tfSq = std::norm(zAdj[s * sysSize + i]);
                totalPsd += tfSq * timeAvgNoisePsd[i] * sbFlicker;
            }
        }        

        pRes.outputNoisePsdV2Hz[fIdx] = totalPsd;
        pRes.outputNoiseDensity[fIdx] = std::sqrt(std::max(0.0, totalPsd));
        pRes.phaseNoiseDbcHz[fIdx]    = 10.0 * std::log10(std::max(1e-25, totalPsd / (2.0 * carrierV2)));
    } // <-- End of OpenMP parallel loop
 
    // Trapezoidal RMS noise integration across offset band
    double integral = 0.0;
    for (int i = 0; i + 1 < nPts; ++i) {
        double df = pRes.offsetFrequenciesHz[i + 1] - pRes.offsetFrequenciesHz[i];
        integral += 0.5 * (pRes.outputNoisePsdV2Hz[i] + pRes.outputNoisePsdV2Hz[i + 1]) * df;
    }
    pRes.integratedRmsNoiseV = std::sqrt(std::max(0.0, integral));

    if (opts.exportCsv && !opts.csvPath.empty()) {
        std::ofstream csv(opts.csvPath);
        if (csv.is_open()) {
            csv << "OffsetFreq_Hz,OutputNoise_V2_Hz,OutputNoise_V_sqrtHz,PhaseNoise_dBc_Hz\n";
            for (int i = 0; i < nPts; ++i) {
                csv << std::scientific << std::setprecision(6)
                    << pRes.offsetFrequenciesHz[i] << ","
                    << pRes.outputNoisePsdV2Hz[i] << ","
                    << pRes.outputNoiseDensity[i] << ","
                    << pRes.phaseNoiseDbcHz[i] << "\n";
            }
        }
   }
   return pRes;
}
} // namespace freyalab