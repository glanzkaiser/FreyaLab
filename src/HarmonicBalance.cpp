// HarmonicBalance.cpp
#include "freyalab/HarmonicBalance.h"
#include "freyalab/DCCircuit.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace freyalab {

HarmonicBalanceSolver::HarmonicBalanceSolver(Netlist& net) : netlist(net) {}

void HarmonicBalanceSolver::fftRadix2(std::vector<std::complex<double>>& data, bool inverse) {
    const size_t n = data.size();
    if (n <= 1) return;

    // In-place bit-reversal permutation
    size_t j = 0;
    for (size_t i = 1; i < n; ++i) {
        size_t bit = n >> 1;
        while (j & bit) {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if (i < j) {
            std::swap(data[i], data[j]);
        }
    }

    // Cooley-Tukey butterfly stages
    const double sign = inverse ? 1.0 : -1.0;
    for (size_t len = 2; len <= n; len <<= 1) {
        double ang = sign * 2.0 * M_PI / static_cast<double>(len);
        std::complex<double> wLen(std::cos(ang), std::sin(ang));
        for (size_t i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (size_t k = 0; k < len / 2; ++k) {
                std::complex<double> u = data[i + k];
                std::complex<double> v = data[i + k + len / 2] * w;
                data[i + k]           = u + v;
                data[i + k + len / 2] = u - v;
                w *= wLen;
            }
        }
    }

    if (inverse) {
        const double invN = 1.0 / static_cast<double>(n);
        for (auto& val : data) {
            val *= invN;
        }
    }
}

void HarmonicBalanceSolver::evaluateResidualAFT(
    const std::vector<std::vector<std::complex<double>>>& X_harm,
    const std::vector<int>& fftBinMap,
    const std::vector<CsrMatrixComplex>& Y_lin,
    const std::vector<std::vector<std::complex<double>>>& B_src,
    int nFft,
    std::vector<std::vector<std::complex<double>>>& R_out,
    std::vector<std::vector<double>>* outTimeWaveforms) const
{
    const int sysSize  = netlist.getTotalSystemSize();
    const int numHarms = static_cast<int>(X_harm.size());

    // 1. Inverse FFT: Transform each MNA state variable from frequency domain X_k to time samples x(t_m)
    std::vector<std::vector<double>> xTime(nFft, std::vector<double>(sysSize, 0.0));

    #pragma omp parallel for if(sysSize >= 32)
    for (int idx = 0; idx < sysSize; ++idx) {
        std::vector<std::complex<double>> spec(nFft, std::complex<double>(0.0, 0.0));
        for (int k = 0; k < numHarms; ++k) {
            int bin = fftBinMap[k];
            if (bin == 0) {
                spec[0] += X_harm[k][idx];
            } else if (bin > 0 && bin < nFft / 2) {
                // Peak phasor X_k -> two-sided Hermitian spectrum: X_k / 2 at +bin and conj(X_k) / 2 at N - bin
                spec[bin]        += 0.5 * X_harm[k][idx];
                spec[nFft - bin] += 0.5 * std::conj(X_harm[k][idx]);
            }
        }
        fftRadix2(spec, true);
        for (int m = 0; m < nFft; ++m) {
            xTime[m][idx] = spec[m].real();
        }
    }

    if (outTimeWaveforms) {
        *outTimeWaveforms = xTime;
    }

    // 2. Time-Domain Nonlinear Evaluation: compute nonlinear KCL current injection i_nl(x(t_m))
    //    Linearized contribution at DC (G_dc * x_dc) is subtracted to isolate purely nonlinear residual
    std::vector<std::vector<double>> nlTime(nFft, std::vector<double>(sysSize, 0.0));
    std::vector<double> zeroVec(sysSize, 0.0);

    #pragma omp parallel for schedule(static) if(nFft >= 16)
    for (int m = 0; m < nFft; ++m) {
        CsrMatrix G_inst;
        G_inst.initializeFromPattern(netlist.getGMatrix());
        std::vector<double> B_inst(sysSize, 0.0);

        MnaMatrixContext ctx{
            G_inst, B_inst, &xTime[m], &xTime[m], &xTime[m],
            0.0, 0.0, 0, MnaIndex{},
            netlist.getTemperatureCelsius(),
            netlist.getThermalVoltage()
        };

        // Evaluate instantaneous static stamp: G(x_m)*x_m - B_rhs(x_m) = F_total(x_m)
        netlist.inspectComponents([&ctx](Component& comp, MnaIndex extraIdx) {
            ctx.assignedExtraIdx = extraIdx;
            comp.stamp(ctx);
        });

        for (int r = 0; r < sysSize; ++r) {
            double gx = 0.0;
            for (int p = G_inst.rowPointers[r]; p < G_inst.rowPointers[r + 1]; ++p) {
                gx += G_inst.values[p] * xTime[m][G_inst.colIndices[p]];
            }
            // Subtract linear part Y_lin(0) * x_m so only nonlinear device residual remains
            std::complex<double> y0x(0.0, 0.0);
	    for (int p = Y_lin[0].rowPointers[r]; p < Y_lin[0].rowPointers[r + 1]; ++p) {
    		y0x += Y_lin[0].values[p] * xTime[m][Y_lin[0].colIndices[p]];
	    }
            nlTime[m][r] = (gx - B_inst[r]) - y0x.real();
        }
    }

    // 3. Forward FFT: Transform nonlinear residual back to harmonic domain and add Y_lin(j*k*w0)*X_k - B_k
    R_out.assign(numHarms, std::vector<std::complex<double>>(sysSize, std::complex<double>(0.0, 0.0)));

    #pragma omp parallel for if(sysSize >= 32)
    for (int idx = 0; idx < sysSize; ++idx) {
        std::vector<std::complex<double>> timeCol(nFft);
        for (int m = 0; m < nFft; ++m) {
            timeCol[m] = std::complex<double>(nlTime[m][idx], 0.0);
        }
        fftRadix2(timeCol, false);

        const double invN = 1.0 / static_cast<double>(nFft);
        for (int k = 0; k < numHarms; ++k) {
            int bin = fftBinMap[k];
            if (bin == 0) {
                R_out[k][idx] = timeCol[0] * invN; // DC
            } else if (bin > 0 && bin < nFft / 2) {
                R_out[k][idx] = 2.0 * timeCol[bin] * invN; // Single-sided peak phasor
            }
        }
    }


    for (int k = 0; k < numHarms; ++k) {
        for (int r = 0; r < sysSize; ++r) {
            std::complex<double> yx(0.0, 0.0);
            for (int p = Y_lin[k].rowPointers[r]; p < Y_lin[k].rowPointers[r + 1]; ++p) {
                yx += Y_lin[k].values[p] * X_harm[k][Y_lin[k].colIndices[p]];
            }
            R_out[k][r] += yx - B_src[k][r];
        }
    }
}

HarmonicBalanceResult HarmonicBalanceSolver::solve(const HarmonicBalanceOptions& opts) {
    HarmonicBalanceResult res;
    res.fundamentalHz = opts.fundamentalHz;
    res.numHarmonics  = std::max(1, opts.numHarmonics);

    netlist.buildSparsityPattern();
    const int sysSize = netlist.getTotalSystemSize();
    if (sysSize <= 0) return res;

    // 1. Seed Harmonic 0 (DC) from converged DC Operating Point
    try {
        DCCircuit dcSolver(netlist);
        dcSolver.solveMna();
    } catch (...) {}

    const std::vector<double>& dcState = netlist.getCurrentState();

    // Build frequency bin table (supports Single-Tone HB and Two-Tone Intermodulation f1, f2)
    const bool isTwoTone = (opts.secondToneHz > 0.0 && std::abs(opts.secondToneHz - opts.fundamentalHz) > 1.0);
    double basePeriodHz = opts.fundamentalHz;
    std::vector<int> fftBinMap;
    int maxBin = 1;
    int lineIdxF1 = 1;
    int lineIdxF2 = -1;

    if (!isTwoTone) {
        const int K = res.numHarmonics;
        fftBinMap.resize(K + 1);
        res.toneFrequenciesHz.resize(K + 1);
        for (int k = 0; k <= K; ++k) {
            fftBinMap[k] = k;
            res.toneFrequenciesHz[k] = k * opts.fundamentalHz;
        }
        maxBin = K;
    } else {
        // Commensurate beat grid: f1 = h1 * fBeat, f2 = h2 * fBeat
        double f1 = opts.fundamentalHz;
        double f2 = opts.secondToneHz;
        double df = std::abs(f2 - f1);
        // Choose integer bin ratio (caps max carrier harmonic bin at <= 64 for fast Radix-2 FFT)
        int h1 = std::max(1, static_cast<int>(std::llround(f1 / df)));
        int h2 = std::max(1, static_cast<int>(std::llround(f2 / df)));
        while (std::max(h1, h2) > 64 && h1 > 2 && h2 > 2) {
            h1 = std::max(1, h1 / 2);
            h2 = std::max(1, h2 / 2);
        }
        if (h1 == h2) {
            if (f2 > f1) h2 = h1 + 1;
            else         h1 = h2 + 1;
        }
        basePeriodHz = f1 / static_cast<double>(h1);

        // Diamond truncation: collect all unique non-negative bins |k1*h1 + k2*h2| for |k1|+|k2| <= K_IM
        const int kIm = std::max(2, opts.maxIntermodOrder);
        std::vector<int> uniqueBins = {0, h1, h2};
        for (int k1 = -kIm; k1 <= kIm; ++k1) {
            for (int k2 = -kIm; k2 <= kIm; ++k2) {
                if (std::abs(k1) + std::abs(k2) > kIm) continue;
                int bin = std::abs(k1 * h1 + k2 * h2);
                if (std::find(uniqueBins.begin(), uniqueBins.end(), bin) == uniqueBins.end()) {
                    uniqueBins.push_back(bin);
                }
            }
        }
        std::sort(uniqueBins.begin(), uniqueBins.end());
        fftBinMap = std::move(uniqueBins);
        res.numHarmonics = static_cast<int>(fftBinMap.size()) - 1;
        res.toneFrequenciesHz.resize(fftBinMap.size());
        for (size_t i = 0; i < fftBinMap.size(); ++i) {
            res.toneFrequenciesHz[i] = fftBinMap[i] * basePeriodHz;
            if (fftBinMap[i] == h1) lineIdxF1 = static_cast<int>(i);
            if (fftBinMap[i] == h2) lineIdxF2 = static_cast<int>(i);
        }
        maxBin = fftBinMap.back();
    }

    const int numHarms = static_cast<int>(fftBinMap.size());

    // Choose power-of-2 FFT size >= 4*maxBin + 2 to prevent polynomial aliasing
    int nFft = 8;
    while (nFft < 4 * maxBin + 2) {
        nFft <<= 1;
    }

    // 2. Assemble linear harmonic admittance matrices Y_lin(j*w_k), excitation B_src[k],
    //    and block-diagonal KLU/LU preconditioners P_k = Y_lin(j*w_k) + G_dc_jac
    std::vector<CsrMatrixComplex> Y_lin(numHarms);
    std::vector<CsrMatrixComplex> P_mat(numHarms);
    std::vector<std::vector<std::complex<double>>> B_src(numHarms, std::vector<std::complex<double>>(sysSize));
    std::vector<KluSymbolicContext> kluSyms(numHarms);

    const std::vector<double> zeroState(sysSize, 0.0);
    const double activeTempC = netlist.getTemperatureCelsius();

    for (int k = 0; k < numHarms; ++k) {
        double omega = 2.0 * M_PI * res.toneFrequenciesHz[k];
        Y_lin[k].initializeFromPattern(netlist.getGMatrix());
        P_mat[k].initializeFromPattern(netlist.getGMatrix());

        // Pure linear network stamp around zero state
        std::vector<std::complex<double>> rawB(sysSize);
        netlist.inspectComponents([&](Component& comp, MnaIndex) {
            comp.stampAC(Y_lin[k], rawB, omega, zeroState, activeTempC);
        });

        // In single-tone mode, excite line 1 (f0). In two-tone mode, route SIN sources by tone frequency!
        if (!isTwoTone) {
            if (k == 1) B_src[k] = std::move(rawB);
        } else if (k == lineIdxF1 || k == lineIdxF2) {
            double targetFreq = res.toneFrequenciesHz[k];
            netlist.inspectComponents([&](Component& comp, MnaIndex extraIdx) {
                if (auto* vs = dynamic_cast<VoltageSource*>(&comp)) {
                    const auto& sinP = vs->getSinParameters();
                    const bool hasSin = (sinP.va > 0.0 && sinP.freq > 0.0);
                    double srcFreq = hasSin ? sinP.freq     : opts.fundamentalHz;
                    double srcAmp  = hasSin ? sinP.va       : vs->getAcMagnitude();
                    double srcPhs  = hasSin ? sinP.phaseDeg : vs->getAcPhase();

                    if (srcAmp > 0.0 && std::abs(srcFreq - targetFreq) <= 0.05 * targetFreq) {
                        MnaIndex row = extraIdx.isValid() ? extraIdx : vs->getAssignedExtraIdx();
                        if (row.isValid()) {
                            double rad = srcPhs * (M_PI / 180.0);
                            addSafeRhs(B_src[k], row, std::polar(srcAmp, rad));
                        }
                    }
                } else if (auto* is = dynamic_cast<CurrentSource*>(&comp)) {
                    const auto& sinP = is->getSinParameters();
                    const bool hasSin = (sinP.va > 0.0 && sinP.freq > 0.0);
                    double srcFreq = hasSin ? sinP.freq     : opts.fundamentalHz;
                    double srcAmp  = hasSin ? sinP.va       : is->getAcMagnitude();
                    double srcPhs  = hasSin ? sinP.phaseDeg : is->getAcPhase();

                    if (srcAmp > 0.0 && std::abs(srcFreq - targetFreq) <= 0.05 * targetFreq) {
                        double rad = srcPhs * (M_PI / 180.0);
                        std::complex<double> phasor = std::polar(srcAmp, rad);
                        const auto& n = is->getNodes();
                        if (n.size() >= 2) {
                            addSafeRhs(B_src[k], MnaIndex::fromNetNode(n[0]), -phasor);
                            addSafeRhs(B_src[k], MnaIndex::fromNetNode(n[1]),  phasor);
                        }
                    }
                }
            });
        }

        // DC Jacobian-linearized preconditioner block around dcState
        std::vector<std::complex<double>> dummyB(sysSize);
        netlist.inspectComponents([&](Component& comp, MnaIndex) {
            comp.stampAC(P_mat[k], dummyB, omega, dcState, activeTempC);
        });

        for (int r = 0; r < sysSize; ++r) {
            P_mat[k].addValue(r, r, std::complex<double>(1e-12, 0.0));
        }

        kluSyms[k] = KluSolver::analyzeSymbolic(netlist.getGMatrix());
        KluSolver::factorizeNumericComplex(P_mat[k], kluSyms[k]);
    }

    auto applyPreconditioner = [&](const std::vector<std::vector<std::complex<double>>>& inVec,
                                   std::vector<std::vector<std::complex<double>>>& outVec) {
        outVec.resize(numHarms);
        #pragma omp parallel for if(numHarms >= 4 && sysSize >= 64)
        for (int k = 0; k < numHarms; ++k) {
            outVec[k] = KluSolver::solveNumericComplex(kluSyms[k], inVec[k]);
        }
    };

    // Initialize harmonic solution vector X (DC from dcState, fundamental tones from P_k^-1 B_k)
    std::vector<std::vector<std::complex<double>>> X(
        numHarms, std::vector<std::complex<double>>(sysSize, std::complex<double>(0.0, 0.0)));
    for (int i = 0; i < sysSize; ++i) {
        X[0][i] = std::complex<double>(dcState[i], 0.0);
    }
    if (lineIdxF1 >= 0 && lineIdxF1 < numHarms) {
        X[lineIdxF1] = KluSolver::solveNumericComplex(kluSyms[lineIdxF1], B_src[lineIdxF1]);
    }
    if (isTwoTone && lineIdxF2 >= 0 && lineIdxF2 < numHarms) {
        X[lineIdxF2] = KluSolver::solveNumericComplex(kluSyms[lineIdxF2], B_src[lineIdxF2]);
    }

    auto vecNorm = [&](const std::vector<std::vector<std::complex<double>>>& V) -> double {
        double sumSq = 0.0;
        for (int k = 0; k < numHarms; ++k) {
            for (int i = 0; i < sysSize; ++i) {
                sumSq += std::norm(V[k][i]);
            }
        }
        return std::sqrt(sumSq);
    };

    auto vecDot = [&](const std::vector<std::vector<std::complex<double>>>& A,
                      const std::vector<std::vector<std::complex<double>>>& B) -> std::complex<double> {
        std::complex<double> acc(0.0, 0.0);
        for (int k = 0; k < numHarms; ++k) {
            for (int i = 0; i < sysSize; ++i) {
                acc += std::conj(A[k][i]) * B[k][i];
            }
        }
        return acc;
    };

    // 3. Matrix-Free Newton-GMRES(m) Loop with Armijo Backtracking
    std::vector<std::vector<std::complex<double>>> R;
    evaluateResidualAFT(X, fftBinMap, Y_lin, B_src, nFft, R);
    double rNorm = vecNorm(R);

    for (int iter = 0; iter < opts.maxNewtonIters; ++iter) {
        res.newtonIterations = iter + 1;
        res.finalResidualNorm = rNorm;

        if (rNorm <= opts.absTol) {
            res.converged = true;
            break;
        }

        // Right-preconditioned GMRES(m) to solve J_HB(X) * dX = -R(X)
        std::vector<std::vector<std::complex<double>>> dX(
            numHarms, std::vector<std::complex<double>>(sysSize, std::complex<double>(0.0, 0.0)));

        std::vector<std::vector<std::complex<double>>> r0 = R;
        for (int k = 0; k < numHarms; ++k)
            for (int i = 0; i < sysSize; ++i)
                r0[k][i] = -r0[k][i];

        double beta = vecNorm(r0);
        if (beta < 1e-30) break;

        int mMax = std::min(opts.gmresRestart, opts.maxGmresIters);
        std::vector<std::vector<std::vector<std::complex<double>>>> V(mMax + 1);
        std::vector<std::vector<std::vector<std::complex<double>>>> Z(mMax);
        V[0] = r0;
        for (int k = 0; k < numHarms; ++k)
            for (int i = 0; i < sysSize; ++i)
                V[0][k][i] /= beta;

        std::vector<std::vector<std::complex<double>>> H(
            mMax + 1, std::vector<std::complex<double>>(mMax, std::complex<double>(0.0, 0.0)));
        std::vector<std::complex<double>> cs(mMax), sn(mMax), g(mMax + 1, std::complex<double>(0.0, 0.0));
        g[0] = std::complex<double>(beta, 0.0);

        int mUsed = 0;
        for (int j = 0; j < mMax; ++j) {
            mUsed = j + 1;
            applyPreconditioner(V[j], Z[j]);

            // Matrix-free directional Jacobian-vector product J(X)*Z[j]
            double zNorm = vecNorm(Z[j]);
            double eps = (zNorm > 1e-20) ? (1e-7 * std::max(1.0, vecNorm(X)) / zNorm) : 1e-7;

            std::vector<std::vector<std::complex<double>>> X_pert = X;
            for (int k = 0; k < numHarms; ++k)
                for (int i = 0; i < sysSize; ++i)
                    X_pert[k][i] += eps * Z[j][k][i];

            std::vector<std::vector<std::complex<double>>> R_pert, w;
            evaluateResidualAFT(X_pert, fftBinMap, Y_lin, B_src, nFft, R_pert);
            w.assign(numHarms, std::vector<std::complex<double>>(sysSize));
            for (int k = 0; k < numHarms; ++k)
                for (int i = 0; i < sysSize; ++i)
                    w[k][i] = (R_pert[k][i] - R[k][i]) / eps;

            // Modified Gram-Schmidt orthogonalization
            for (int i = 0; i <= j; ++i) {
                H[i][j] = vecDot(V[i], w);
                for (int k = 0; k < numHarms; ++k)
                    for (int idx = 0; idx < sysSize; ++idx)
                        w[k][idx] -= H[i][j] * V[i][k][idx];
            }
            double wNorm = vecNorm(w);
            H[j + 1][j] = std::complex<double>(wNorm, 0.0);

            if (wNorm > 1e-24) {
                V[j + 1] = w;
                for (int k = 0; k < numHarms; ++k)
                    for (int idx = 0; idx < sysSize; ++idx)
                        V[j + 1][k][idx] /= wNorm;
            }

            // Apply Givens rotations
            for (int i = 0; i < j; ++i) {
                std::complex<double> temp = std::conj(cs[i]) * H[i][j] + std::conj(sn[i]) * H[i + 1][j];
                H[i + 1][j] = -sn[i] * H[i][j] + cs[i] * H[i + 1][j];
                H[i][j] = temp;
            }
            double denom = std::hypot(std::abs(H[j][j]), std::abs(H[j + 1][j]));
            if (denom < 1e-24) denom = 1e-24;
            cs[j] = H[j][j] / denom;
            sn[j] = H[j + 1][j] / denom;
            H[j][j] = std::conj(cs[j]) * H[j][j] + std::conj(sn[j]) * H[j + 1][j];
            H[j + 1][j] = std::complex<double>(0.0, 0.0);

            g[j + 1] = -sn[j] * g[j];
            g[j]     = std::conj(cs[j]) * g[j];

            if (std::abs(g[j + 1]) <= opts.gmresTol * beta) {
                break;
            }
        }

        // Back-substitute upper triangular Hessenberg H * y = g
        std::vector<std::complex<double>> y(mUsed, std::complex<double>(0.0, 0.0));
        for (int i = mUsed - 1; i >= 0; --i) {
            std::complex<double> sum = g[i];
            for (int j = i + 1; j < mUsed; ++j) {
                sum -= H[i][j] * y[j];
            }
            y[i] = (std::abs(H[i][i]) > 1e-24) ? (sum / H[i][i]) : std::complex<double>(0.0, 0.0);
        }
        for (int j = 0; j < mUsed; ++j) {
            for (int k = 0; k < numHarms; ++k)
                for (int idx = 0; idx < sysSize; ++idx)
                    dX[k][idx] += y[j] * Z[j][k][idx];
        }

        // Armijo backtracking line search
        double stepLambda = 1.0;
        std::vector<std::vector<std::complex<double>>> X_trial, R_trial;
        double rTrialNorm = rNorm;

        for (int ls = 0; ls < 8; ++ls) {
            X_trial = X;
            for (int k = 0; k < numHarms; ++k)
                for (int idx = 0; idx < sysSize; ++idx)
                    X_trial[k][idx] += stepLambda * dX[k][idx];

            evaluateResidualAFT(X_trial, fftBinMap, Y_lin, B_src, nFft, R_trial);
            rTrialNorm = vecNorm(R_trial);
            if (rTrialNorm < rNorm || stepLambda <= 0.0625) break;
            stepLambda *= 0.5;
        }

        X = std::move(X_trial);
        R = std::move(R_trial);
        rNorm = rTrialNorm;

        double dxNorm = vecNorm(dX) * stepLambda;
        if (dxNorm <= opts.absTol + opts.relTol * vecNorm(X) && rNorm <= opts.absTol * 100.0) {
            res.converged = true;
            res.finalResidualNorm = rNorm;
            break;
        }
    }

    // 4. Final AFT pass to extract one-period time waveforms & export CSV spectrum
    evaluateResidualAFT(X, fftBinMap, Y_lin, B_src, nFft, R, &res.timeWaveforms);
    res.spectrum = std::move(X);
    res.sampleTimes.resize(nFft);
    const double period = 1.0 / std::max(1.0, basePeriodHz);
    for (int m = 0; m < nFft; ++m) {
        res.sampleTimes[m] = (period * m) / static_cast<double>(nFft);
    }

    if (opts.exportCsv && !opts.csvPath.empty()) {
        std::ofstream csv(opts.csvPath);
        if (csv.is_open()) {
            csv << "Harmonic,Frequency_Hz";
            int nNodes = netlist.getNumNodes();
            for (int nid = 1; nid <= nNodes; ++nid) {
                std::string nName = netlist.getNodeName(NetNode{nid});
                csv << ",Mag_V(" << nName << "),PhaseDeg_V(" << nName << ")";
            }
            csv << "\n";
            for (int k = 0; k < numHarms; ++k) {
                csv << k << "," << std::scientific << std::setprecision(6) << res.toneFrequenciesHz[k];
                for (int nid = 1; nid <= nNodes; ++nid) {
                    MnaIndex mIdx = MnaIndex::fromNetNode(NetNode{nid});
                    std::complex<double> vk = mIdx.isValid() ? res.spectrum[k][mIdx.idx] : std::complex<double>(0.0, 0.0);
                    csv << "," << std::abs(vk) << "," << (std::arg(vk) * 180.0 / M_PI);
                }
                csv << "\n";
            }
        }
    }

    return res;
}
IntermodulationMetrics HarmonicBalanceResult::computeIntermodMetrics(NetNode outNode, double zLoadOhm) const {
    IntermodulationMetrics m;
    MnaIndex idx = MnaIndex::fromNetNode(outNode);
    if (!idx.isValid() || spectrum.empty() || toneFrequenciesHz.size() != spectrum.size()) {
        return m;
    }

    auto findTonePowerDbm = [&](double targetHz) -> double {
        if (targetHz <= 0.0) return -300.0;
        int bestLine = -1;
        double bestErr = 1e99;
        for (size_t k = 0; k < toneFrequenciesHz.size(); ++k) {
            double err = std::abs(toneFrequenciesHz[k] - targetHz);
            if (err < bestErr) {
                bestErr = err;
                bestLine = static_cast<int>(k);
            }
        }
        if (bestLine < 0 || bestErr > 0.02 * targetHz) return -300.0;
        double vPeak = std::abs(spectrum[bestLine][idx.idx]);
        double pWatts = (vPeak * vPeak) / (2.0 * std::max(1e-3, zLoadOhm));
        return (pWatts > 1e-30) ? (10.0 * std::log10(pWatts * 1000.0)) : -300.0;
    };

    // Identify f1 and f2 from the two strongest non-DC spectral lines
    std::vector<std::pair<double, double>> tones; // (powerDbm, freqHz)
    for (size_t k = 1; k < toneFrequenciesHz.size(); ++k) {
        double vPeak = std::abs(spectrum[k][idx.idx]);
        double pWatts = (vPeak * vPeak) / (2.0 * std::max(1e-3, zLoadOhm));
        double pDbm = (pWatts > 1e-30) ? (10.0 * std::log10(pWatts * 1000.0)) : -300.0;
        tones.emplace_back(pDbm, toneFrequenciesHz[k]);
    }
    std::sort(tones.begin(), tones.end(), [](const auto& a, const auto& b) { return a.first > b.first; });

    if (tones.size() >= 2) {
        m.f1Hz = std::min(tones[0].second, tones[1].second);
        m.f2Hz = std::max(tones[0].second, tones[1].second);
        m.fIm3LowHz  = std::abs(2.0 * m.f1Hz - m.f2Hz);
        m.fIm3HighHz = 2.0 * m.f2Hz - m.f1Hz;

        m.pFund1Dbm   = findTonePowerDbm(m.f1Hz);
        m.pFund2Dbm   = findTonePowerDbm(m.f2Hz);
        m.pIm3LowDbm  = findTonePowerDbm(m.fIm3LowHz);
        m.pIm3HighDbm = findTonePowerDbm(m.fIm3HighHz);

        double pFundAvg = 0.5 * (m.pFund1Dbm + m.pFund2Dbm);
        double pIm3Max  = std::max(m.pIm3LowDbm, m.pIm3HighDbm);
        if (pIm3Max > -290.0) {
            m.oip3Dbm = pFundAvg + 0.5 * (pFundAvg - pIm3Max);
        }
    }
    return m;
}

} // namespace freyalab
