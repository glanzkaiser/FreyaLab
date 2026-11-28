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
        spec[0] = X_harm[0][idx]; // DC component (k = 0)
        for (int k = 1; k < numHarms && k < nFft / 2; ++k) {
            // Peak phasor X_k -> two-sided Hermitian spectrum: X_k / 2 at +k and conj(X_k) / 2 at N - k
            spec[k]        = 0.5 * X_harm[k][idx];
            spec[nFft - k] = 0.5 * std::conj(X_harm[k][idx]);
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
        R_out[0][idx] = timeCol[0] * invN; // DC
        for (int k = 1; k < numHarms && k < nFft / 2; ++k) {
            R_out[k][idx] = 2.0 * timeCol[k] * invN; // Single-sided peak phasor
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
    const int numHarms = res.numHarmonics + 1; // k = 0 .. K
    const double omega0 = 2.0 * M_PI * opts.fundamentalHz;

    // Choose power-of-2 FFT size >= 4*K + 2 to prevent polynomial aliasing
    int nFft = 8;
    while (nFft < 4 * res.numHarmonics + 2) {
        nFft <<= 1;
    }

    // 2. Assemble linear harmonic admittance matrices Y_lin(j*k*w0), excitation B_src[k],
    //    and block-diagonal KLU/LU preconditioners P_k = Y_lin(j*k*w0) + G_dc_jac
    std::vector<CsrMatrixComplex> Y_lin(numHarms);
    std::vector<CsrMatrixComplex> P_mat(numHarms);
    std::vector<std::vector<std::complex<double>>> B_src(numHarms, std::vector<std::complex<double>>(sysSize));
    std::vector<KluSymbolicContext> kluSyms(numHarms);

    const std::vector<double> zeroState(sysSize, 0.0);
    const double activeTempC = netlist.getTemperatureCelsius();

    for (int k = 0; k < numHarms; ++k) {
        double omega = k * omega0;
        Y_lin[k].initializeFromPattern(netlist.getGMatrix());
        P_mat[k].initializeFromPattern(netlist.getGMatrix());

        // Pure linear network stamp around zero state
        netlist.inspectComponents([&](Component& comp, MnaIndex) {
            comp.stampAC(Y_lin[k], B_src[k], omega, zeroState, activeTempC);
        });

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

    // Initialize harmonic solution vector X (DC from dcState, fundamental from P_1^-1 B_1)
    std::vector<std::vector<std::complex<double>>> X(
        numHarms, std::vector<std::complex<double>>(sysSize, std::complex<double>(0.0, 0.0)));
    for (int i = 0; i < sysSize; ++i) {
        X[0][i] = std::complex<double>(dcState[i], 0.0);
    }
    if (numHarms > 1) {
        X[1] = KluSolver::solveNumericComplex(kluSyms[1], B_src[1]);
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
    evaluateResidualAFT(X, Y_lin, B_src, nFft, R);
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
            evaluateResidualAFT(X_pert, Y_lin, B_src, nFft, R_pert);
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

            evaluateResidualAFT(X_trial, Y_lin, B_src, nFft, R_trial);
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
    evaluateResidualAFT(X, Y_lin, B_src, nFft, R, &res.timeWaveforms);
    res.spectrum = std::move(X);
    res.sampleTimes.resize(nFft);
    const double period = 1.0 / std::max(1.0, opts.fundamentalHz);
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
                csv << k << "," << std::scientific << std::setprecision(6) << (k * opts.fundamentalHz);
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

} // namespace freyalab
