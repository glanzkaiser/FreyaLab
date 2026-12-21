// IterativeLinearSolvers.cpp
#include "freyalab/IterativeLinearSolvers.h"
#include <algorithm>
#include <cmath>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

// ============================================================================
// REAL ILU(0) FACTORIZATION & TRIANGULAR SOLVE (ZERO FILL-IN IN-PLACE CSR)
// ============================================================================
struct Ilu0RealFactor {
    int n = 0;
    std::vector<int> rowPointers;
    std::vector<int> colIndices;
    std::vector<int> diagPtr;
    std::vector<double> luVals;
    std::vector<int> fwdLevelPtr;
    std::vector<int> fwdOrder;
    std::vector<int> bwdLevelPtr;
    std::vector<int> bwdOrder;
};

Ilu0RealFactor buildIlu0Real(const CsrMatrix& A) {
    Ilu0RealFactor f;
    f.n = A.numRows;
    f.rowPointers = A.rowPointers;
    f.colIndices = A.colIndices;
    f.luVals = A.values;
    f.diagPtr.assign(f.n, -1);

    // Parallel row sorting & diagonal pointer lookup
#pragma omp parallel if(f.n >= 4096)
    {
        std::vector<int> perm;
        std::vector<int> tmpCols;
        std::vector<double> tmpVals;

#pragma omp for schedule(static)
        for (int i = 0; i < f.n; ++i) {
            int start = f.rowPointers[i];
            int end = f.rowPointers[i + 1];
            int len = end - start;

            bool alreadySorted = true;
            for (int p = start; p + 1 < end; ++p) {
                if (f.colIndices[p] > f.colIndices[p + 1]) {
                    alreadySorted = false;
                    break;
                }
            }

            if (!alreadySorted && len > 1) {
                perm.resize(len);
                for (int k = 0; k < len; ++k) perm[k] = k;
                std::sort(perm.begin(), perm.end(), [&](int a, int b) {
                    return f.colIndices[start + a] < f.colIndices[start + b];
                });
                tmpCols.resize(len);
                tmpVals.resize(len);
                for (int k = 0; k < len; ++k) {
                    tmpCols[k] = f.colIndices[start + perm[k]];
                    tmpVals[k] = f.luVals[start + perm[k]];
                }
                for (int k = 0; k < len; ++k) {
                    f.colIndices[start + k] = tmpCols[k];
                    f.luVals[start + k] = tmpVals[k];
                }
            }

            for (int p = start; p < end; ++p) {
                if (f.colIndices[p] == i) {
                    f.diagPtr[i] = p;
                    break;
                }
            }
        }
    }

    // Standard IKJ zero-fill-in incomplete LU factorization
    std::vector<int> colLookup(f.n, -1);
    for (int i = 0; i < f.n; ++i) {
        int rowStart = f.rowPointers[i];
        int rowEnd = f.rowPointers[i + 1];
        for (int p = rowStart; p < rowEnd; ++p) {
            colLookup[f.colIndices[p]] = p;
        }

        int dIdx = f.diagPtr[i];
        for (int p = rowStart; p < rowEnd; ++p) {
            int k = f.colIndices[p];
            if (k >= i) break;

            int diagK = f.diagPtr[k];
            if (diagK < 0) continue;
            double ukk = f.luVals[diagK];
            if (std::abs(ukk) < 1e-30) ukk = (ukk >= 0.0) ? 1e-30 : -1e-30;

            double lik = f.luVals[p] / ukk;
            f.luVals[p] = lik;

            for (int q = diagK + 1; q < f.rowPointers[k + 1]; ++q) {
                int j = f.colIndices[q];
                int ijPos = colLookup[j];
                if (ijPos >= 0) {
                    f.luVals[ijPos] -= lik * f.luVals[q];
                }
            }
        }

        if (dIdx >= 0 && std::abs(f.luVals[dIdx]) < 1e-30) {
            f.luVals[dIdx] = 1e-18;
        }

        for (int p = rowStart; p < rowEnd; ++p) {
            colLookup[f.colIndices[p]] = -1;
        }
    }

    // Build wavefront levels for parallel forward triangular solve (L)
    std::vector<int> fwdLevel(f.n, 0);
    int maxFwdLvl = 0;
    for (int i = 0; i < f.n; ++i) {
        int lvl = 0;
        const int end = (f.diagPtr[i] >= 0) ? f.diagPtr[i] : f.rowPointers[i + 1];
        for (int p = f.rowPointers[i]; p < end; ++p) {
            lvl = std::max(lvl, fwdLevel[f.colIndices[p]] + 1);
        }
        fwdLevel[i] = lvl;
        if (lvl > maxFwdLvl) maxFwdLvl = lvl;
    }
    f.fwdLevelPtr.assign(maxFwdLvl + 2, 0);
    for (int i = 0; i < f.n; ++i) f.fwdLevelPtr[fwdLevel[i] + 1]++;
    for (int l = 0; l <= maxFwdLvl; ++l) f.fwdLevelPtr[l + 1] += f.fwdLevelPtr[l];
    f.fwdOrder.resize(f.n);
    std::vector<int> cursor = f.fwdLevelPtr;
    for (int i = 0; i < f.n; ++i) f.fwdOrder[cursor[fwdLevel[i]]++] = i;

    // Build wavefront levels for parallel backward triangular solve (U)
    std::vector<int> bwdLevel(f.n, 0);
    int maxBwdLvl = 0;
    for (int i = f.n - 1; i >= 0; --i) {
        int lvl = 0;
        const int dIdx = f.diagPtr[i];
        if (dIdx >= 0) {
            for (int p = dIdx + 1; p < f.rowPointers[i + 1]; ++p) {
                lvl = std::max(lvl, bwdLevel[f.colIndices[p]] + 1);
            }
        }
        bwdLevel[i] = lvl;
        if (lvl > maxBwdLvl) maxBwdLvl = lvl;
    }
    f.bwdLevelPtr.assign(maxBwdLvl + 2, 0);
    for (int i = 0; i < f.n; ++i) f.bwdLevelPtr[bwdLevel[i] + 1]++;
    for (int l = 0; l <= maxBwdLvl; ++l) f.bwdLevelPtr[l + 1] += f.bwdLevelPtr[l];
    f.bwdOrder.resize(f.n);
    cursor = f.bwdLevelPtr;
    for (int i = f.n - 1; i >= 0; --i) f.bwdOrder[cursor[bwdLevel[i]]++] = i;

    return f;
}

void applyIlu0Real(const Ilu0RealFactor& f, const std::vector<double>& r, std::vector<double>& z) {
    const int n = f.n;
    z.resize(n);

    const int* __restrict__ rp = f.rowPointers.data();
    const int* __restrict__ ci = f.colIndices.data();
    const int* __restrict__ dp = f.diagPtr.data();
    const double* __restrict__ lu = f.luVals.data();
    const double* __restrict__ rpVec = r.data();
    double* __restrict__ zp = z.data();

    const int numFwdLevels = static_cast<int>(f.fwdLevelPtr.size()) - 1;
    const int numBwdLevels = static_cast<int>(f.bwdLevelPtr.size()) - 1;

    // Guard against OpenMP barrier thrashing when thin 3D grids produce narrow wavefront levels
    const int avgLevelWidth = (numFwdLevels > 0) ? (n / numFwdLevels) : 0;
    const bool useParallelWavefront = (n >= 32768 && avgLevelWidth >= 1024);

#pragma omp parallel if(useParallelWavefront)
    {
        // Parallel Forward substitution: L * y = r
        for (int l = 0; l < numFwdLevels; ++l) {
            const int startIdx = f.fwdLevelPtr[l];
            const int endIdx = f.fwdLevelPtr[l + 1];
#pragma omp for schedule(static)
            for (int idx = startIdx; idx < endIdx; ++idx) {
                const int i = f.fwdOrder[idx];
                double sum = rpVec[i];
                const int end = (dp[i] >= 0) ? dp[i] : rp[i + 1];
                for (int p = rp[i]; p < end; ++p) {
                    sum -= lu[p] * zp[ci[p]];
                }
                zp[i] = sum;
            }
        }

        // Parallel Backward substitution: U * z = y
        for (int l = 0; l < numBwdLevels; ++l) {
            const int startIdx = f.bwdLevelPtr[l];
            const int endIdx = f.bwdLevelPtr[l + 1];
#pragma omp for schedule(static)
            for (int idx = startIdx; idx < endIdx; ++idx) {
                const int i = f.bwdOrder[idx];
                double sum = zp[i];
                const int dIdx = dp[i];
                if (dIdx >= 0) {
                    const int rowEnd = rp[i + 1];
                    for (int p = dIdx + 1; p < rowEnd; ++p) {
                        sum -= lu[p] * zp[ci[p]];
                    }
                    const double uii = lu[dIdx];
                    zp[i] = (std::abs(uii) > 1e-30) ? (sum / uii) : sum;
                }
            }
        }
    }
}


void spmvRealOmp(const CsrMatrix& A, const std::vector<double>& x, std::vector<double>& y) {
    const int n = A.numRows;
    y.resize(n);

    const int* __restrict__ rp = A.rowPointers.data();
    const int* __restrict__ ci = A.colIndices.data();
    const double* __restrict__ val = A.values.data();
    const double* __restrict__ xp = x.data();
    double* __restrict__ yp = y.data();

#pragma omp parallel for schedule(static) if(n >= 4096)
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        const int start = rp[i];
        const int end = rp[i + 1];
        for (int p = start; p < end; ++p) {
            sum += val[p] * xp[ci[p]];
        }
        yp[i] = sum;
    }
}

double dotRealOmp(const std::vector<double>& a, const std::vector<double>& b) {
    const int n = static_cast<int>(a.size());
    const double* __restrict__ ap = a.data();
    const double* __restrict__ bp = b.data();
    double sum = 0.0;

#pragma omp parallel for simd reduction(+ : sum) schedule(static) if(n >= 4096)
    for (int i = 0; i < n; ++i) {
        sum += ap[i] * bp[i];
    }
    return sum;
}


// ============================================================================
// COMPLEX ILU(0) FACTORIZATION & TRIANGULAR SOLVE (3D VECTOR MAXWELL FEM)
// ============================================================================
struct Ilu0ComplexFactor {
    int n = 0;
    std::vector<int> rowPointers;
    std::vector<int> colIndices;
    std::vector<int> diagPtr;
    std::vector<std::complex<double>> luVals;
};

Ilu0ComplexFactor buildIlu0Complex(const CsrMatrixComplex& A) {
    Ilu0ComplexFactor f;
    f.n = A.numRows;
    f.rowPointers = A.rowPointers;
    f.colIndices = A.colIndices;
    f.luVals = A.values;
    f.diagPtr.assign(f.n, -1);

    std::vector<int> perm;
    std::vector<int> tmpCols;
    std::vector<std::complex<double>> tmpVals;
    for (int i = 0; i < f.n; ++i) {
        int start = f.rowPointers[i];
        int end = f.rowPointers[i + 1];
        int len = end - start;

        bool alreadySorted = true;
        for (int p = start; p + 1 < end; ++p) {
            if (f.colIndices[p] > f.colIndices[p + 1]) {
                alreadySorted = false;
                break;
            }
        }

        if (!alreadySorted && len > 1) {
            perm.resize(len);
            for (int k = 0; k < len; ++k) perm[k] = k;
            std::sort(perm.begin(), perm.end(), [&](int a, int b) {
                return f.colIndices[start + a] < f.colIndices[start + b];
            });
            tmpCols.resize(len);
            tmpVals.resize(len);
            for (int k = 0; k < len; ++k) {
                tmpCols[k] = f.colIndices[start + perm[k]];
                tmpVals[k] = f.luVals[start + perm[k]];
            }
            for (int k = 0; k < len; ++k) {
                f.colIndices[start + k] = tmpCols[k];
                f.luVals[start + k] = tmpVals[k];
            }
        }

        for (int p = start; p < end; ++p) {
            if (f.colIndices[p] == i) {
                f.diagPtr[i] = p;
                break;
            }
        }
    }

    std::vector<int> colLookup(f.n, -1);
    for (int i = 0; i < f.n; ++i) {
        int rowStart = f.rowPointers[i];
        int rowEnd = f.rowPointers[i + 1];
        for (int p = rowStart; p < rowEnd; ++p) {
            colLookup[f.colIndices[p]] = p;
        }

        int dIdx = f.diagPtr[i];
        for (int p = rowStart; p < rowEnd; ++p) {
            int k = f.colIndices[p];
            if (k >= i) break;

            int diagK = f.diagPtr[k];
            if (diagK < 0) continue;
            std::complex<double> ukk = f.luVals[diagK];
            if (std::abs(ukk) < 1e-30) ukk = std::complex<double>(1e-18, 0.0);

            std::complex<double> lik = f.luVals[p] / ukk;
            f.luVals[p] = lik;

            for (int q = diagK + 1; q < f.rowPointers[k + 1]; ++q) {
                int j = f.colIndices[q];
                int ijPos = colLookup[j];
                if (ijPos >= 0) {
                    f.luVals[ijPos] -= lik * f.luVals[q];
                }
            }
        }

        if (dIdx >= 0 && std::abs(f.luVals[dIdx]) < 1e-30) {
            f.luVals[dIdx] = std::complex<double>(1e-18, 0.0);
        }

        for (int p = rowStart; p < rowEnd; ++p) {
            colLookup[f.colIndices[p]] = -1;
        }
    }

    return f;
}

void applyIlu0Complex(const Ilu0ComplexFactor& f,
                      const std::vector<std::complex<double>>& r,
                      std::vector<std::complex<double>>& z)
{
    const int n = f.n;
    z.resize(n);

    const int* __restrict__ rp = f.rowPointers.data();
    const int* __restrict__ ci = f.colIndices.data();
    const int* __restrict__ dp = f.diagPtr.data();
    const std::complex<double>* __restrict__ lu = f.luVals.data();
    const std::complex<double>* __restrict__ rpVec = r.data();
    std::complex<double>* __restrict__ zp = z.data();

    // Forward substitution: L * y = r (unit diagonal)
    for (int i = 0; i < n; ++i) {
        std::complex<double> sum = rpVec[i];
        const int end = (dp[i] >= 0) ? dp[i] : rp[i + 1];
        for (int p = rp[i]; p < end; ++p) {
            sum -= lu[p] * zp[ci[p]];
        }
        zp[i] = sum;
    }

    // Backward substitution: U * z = y
    for (int i = n - 1; i >= 0; --i) {
        std::complex<double> sum = zp[i];
        const int dIdx = dp[i];
        if (dIdx >= 0) {
            const int rowEnd = rp[i + 1];
            for (int p = dIdx + 1; p < rowEnd; ++p) {
                sum -= lu[p] * zp[ci[p]];
            }
            const std::complex<double> uii = lu[dIdx];
            zp[i] = (std::abs(uii) > 1e-30) ? (sum / uii) : sum;
        }
    }
}

void spmvComplexOmp(const CsrMatrixComplex& A,
                      const std::vector<std::complex<double>>& x,
                      std::vector<std::complex<double>>& y)
{
    const int n = A.numRows;
    y.resize(n);

    const int* __restrict__ rp = A.rowPointers.data();
    const int* __restrict__ ci = A.colIndices.data();
    const std::complex<double>* __restrict__ val = A.values.data();
    const std::complex<double>* __restrict__ xp = x.data();
    std::complex<double>* __restrict__ yp = y.data();

#pragma omp parallel for schedule(static) if(n >= 4096)
    for (int i = 0; i < n; ++i) {
        std::complex<double> sum(0.0, 0.0);
        const int start = rp[i];
        const int end = rp[i + 1];
        for (int p = start; p < end; ++p) {
            sum += val[p] * xp[ci[p]];
        }
        yp[i] = sum;
    }
}

// Hermitian inner product: sum(conj(a[i]) * b[i])
std::complex<double> dotHermitianOmp(const std::vector<std::complex<double>>& a,
                                     const std::vector<std::complex<double>>& b)
{
    const int n = static_cast<int>(a.size());
    const std::complex<double>* __restrict__ ap = a.data();
    const std::complex<double>* __restrict__ bp = b.data();
    double sumRe = 0.0, sumIm = 0.0;

#pragma omp parallel for simd reduction(+ : sumRe, sumIm) schedule(static) if(n >= 4096)
    for (int i = 0; i < n; ++i) {
        const std::complex<double> prod = std::conj(ap[i]) * bp[i];
        sumRe += prod.real();
        sumIm += prod.imag();
    }
    return { sumRe, sumIm };
}

} // namespace

// ============================================================================
// RIGHT-PRECONDITIONED ILU(0)-BiCGSTAB (REAL)
// ============================================================================
IterativeSolveStats IterativeLinearSolvers::solveBiCgStabIlu0(
    const CsrMatrix& A,
    const std::vector<double>& b,
    std::vector<double>& x,
    int maxIters,
    double relTol)
{
    IterativeSolveStats stats;
    const int n = A.numRows;
    if (n <= 0 || static_cast<int>(b.size()) != n) return stats;

    if (static_cast<int>(x.size()) != n) {
        x.assign(n, 0.0);
    }

    const double bNorm = std::sqrt(dotRealOmp(b, b));
    if (bNorm < 1e-30) {
        std::fill(x.begin(), x.end(), 0.0);
        stats.converged = true;
        return stats;
    }

    Ilu0RealFactor precond = buildIlu0Real(A);

    std::vector<double> r(n), rHat(n), p(n, 0.0), v(n, 0.0), s(n), t(n), y(n), z(n);
    spmvRealOmp(A, x, v);

    double* __restrict__ xp = x.data();
    const double* __restrict__ bp = b.data();
    double* __restrict__ rp = r.data();
    double* __restrict__ rHatP = rHat.data();
    double* __restrict__ pp = p.data();
    const double* __restrict__ vp = v.data();
    double* __restrict__ sp = s.data();
    const double* __restrict__ tp = t.data();
    const double* __restrict__ yp = y.data();
    const double* __restrict__ zp = z.data();

#pragma omp parallel for simd schedule(static) if(n >= 4096)
    for (int i = 0; i < n; ++i) {
        rp[i] = bp[i] - vp[i];
        rHatP[i] = rp[i];
    }

    double rNorm = std::sqrt(dotRealOmp(r, r));
    stats.relativeResidual = rNorm / bNorm;
    if (stats.relativeResidual <= relTol) {
        stats.converged = true;
        return stats;
    }

    double rhoPrev = 1.0, alpha = 1.0, omega = 1.0;

    for (int iter = 1; iter <= maxIters; ++iter) {
        const double rho = dotRealOmp(rHat, r);
        if (std::abs(rho) < 1e-30) break;
        const double beta = (rho / rhoPrev) * (alpha / omega);

#pragma omp parallel for simd schedule(static) if(n >= 4096)
        for (int i = 0; i < n; ++i) {
            pp[i] = rp[i] + beta * (pp[i] - omega * vp[i]);
        }

        applyIlu0Real(precond, p, y);
        spmvRealOmp(A, y, v);

        const double rHatDotV = dotRealOmp(rHat, v);
        if (std::abs(rHatDotV) < 1e-30) break;
        alpha = rho / rHatDotV;

#pragma omp parallel for simd schedule(static) if(n >= 4096)
        for (int i = 0; i < n; ++i) {
            sp[i] = rp[i] - alpha * vp[i];
        }

        const double sNorm = std::sqrt(dotRealOmp(s, s));
        if ((sNorm / bNorm) <= relTol) {
#pragma omp parallel for simd schedule(static) if(n >= 4096)
            for (int i = 0; i < n; ++i) {
                xp[i] += alpha * yp[i];
            }
            stats.converged = true;
            stats.iterations = iter;
            stats.relativeResidual = sNorm / bNorm;
            return stats;
        }

        applyIlu0Real(precond, s, z);
        spmvRealOmp(A, z, t);

        const double tDotT = dotRealOmp(t, t);
        if (tDotT < 1e-30) break;
        omega = dotRealOmp(t, s) / tDotT;

#pragma omp parallel for simd schedule(static) if(n >= 4096)
        for (int i = 0; i < n; ++i) {
            xp[i] += alpha * yp[i] + omega * zp[i];
            rp[i]  = sp[i] - omega * tp[i];
        }

        rNorm = std::sqrt(dotRealOmp(r, r));
        if (std::isnan(rNorm) || std::isinf(rNorm)) break;

        stats.iterations = iter;
        stats.relativeResidual = rNorm / bNorm;

        if (stats.relativeResidual <= relTol) {
            stats.converged = true;
            return stats;
        }
        if (std::abs(omega) < 1e-30) break;
        rhoPrev = rho;
    }

    return stats;
}

// ============================================================================
// RIGHT-PRECONDITIONED ILU(0)-BiCGSTAB (COMPLEX)
// ============================================================================
IterativeSolveStats IterativeLinearSolvers::solveBiCgStabIlu0Complex(
    const CsrMatrixComplex& A,
    const std::vector<std::complex<double>>& b,
    std::vector<std::complex<double>>& x,
    int maxIters,
    double relTol)
{
    IterativeSolveStats stats;
    const int n = A.numRows;
    if (n <= 0 || static_cast<int>(b.size()) != n) return stats;

    if (static_cast<int>(x.size()) != n) {
        x.assign(n, std::complex<double>(0.0, 0.0));
    }

    const double bNorm = std::sqrt(std::max(0.0, dotHermitianOmp(b, b).real()));
    if (!std::isfinite(bNorm)) return stats;
    if (bNorm < 1e-30) {
        std::fill(x.begin(), x.end(), std::complex<double>(0.0, 0.0));
        stats.converged = true;
        return stats;
    }

    Ilu0ComplexFactor precond = buildIlu0Complex(A);

    std::vector<std::complex<double>> r(n), rHat(n), p(n, {0.0, 0.0}), v(n, {0.0, 0.0}), s(n), t(n), y(n), z(n);
    spmvComplexOmp(A, x, v);

    std::complex<double>* __restrict__ xp = x.data();
    const std::complex<double>* __restrict__ bp = b.data();
    std::complex<double>* __restrict__ rp = r.data();
    std::complex<double>* __restrict__ rHatP = rHat.data();
    std::complex<double>* __restrict__ pp = p.data();
    const std::complex<double>* __restrict__ vp = v.data();
    std::complex<double>* __restrict__ sp = s.data();
    const std::complex<double>* __restrict__ tp = t.data();
    const std::complex<double>* __restrict__ yp = y.data();
    const std::complex<double>* __restrict__ zp = z.data();

#pragma omp parallel for schedule(static) if(n >= 4096)
    for (int i = 0; i < n; ++i) {
        rp[i] = bp[i] - vp[i];
        rHatP[i] = rp[i];
    }

    double rNorm = std::sqrt(std::max(0.0, dotHermitianOmp(r, r).real()));
    if (!std::isfinite(rNorm)) return stats;
    stats.relativeResidual = rNorm / bNorm;
    if (stats.relativeResidual <= relTol) {
        stats.converged = true;
        return stats;
    }

    std::complex<double> rhoPrev(1.0, 0.0), alpha(1.0, 0.0), omega(1.0, 0.0);

    for (int iter = 1; iter <= maxIters; ++iter) {
        const std::complex<double> rho = dotHermitianOmp(rHat, r);
        if (!std::isfinite(rho.real()) || !std::isfinite(rho.imag()) || std::abs(rho) < 1e-30) break;

        const std::complex<double> beta = (rho / rhoPrev) * (alpha / omega);
#pragma omp parallel for schedule(static) if(n >= 4096)
        for (int i = 0; i < n; ++i) {
            pp[i] = rp[i] + beta * (pp[i] - omega * vp[i]);
        }

        applyIlu0Complex(precond, p, y);
        spmvComplexOmp(A, y, v);

        const std::complex<double> rHatDotV = dotHermitianOmp(rHat, v);
        if (!std::isfinite(rHatDotV.real()) || !std::isfinite(rHatDotV.imag()) || std::abs(rHatDotV) < 1e-30) break;
        alpha = rho / rHatDotV;

#pragma omp parallel for schedule(static) if(n >= 4096)
        for (int i = 0; i < n; ++i) {
            sp[i] = rp[i] - alpha * vp[i];
        }

        const double sNorm = std::sqrt(std::max(0.0, dotHermitianOmp(s, s).real()));
        if (!std::isfinite(sNorm)) break;
        if ((sNorm / bNorm) <= relTol) {
#pragma omp parallel for schedule(static) if(n >= 4096)
            for (int i = 0; i < n; ++i) {
                xp[i] += alpha * yp[i];
            }
            stats.converged = true;
            stats.iterations = iter;
            stats.relativeResidual = sNorm / bNorm;
            return stats;
        }

        applyIlu0Complex(precond, s, z);
        spmvComplexOmp(A, z, t);

        const double tDotT = dotHermitianOmp(t, t).real();
        if (!std::isfinite(tDotT) || tDotT < 1e-30) break;
        omega = dotHermitianOmp(t, s) / tDotT;

#pragma omp parallel for schedule(static) if(n >= 4096)
        for (int i = 0; i < n; ++i) {
            xp[i] += alpha * yp[i] + omega * zp[i];
            rp[i]  = sp[i] - omega * tp[i];
        }

        rNorm = std::sqrt(std::max(0.0, dotHermitianOmp(r, r).real()));
        if (!std::isfinite(rNorm)) break;

        stats.iterations = iter;
        stats.relativeResidual = rNorm / bNorm;

        if (stats.relativeResidual <= relTol) {
            stats.converged = true;
            return stats;
        }
        if (!std::isfinite(omega.real()) || !std::isfinite(omega.imag()) || std::abs(omega) < 1e-30) break;
        rhoPrev = rho;
    }

    return stats;
}
