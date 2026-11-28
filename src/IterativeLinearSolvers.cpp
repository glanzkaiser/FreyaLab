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
};

Ilu0RealFactor buildIlu0Real(const CsrMatrix& A) {
    Ilu0RealFactor f;
    f.n = A.numRows;
    f.rowPointers = A.rowPointers;
    f.colIndices = A.colIndices;
    f.luVals = A.values;
    f.diagPtr.assign(f.n, -1);

    // Ensure column indices are sorted per row for fast ikj ILU(0) sweep
    std::vector<int> perm;
    std::vector<int> tmpCols;
    std::vector<double> tmpVals;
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
            if (k >= i) break; // Only eliminate strictly lower-triangular entries L(i, k)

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

    return f;
}

void applyIlu0Real(const Ilu0RealFactor& f, const std::vector<double>& r, std::vector<double>& z) {
    int n = f.n;
    z.resize(n);

    // Forward substitution: L * y = r (unit diagonal)
    for (int i = 0; i < n; ++i) {
        double sum = r[i];
        int end = (f.diagPtr[i] >= 0) ? f.diagPtr[i] : f.rowPointers[i + 1];
        for (int p = f.rowPointers[i]; p < end; ++p) {
            sum -= f.luVals[p] * z[f.colIndices[p]];
        }
        z[i] = sum;
    }

    // Backward substitution: U * z = y
    for (int i = n - 1; i >= 0; --i) {
        double sum = z[i];
        int dIdx = f.diagPtr[i];
        if (dIdx >= 0) {
            for (int p = dIdx + 1; p < f.rowPointers[i + 1]; ++p) {
                sum -= f.luVals[p] * z[f.colIndices[p]];
            }
            double uii = f.luVals[dIdx];
            z[i] = (std::abs(uii) > 1e-30) ? (sum / uii) : sum;
        }
    }
}

void spmvRealOmp(const CsrMatrix& A, const std::vector<double>& x, std::vector<double>& y) {
    int n = A.numRows;
    y.resize(n);
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int p = A.rowPointers[i]; p < A.rowPointers[i + 1]; ++p) {
            sum += A.values[p] * x[A.colIndices[p]];
        }
        y[i] = sum;
    }
}

double dotRealOmp(const std::vector<double>& a, const std::vector<double>& b) {
    int n = static_cast<int>(a.size());
    double sum = 0.0;
#pragma omp parallel for reduction(+ : sum) schedule(static)
    for (int i = 0; i < n; ++i) {
        sum += a[i] * b[i];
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
    int n = f.n;
    z.resize(n);

    for (int i = 0; i < n; ++i) {
        std::complex<double> sum = r[i];
        int end = (f.diagPtr[i] >= 0) ? f.diagPtr[i] : f.rowPointers[i + 1];
        for (int p = f.rowPointers[i]; p < end; ++p) {
            sum -= f.luVals[p] * z[f.colIndices[p]];
        }
        z[i] = sum;
    }

    for (int i = n - 1; i >= 0; --i) {
        std::complex<double> sum = z[i];
        int dIdx = f.diagPtr[i];
        if (dIdx >= 0) {
            for (int p = dIdx + 1; p < f.rowPointers[i + 1]; ++p) {
                sum -= f.luVals[p] * z[f.colIndices[p]];
            }
            std::complex<double> uii = f.luVals[dIdx];
            z[i] = (std::abs(uii) > 1e-30) ? (sum / uii) : sum;
        }
    }
}

void spmvComplexOmp(const CsrMatrixComplex& A,
                      const std::vector<std::complex<double>>& x,
                      std::vector<std::complex<double>>& y)
{
    int n = A.numRows;
    y.resize(n);
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        std::complex<double> sum(0.0, 0.0);
        for (int p = A.rowPointers[i]; p < A.rowPointers[i + 1]; ++p) {
            sum += A.values[p] * x[A.colIndices[p]];
        }
        y[i] = sum;
    }
}

// Hermitian inner product: sum(conj(a[i]) * b[i])
std::complex<double> dotHermitianOmp(const std::vector<std::complex<double>>& a,
                                     const std::vector<std::complex<double>>& b)
{
    int n = static_cast<int>(a.size());
    double sumRe = 0.0, sumIm = 0.0;
#pragma omp parallel for reduction(+ : sumRe, sumIm) schedule(static)
    for (int i = 0; i < n; ++i) {
        std::complex<double> prod = std::conj(a[i]) * b[i];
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
    int n = A.numRows;
    if (n <= 0 || static_cast<int>(b.size()) != n) return stats;

    if (static_cast<int>(x.size()) != n) {
        x.assign(n, 0.0);
    }

    double bNorm = std::sqrt(dotRealOmp(b, b));
    if (bNorm < 1e-30) {
        std::fill(x.begin(), x.end(), 0.0);
        stats.converged = true;
        return stats;
    }

    Ilu0RealFactor precond = buildIlu0Real(A);

    std::vector<double> r(n), rHat(n), p(n, 0.0), v(n, 0.0), s(n), t(n), y(n), z(n);
    spmvRealOmp(A, x, v);

#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        r[i] = b[i] - v[i];
        rHat[i] = r[i];
    }

    double rNorm = std::sqrt(dotRealOmp(r, r));
    stats.relativeResidual = rNorm / bNorm;
    if (stats.relativeResidual <= relTol) {
        stats.converged = true;
        return stats;
    }

    double rhoPrev = 1.0, alpha = 1.0, omega = 1.0;

    for (int iter = 1; iter <= maxIters; ++iter) {
        double rho = dotRealOmp(rHat, r);
        if (std::abs(rho) < 1e-30) break;
        double beta = (rho / rhoPrev) * (alpha / omega);
#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            p[i] = r[i] + beta * (p[i] - omega * v[i]);
        }

        applyIlu0Real(precond, p, y);
        spmvRealOmp(A, y, v);

        double rHatDotV = dotRealOmp(rHat, v);
        if (std::abs(rHatDotV) < 1e-30) break;
        alpha = rho / rHatDotV;

#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            s[i] = r[i] - alpha * v[i];
        }

        double sNorm = std::sqrt(dotRealOmp(s, s));
        if ((sNorm / bNorm) <= relTol) {
#pragma omp parallel for schedule(static)
            for (int i = 0; i < n; ++i) {
                x[i] += alpha * y[i];
            }
            stats.converged = true;
            stats.iterations = iter;
            stats.relativeResidual = sNorm / bNorm;
            return stats;
        }

        applyIlu0Real(precond, s, z);
        spmvRealOmp(A, z, t);

        double tDotT = dotRealOmp(t, t);
        if (tDotT < 1e-30) break;
        omega = dotRealOmp(t, s) / tDotT;

#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * y[i] + omega * z[i];
            r[i]  = s[i] - omega * t[i];
        }

        rNorm = std::sqrt(dotRealOmp(r, r)); // (or dotHermitianOmp(r, r).real() for Complex)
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
    int n = A.numRows;
    if (n <= 0 || static_cast<int>(b.size()) != n) return stats;

    if (static_cast<int>(x.size()) != n) {
        x.assign(n, std::complex<double>(0.0, 0.0));
    }

    double bNorm = std::sqrt(std::max(0.0, dotHermitianOmp(b, b).real()));
    if (!std::isfinite(bNorm)) return stats;
    if (bNorm < 1e-30) {
        std::fill(x.begin(), x.end(), std::complex<double>(0.0, 0.0));
        stats.converged = true;
        return stats;
    }

    Ilu0ComplexFactor precond = buildIlu0Complex(A);

    std::vector<std::complex<double>> r(n), rHat(n), p(n, {0.0, 0.0}), v(n, {0.0, 0.0}), s(n), t(n), y(n), z(n);
    spmvComplexOmp(A, x, v);

#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        r[i] = b[i] - v[i];
        rHat[i] = r[i];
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
        std::complex<double> rho = dotHermitianOmp(rHat, r);
        if (!std::isfinite(rho.real()) || !std::isfinite(rho.imag()) || std::abs(rho) < 1e-30) break;

        std::complex<double> beta = (rho / rhoPrev) * (alpha / omega);
#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            p[i] = r[i] + beta * (p[i] - omega * v[i]);
        }

        applyIlu0Complex(precond, p, y);
        spmvComplexOmp(A, y, v);

        std::complex<double> rHatDotV = dotHermitianOmp(rHat, v);
        if (!std::isfinite(rHatDotV.real()) || !std::isfinite(rHatDotV.imag()) || std::abs(rHatDotV) < 1e-30) break;
        alpha = rho / rHatDotV;

#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            s[i] = r[i] - alpha * v[i];
        }

        double sNorm = std::sqrt(std::max(0.0, dotHermitianOmp(s, s).real()));
        if (!std::isfinite(sNorm)) break;
        if ((sNorm / bNorm) <= relTol) {
#pragma omp parallel for schedule(static)
            for (int i = 0; i < n; ++i) {
                x[i] += alpha * y[i];
            }
            stats.converged = true;
            stats.iterations = iter;
            stats.relativeResidual = sNorm / bNorm;
            return stats;
        }

        applyIlu0Complex(precond, s, z);
        spmvComplexOmp(A, z, t);

        double tDotT = dotHermitianOmp(t, t).real();
        if (!std::isfinite(tDotT) || tDotT < 1e-30) break;
        omega = dotHermitianOmp(t, s) / tDotT;

#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * y[i] + omega * z[i];
            r[i]  = s[i] - omega * t[i];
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

