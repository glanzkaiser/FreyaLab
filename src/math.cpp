#include "freyalab/math.h"
#include <algorithm>
#include <map>
#include <set>
#include <cmath>
#include <iostream>
#include <vector>
#include <complex>
#include <omp.h>
// ============================================================================
// REAL CSR MATRIX STORAGE ENGINE
// ============================================================================
//good and robust
void CsrMatrix::initialize(int rows, const std::vector<std::pair<int, int>>& sparsityPattern) {
    numRows = rows;
    rowPointers.clear();
    colIndices.clear();
    values.clear();

    if (rows <= 0) {
        rowPointers.push_back(0);
        return;
    }

    // Collect, sort, and deduplicate column entries per row without std::set tree-node heap allocations
    std::vector<std::vector<int>> rowCols(rows);
    for (const auto& entry : sparsityPattern) {
        if (entry.first >= 0 && entry.first < rows && entry.second >= 0 && entry.second < rows) {
            rowCols[entry.first].push_back(entry.second);
        }
    }

    size_t totalNnz = 0;
    for (int i = 0; i < rows; ++i) {
        auto& cols = rowCols[i];
        std::sort(cols.begin(), cols.end());
        cols.erase(std::unique(cols.begin(), cols.end()), cols.end());
        totalNnz += cols.size();
    }

    rowPointers.reserve(rows + 1);
    colIndices.reserve(totalNnz);
    values.assign(totalNnz, 0.0);

    rowPointers.push_back(0);
    for (int i = 0; i < rows; ++i) {
        const auto& cols = rowCols[i];
        colIndices.insert(colIndices.end(), cols.begin(), cols.end());
        rowPointers.push_back(static_cast<int>(colIndices.size()));
    }
}

void CsrMatrix::initializeFromPattern(const CsrMatrix& referenceMatrix) {
    numRows = referenceMatrix.numRows;
    rowPointers = referenceMatrix.rowPointers;
    colIndices = referenceMatrix.colIndices;
    values.assign(colIndices.size(), 0.0);
}

void CsrMatrix::zero() {
    std::fill(values.begin(), values.end(), 0.0);
}

void CsrMatrix::addValue(int row, int col, double val) {
    if (row < 0 || row >= numRows) return;
    const int start = rowPointers[row];
    const int end = rowPointers[row + 1];

    // Binary search since colIndices are guaranteed sorted in ascending order per row
    const int* beginPtr = colIndices.data() + start;
    const int* endPtr   = colIndices.data() + end;
    const int* it = std::lower_bound(beginPtr, endPtr, col);

    if (it != endPtr && *it == col) {
        values[it - colIndices.data()] += val;
    }
}

std::vector<double> CsrMatrix::multiply(const std::vector<double>& x) const {
    std::vector<double> result(numRows, 0.0);
    if (static_cast<int>(x.size()) < numRows || numRows <= 0) return result;

    const int* __restrict__ rp = rowPointers.data();
    const int* __restrict__ ci = colIndices.data();
    const double* __restrict__ val = values.data();
    const double* __restrict__ xp = x.data();
    double* __restrict__ res = result.data();

    #pragma omp parallel for schedule(static) if(numRows >= 4096)
    for (int i = 0; i < numRows; ++i) {
        double sum = 0.0;
        const int start = rp[i];
        const int end = rp[i + 1];
        for (int idx = start; idx < end; ++idx) {
            sum += val[idx] * xp[ci[idx]];
        }
        res[i] = sum;
    }
    return result;
}


// ============================================================================
// COMPLEX CSR MATRIX STORAGE ENGINE
// ============================================================================
//good and robust
void CsrMatrixComplex::initializeFromPattern(const CsrMatrix& referenceMatrix) {
    numRows = referenceMatrix.numRows;
    rowPointers = referenceMatrix.rowPointers;
    colIndices = referenceMatrix.colIndices;
    values.assign(colIndices.size(), std::complex<double>(0.0, 0.0));
}

void CsrMatrixComplex::zero() {
    std::fill(values.begin(), values.end(), std::complex<double>(0.0, 0.0));
}

void CsrMatrixComplex::addValue(int row, int col, const std::complex<double>& val) {
    if (row < 0 || row >= numRows) return;
    const int start = rowPointers[row];
    const int end = rowPointers[row + 1];

    // Binary search since colIndices are guaranteed sorted in ascending order per row
    const int* beginPtr = colIndices.data() + start;
    const int* endPtr   = colIndices.data() + end;
    const int* it = std::lower_bound(beginPtr, endPtr, col);

    if (it != endPtr && *it == col) {
        values[it - colIndices.data()] += val;
    }
}

std::vector<std::complex<double>> CsrMatrixComplex::multiply(const std::vector<std::complex<double>>& x) const {
    std::vector<std::complex<double>> result(numRows, std::complex<double>(0.0, 0.0));
    if (static_cast<int>(x.size()) < numRows || numRows <= 0) return result;

    const int* __restrict__ rp = rowPointers.data();
    const int* __restrict__ ci = colIndices.data();
    const std::complex<double>* __restrict__ val = values.data();
    const std::complex<double>* __restrict__ xp = x.data();
    std::complex<double>* __restrict__ res = result.data();

    #pragma omp parallel for schedule(static) if(numRows >= 4096)
    for (int i = 0; i < numRows; ++i) {
        std::complex<double> sum(0.0, 0.0);
        const int start = rp[i];
        const int end = rp[i + 1];
        for (int idx = start; idx < end; ++idx) {
            sum += val[idx] * xp[ci[idx]];
        }
        res[i] = sum;
    }
    return result;
}

// ============================================================================
// REAL-VALUED LINEAR ALGEBRA TRACK
// ============================================================================
// Fix: Updated signature to track the upper-triangular row dependency matrix 'U' up to row index 'i'
void CircuitMath::gpDfs(int j, const std::vector<std::vector<int>>& u_rows_cols, std::vector<bool>& visited, std::vector<int>& xi, int& top, int i) {
    visited[j] = true;
    for (int col : u_rows_cols[j]) {
        // Fix: Add explicit column constraint filtering to isolate previous topological rows
        if (col < i && !visited[col]) {
            gpDfs(col, u_rows_cols, visited, xi, top, i);
        }
    }
    xi[--top] = j;
}
// good and robust
bool CircuitMath::luFactorize(const CsrMatrix& A, CsrMatrix& L, CsrMatrix& U, std::vector<int>& P) {
    const int n = A.numRows;
    P.resize(n);
    for (int i = 0; i < n; ++i) P[i] = i;

    std::vector<double> x(n, 0.0);
    std::vector<int> visited(n, -1); // Epoch tag: avoids resetting the array on every row
    std::vector<int> xi(n);

    std::vector<std::vector<int>> l_rows_cols(n);
    std::vector<std::vector<double>> l_rows_vals(n);
    std::vector<std::vector<int>> u_rows_cols(n);
    std::vector<std::vector<double>> u_rows_vals(n);

    for (int i = 0; i < n; ++i) {
        l_rows_cols[i].reserve(8);
        l_rows_vals[i].reserve(8);
        u_rows_cols[i].reserve(8);
        u_rows_vals[i].reserve(8);
    }

    std::vector<double> current_pivots(n, 0.0);

    // Local DFS with epoch-tagging (eliminates bit-packed std::vector<bool> and per-row std::fill)
    auto localGpDfs = [&](auto& self, int j, int& top, int rowLimit) -> void {
        visited[j] = rowLimit;
        for (int col : u_rows_cols[j]) {
            if (col < rowLimit && visited[col] != rowLimit) {
                self(self, col, top, rowLimit);
            }
        }
        xi[--top] = j;
    };

    // 1. Gilbert-Peierls numeric elimination phase
    for (int i = 0; i < n; ++i) {
        int top = n;

        const int start = A.rowPointers[i];
        const int end = A.rowPointers[i + 1];
        for (int idx = start; idx < end; ++idx) {
            const int col = A.colIndices[idx];
            x[col] = A.values[idx];

            if (col < i && visited[col] != i) {
                localGpDfs(localGpDfs, col, top, i);
            }
        }

        // Numeric elimination phase using the topological ordering found
        for (int idx = top; idx < n; ++idx) {
            const int j = xi[idx];
            double pivot = current_pivots[j];

            if (std::abs(pivot) < 1e-12) {
                pivot = (pivot < 0.0) ? -1e-12 : 1e-12;
            }

            const double multiplier = x[j] / pivot;

            // Immediately commit the multiplier into L's sparse tracking vectors
            l_rows_cols[i].push_back(j);
            l_rows_vals[i].push_back(multiplier);

            const auto& uCols = u_rows_cols[j];
            const auto& uVals = u_rows_vals[j];
            const size_t uSize = uCols.size();
            for (size_t k_idx = 0; k_idx < uSize; ++k_idx) {
                const int col = uCols[k_idx];
                if (col > j) {
                    x[col] -= multiplier * uVals[k_idx];
                }
            }
        }

        if (std::abs(x[i]) < 1e-12) {
            x[i] = (x[i] < 0.0) ? -1e-12 : 1e-12;
        }

        current_pivots[i] = x[i];

        // Extract and permanently store row i's structural upper-triangular components
        for (int col = i; col < n; ++col) {
            if (std::abs(x[col]) > 1e-15 || col == i) {
                u_rows_cols[i].push_back(col);
                u_rows_vals[i].push_back(x[col]);
            }
            x[col] = 0.0;
        }

        // Clear remaining lower-triangular working garbage elements in x
        for (int idx = top; idx < n; ++idx) {
            x[xi[idx]] = 0.0;
        }
    }

    // 2. Pre-allocate exact total capacity for L and U at once
    size_t totalL = n;
    size_t totalU = 0;
    for (int i = 0; i < n; ++i) {
        totalL += l_rows_cols[i].size();
        totalU += u_rows_cols[i].size();
    }

    L.numRows = n;
    L.rowPointers.resize(n + 1);
    L.rowPointers[0] = 0;
    L.colIndices.clear();
    L.values.clear();
    L.colIndices.reserve(totalL);
    L.values.reserve(totalL);

    U.numRows = n;
    U.rowPointers.resize(n + 1);
    U.rowPointers[0] = 0;
    U.colIndices.clear();
    U.values.clear();
    U.colIndices.reserve(totalU);
    U.values.reserve(totalU);

    // 3. Assemble final CSR data matrices for L and U (reusing a single temporary row buffer)
    std::vector<std::pair<int, double>> l_row_elements;
    l_row_elements.reserve(32);

    for (int i = 0; i < n; ++i) {
        l_row_elements.clear();
        const size_t lSize = l_rows_cols[i].size();
        for (size_t j = 0; j < lSize; ++j) {
            l_row_elements.emplace_back(l_rows_cols[i][j], l_rows_vals[i][j]);
        }
        std::sort(l_row_elements.begin(), l_row_elements.end());

        for (const auto& elem : l_row_elements) {
            L.colIndices.push_back(elem.first);
            L.values.push_back(elem.second);
        }
        L.colIndices.push_back(i);
        L.values.push_back(1.0); // Unit lower triangular matrix diagonal entry
        L.rowPointers[i + 1] = static_cast<int>(L.colIndices.size());

        const auto& uCols = u_rows_cols[i];
        const auto& uVals = u_rows_vals[i];
        U.colIndices.insert(U.colIndices.end(), uCols.begin(), uCols.end());
        U.values.insert(U.values.end(), uVals.begin(), uVals.end());
        U.rowPointers[i + 1] = static_cast<int>(U.colIndices.size());
    }

    return true;
}

//good and robust
std::vector<double> CircuitMath::luSolve(const CsrMatrix& L, const CsrMatrix& U, const std::vector<int>& P, const std::vector<double>& B) {
    const int n = L.numRows;
    std::vector<double> x(n, 0.0), y(n, 0.0);

    const int* __restrict__ lRp = L.rowPointers.data();
    const int* __restrict__ lCi = L.colIndices.data();
    const double* __restrict__ lVal = L.values.data();

    const int* __restrict__ uRp = U.rowPointers.data();
    const int* __restrict__ uCi = U.colIndices.data();
    const double* __restrict__ uVal = U.values.data();

    // 1. Forward Substitution: L * y = P * B (last entry in each row of L is always the unit diagonal 1.0)
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        const int start = lRp[i];
        const int end = lRp[i + 1] - 1;
        for (int j = start; j < end; ++j) {
            sum += lVal[j] * y[lCi[j]];
        }
        y[i] = B[P[i]] - sum;
    }

    // 2. Backward Substitution: U * x = y (first entry in each row of U is always the diagonal i)
    for (int i = n - 1; i >= 0; --i) {
        const int start = uRp[i];
        const int end = uRp[i + 1];
        double diagVal = (start < end) ? uVal[start] : 1.0;

        double sum = 0.0;
        for (int j = start + 1; j < end; ++j) {
            sum += uVal[j] * x[uCi[j]];
        }

        if (std::abs(diagVal) < 1e-12) {
            diagVal = (diagVal < 0.0) ? -1e-12 : 1e-12; // Protect against division-by-zero
        }
        x[i] = (y[i] - sum) / diagVal;
    }

    return x;
}


// ============================================================================
// COMPLEX-VALUED LINEAR ALGEBRA TRACK
// ============================================================================
// Fix: Updated signature to look up the upper-triangular structure 'u_rows_cols' dynamically
void CircuitMath::gpDfsComplex(int j, const std::vector<std::vector<int>>& u_rows_cols, std::vector<bool>& visited, std::vector<int>& xi, int& top, int i) {
    visited[j] = true;
    for (int col : u_rows_cols[j]) {
        if (col < i && !visited[col]) {
            gpDfsComplex(col, u_rows_cols, visited, xi, top, i);
        }
    }
    xi[--top] = j;
}
//good and robust
bool CircuitMath::luFactorizeComplex(const CsrMatrixComplex& A, CsrMatrixComplex& L, CsrMatrixComplex& U, std::vector<int>& P) {
    const int n = A.numRows;
    P.resize(n);
    for (int i = 0; i < n; ++i) P[i] = i;

    std::vector<std::complex<double>> x(n, std::complex<double>(0.0, 0.0));
    std::vector<int> visited(n, -1); // Epoch tag: avoids resetting the array on every row
    std::vector<int> xi(n);

    std::vector<std::vector<int>> l_rows_cols(n);
    std::vector<std::vector<std::complex<double>>> l_rows_vals(n);
    std::vector<std::vector<int>> u_rows_cols(n);
    std::vector<std::vector<std::complex<double>>> u_rows_vals(n);

    for (int i = 0; i < n; ++i) {
        l_rows_cols[i].reserve(8);
        l_rows_vals[i].reserve(8);
        u_rows_cols[i].reserve(8);
        u_rows_vals[i].reserve(8);
    }

    // FIX 1: Dense tracker to isolate complex pivot calculation states securely
    std::vector<std::complex<double>> current_pivots(n, std::complex<double>(0.0, 0.0));

    auto localGpDfsComplex = [&](auto& self, int j, int& top, int rowLimit) -> void {
        visited[j] = rowLimit;
        for (int col : u_rows_cols[j]) {
            if (col < rowLimit && visited[col] != rowLimit) {
                self(self, col, top, rowLimit);
            }
        }
        xi[--top] = j;
    };

    // 1. Gilbert-Peierls numeric elimination phase
    for (int i = 0; i < n; ++i) {
        int top = n;

        const int start = A.rowPointers[i];
        const int end = A.rowPointers[i + 1];
        for (int idx = start; idx < end; ++idx) {
            const int col = A.colIndices[idx];
            x[col] = A.values[idx];

            if (col < i && visited[col] != i) {
                localGpDfsComplex(localGpDfsComplex, col, top, i);
            }
        }

        // Numeric elimination phase using the topological ordering found
        for (int idx = top; idx < n; ++idx) {
            const int j = xi[idx];
            std::complex<double> pivot = current_pivots[j];

            if (std::abs(pivot) < 1e-12) {
                pivot = (pivot.real() < 0.0) ? std::complex<double>(-1e-12, 0.0) : std::complex<double>(1e-12, 0.0);
            }

            const std::complex<double> multiplier = x[j] / pivot;

            // FIX 2: Decouple multiplier tracking from dense array working space collisions
            l_rows_cols[i].push_back(j);
            l_rows_vals[i].push_back(multiplier);

            const auto& uCols = u_rows_cols[j];
            const auto& uVals = u_rows_vals[j];
            const size_t uSize = uCols.size();
            for (size_t k_idx = 0; k_idx < uSize; ++k_idx) {
                const int col = uCols[k_idx];
                if (col > j) {
                    x[col] -= multiplier * uVals[k_idx];
                }
            }
        }

        if (std::abs(x[i]) < 1e-12) {
            x[i] = (x[i].real() < 0.0) ? std::complex<double>(-1e-12, 0.0) : std::complex<double>(1e-12, 0.0);
        }

        current_pivots[i] = x[i];

        // Store row i's upper-triangular components
        for (int col = i; col < n; ++col) {
            if (std::abs(x[col]) > 1e-15 || col == i) {
                u_rows_cols[i].push_back(col);
                u_rows_vals[i].push_back(x[col]);
            }
            x[col] = std::complex<double>(0.0, 0.0);
        }

        // Clean lower-triangular tracking values
        for (int idx = top; idx < n; ++idx) {
            x[xi[idx]] = std::complex<double>(0.0, 0.0);
        }
    }

    // 2. Pre-allocate total capacity for L and U at once
    size_t totalL = n;
    size_t totalU = 0;
    for (int i = 0; i < n; ++i) {
        totalL += l_rows_cols[i].size();
        totalU += u_rows_cols[i].size();
    }

    L.numRows = n;
    L.rowPointers.resize(n + 1);
    L.rowPointers[0] = 0;
    L.colIndices.clear();
    L.values.clear();
    L.colIndices.reserve(totalL);
    L.values.reserve(totalL);

    U.numRows = n;
    U.rowPointers.resize(n + 1);
    U.rowPointers[0] = 0;
    U.colIndices.clear();
    U.values.clear();
    U.colIndices.reserve(totalU);
    U.values.reserve(totalU);

    // 3. Assemble final CSR data matrices for L and U (single pass)
    std::vector<std::pair<int, std::complex<double>>> l_row_elements;
    l_row_elements.reserve(32);

    for (int i = 0; i < n; ++i) {
        l_row_elements.clear();
        const size_t lSize = l_rows_cols[i].size();
        for (size_t j = 0; j < lSize; ++j) {
            l_row_elements.emplace_back(l_rows_cols[i][j], l_rows_vals[i][j]);
        }
        std::sort(l_row_elements.begin(), l_row_elements.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });

        for (const auto& elem : l_row_elements) {
            L.colIndices.push_back(elem.first);
            L.values.push_back(elem.second);
        }
        L.colIndices.push_back(i);
        L.values.push_back(std::complex<double>(1.0, 0.0)); // Unit lower triangular diagonal
        L.rowPointers[i + 1] = static_cast<int>(L.colIndices.size());

        const auto& uCols = u_rows_cols[i];
        const auto& uVals = u_rows_vals[i];
        U.colIndices.insert(U.colIndices.end(), uCols.begin(), uCols.end());
        U.values.insert(U.values.end(), uVals.begin(), uVals.end());
        U.rowPointers[i + 1] = static_cast<int>(U.colIndices.size());
    }

    return true;
}

//good and robust
std::vector<std::complex<double>> CircuitMath::luSolveComplex(const CsrMatrixComplex& L, const CsrMatrixComplex& U, const std::vector<int>& P, const std::vector<std::complex<double>>& B) {
    const int n = L.numRows;
    std::vector<std::complex<double>> x(n, std::complex<double>(0.0, 0.0));
    std::vector<std::complex<double>> y(n, std::complex<double>(0.0, 0.0));

    const int* __restrict__ lRp = L.rowPointers.data();
    const int* __restrict__ lCi = L.colIndices.data();
    const std::complex<double>* __restrict__ lVal = L.values.data();

    const int* __restrict__ uRp = U.rowPointers.data();
    const int* __restrict__ uCi = U.colIndices.data();
    const std::complex<double>* __restrict__ uVal = U.values.data();

    // 1. Forward Substitution: L * y = P * B (last entry in each row of L is always the unit diagonal 1.0)
    for (int i = 0; i < n; ++i) {
        std::complex<double> sum(0.0, 0.0);
        const int start = lRp[i];
        const int end = lRp[i + 1] - 1;
        for (int j = start; j < end; ++j) {
            sum += lVal[j] * y[lCi[j]];
        }
        y[i] = B[P[i]] - sum;
    }

    // 2. Backward Substitution: U * x = y (first entry in each row of U is always the diagonal i)
    for (int i = n - 1; i >= 0; --i) {
        const int start = uRp[i];
        const int end = uRp[i + 1];
        std::complex<double> diagVal = (start < end) ? uVal[start] : std::complex<double>(1.0, 0.0);

        std::complex<double> sum(0.0, 0.0);
        for (int j = start + 1; j < end; ++j) {
            sum += uVal[j] * x[uCi[j]];
        }

        if (std::abs(diagVal) < 1e-12) {
            diagVal = (diagVal.real() < 0.0) ? std::complex<double>(-1e-12, 0.0) : std::complex<double>(1e-12, 0.0);
        }
        x[i] = (y[i] - sum) / diagVal;
    }

    return x;
}

// ============================================================================
// ADVANCED DAMPING NON-LINEAR PRIMITIVE LOGIC
// ============================================================================
//good and robust
double CircuitMath::pnjlim(double vnew, double vold, double vt, double vcrit) {
    if (vnew > vcrit && std::abs(vnew - vold) > (2.0 * vt)) {
        if (vold > vcrit) {
            double arg = (vnew - vold) / vt;
            if (arg > 0.0) {
                // Smooth logarithmic damping for increasing forward bias
                vnew = vold + vt * std::log(1.0 + arg);
            } else {
                // Symmetric logarithmic damping for decreasing forward bias (avoids abrupt jump to vcrit)
                vnew = std::max(vcrit, vold - vt * std::log(1.0 - arg));
            }
        } else {
            double arg = (vnew - vcrit) / vt;
            if (arg > 0.0) {
                vnew = vcrit + vt * std::log(1.0 + arg);
            } else {
                vnew = vcrit;
            }
        }
    }
    return vnew;
}

