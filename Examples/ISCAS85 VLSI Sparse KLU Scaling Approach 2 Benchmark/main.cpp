// main_approach2_direct_klu.cpp
// Approach 2: Direct Sparse Linear Algebra Benchmark (Gilbert-Peierls CSR-LU vs. BTF+AMD KLU)
#include "freyalab/KLU.h"
#include "freyalab/math.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

// Builds a realistic sparse MNA circuit matrix (2D RC/transistor mesh + voltage-source branch stamps)
static void buildSyntheticMnaMatrix(int gridSide, CsrMatrix& A, std::vector<double>& rhs) {
    int numNodes = gridSide * gridSide;
    int numBranches = std::max(2, gridSide / 2); // Voltage-source branch current rows (creates BTF structure)
    int n = numNodes + numBranches;

    std::vector<std::pair<int, int>> pattern;
    pattern.reserve(static_cast<size_t>(n) * 7);

    for (int r = 0; r < gridSide; ++r) {
        for (int c = 0; c < gridSide; ++c) {
            int u = r * gridSide + c;
            pattern.emplace_back(u, u);
            if (c > 0)            pattern.emplace_back(u, u - 1);
            if (c + 1 < gridSide) pattern.emplace_back(u, u + 1);
            if (r > 0)            pattern.emplace_back(u, u - gridSide);
            if (r + 1 < gridSide) pattern.emplace_back(u, u + gridSide);
            // Asymmetric transconductance coupling (gm)
            if (c + 1 < gridSide && r + 1 < gridSide) {
                pattern.emplace_back(u, (r + 1) * gridSide + (c + 1));
            }
        }
    }

    for (int b = 0; b < numBranches; ++b) {
        int branchRow = numNodes + b;
        int attachedNode = (b * 2) % numNodes;
        pattern.emplace_back(branchRow, attachedNode);
        pattern.emplace_back(attachedNode, branchRow);
        pattern.emplace_back(branchRow, branchRow);
    }

    A.initialize(n, pattern);
    A.zero();
    rhs.assign(n, 0.0);

    for (int r = 0; r < gridSide; ++r) {
        for (int c = 0; c < gridSide; ++c) {
            int u = r * gridSide + c;
            double gLeak = 1e-3;
            double diag = gLeak;

            auto connect = [&](int v, double g) {
                A.addValue(u, v, -g);
                diag += g;
            };

            if (c > 0)            connect(u - 1, 0.05);
            if (c + 1 < gridSide) connect(u + 1, 0.05);
            if (r > 0)            connect(u - gridSide, 0.04);
            if (r + 1 < gridSide) connect(u + gridSide, 0.04);
            if (c + 1 < gridSide && r + 1 < gridSide) {
                A.addValue(u, (r + 1) * gridSide + (c + 1), -0.012); // Non-symmetric gm stamp
                diag += 0.015; // Maintain strict diagonal dominance for numerical stability
            }

            A.addValue(u, u, diag);
            rhs[u] = (u % 7 == 0) ? 1e-3 : 0.0;
        }
    }

    for (int b = 0; b < numBranches; ++b) {
        int branchRow = numNodes + b;
        int attachedNode = (b * 2) % numNodes;
        A.addValue(branchRow, attachedNode, 1.0);
        A.addValue(attachedNode, branchRow, 1.0);
        A.addValue(branchRow, branchRow, 1e-9);
        rhs[branchRow] = 0.85; // 0.85 V supply rail
    }
}

static double computeInfResidual(const CsrMatrix& A, const std::vector<double>& x, const std::vector<double>& b) {
    double maxRes = 0.0;
    for (int r = 0; r < A.numRows; ++r) {
        double sum = 0.0;
        for (int idx = A.rowPointers[r]; idx < A.rowPointers[r + 1]; ++idx) {
            sum += A.values[idx] * x[A.colIndices[idx]];
        }
        maxRes = std::max(maxRes, std::abs(sum - b[r]));
    }
    return maxRes;
}

int main() {
    std::cout << "====================================================================================================\n";
    std::cout << "  Approach 2: Direct Sparse Linear Solver Benchmark (Gilbert-Peierls CSR-LU vs. BTF + AMD KLU)\n";
    std::cout << "====================================================================================================\n";

    std::ofstream csv("approach2_direct_klu_speedup.csv");
    csv << "MnaNodes,NonZeros,CsrLuMs,KluSymMs,KluNumSolveMs,SpeedupX,MaxResidual\n";

    std::cout << std::left
              << std::setw(11) << "MNA Size"
              << std::setw(11) << "NNZ"
              << std::right
              << std::setw(14) << "CSR-LU (ms)"
              << std::setw(14) << "KLU Sym (ms)"
              << std::setw(15) << "KLU Num (ms)"
              << std::setw(13) << "Speedup"
              << std::setw(15) << "||Ax-b||_inf" << "\n";
    std::cout << std::string(93, '-') << "\n";

    // Grid sides producing MNA sizes from ~105 up to ~25,080
    const std::vector<int> gridSides = { 10, 16, 25, 40, 60, 100, 158 };

    for (int side : gridSides) {
        CsrMatrix A;
        std::vector<double> rhs;
        buildSyntheticMnaMatrix(side, A, rhs);
        int n = A.numRows;
        int nnz = static_cast<int>(A.values.size());

        // 1. Benchmark Gilbert-Peierls CSR-LU (skip above N=4,000 where O(N^2) fill-in becomes slow)
        double csrLuMs = -1.0;
        if (n <= 4000) {
            CsrMatrix L, U;
            std::vector<int> P(n, 0);
            auto t0 = std::chrono::high_resolution_clock::now();
            L.initializeFromPattern(A);
            U.initializeFromPattern(A);
            bool ok = CircuitMath::luFactorize(A, L, U, P);
            std::vector<double> xCsr;
            if (ok) xCsr = CircuitMath::luSolve(L, U, P, rhs);
            auto t1 = std::chrono::high_resolution_clock::now();
            if (ok) {
                csrLuMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
            }
        }

        // 2. Benchmark BTF + AMD KLU (Symbolic once + Numeric Factorization & Solve)
        auto tk0 = std::chrono::high_resolution_clock::now();
        KluSymbolicContext sym = KluSolver::analyzeSymbolic(A);
        auto tk1 = std::chrono::high_resolution_clock::now();
        bool kluOk = KluSolver::factorizeNumeric(A, sym);
        std::vector<double> xKlu;
        if (kluOk) xKlu = KluSolver::solveNumeric(sym, rhs);
        auto tk2 = std::chrono::high_resolution_clock::now();

        double kluSymMs = std::chrono::duration<double, std::milli>(tk1 - tk0).count();
        double kluNumMs = std::chrono::duration<double, std::milli>(tk2 - tk1).count();
        double infRes = kluOk ? computeInfResidual(A, xKlu, rhs) : 1.0;
        double speedup = (csrLuMs > 0.0 && kluNumMs > 1e-4) ? (csrLuMs / kluNumMs) : 0.0;

        std::cout << std::left
                  << std::setw(11) << n
                  << std::setw(11) << nnz
                  << std::right << std::fixed << std::setprecision(3);

        if (csrLuMs > 0.0) std::cout << std::setw(14) << csrLuMs;
        else               std::cout << std::setw(14) << "N/A (>4k)";

        std::cout << std::setw(14) << kluSymMs
                  << std::setw(15) << kluNumMs;

        if (speedup > 0.0) std::cout << std::setw(12) << std::setprecision(2) << speedup << "x";
        else               std::cout << std::setw(13) << "-";

        std::cout << std::scientific << std::setprecision(2) << std::setw(15) << infRes << "\n";

        csv << n << "," << nnz << "," << csrLuMs << "," << kluSymMs << ","
            << kluNumMs << "," << speedup << "," << infRes << "\n";
    }

    std::cout << std::string(93, '=') << "\n";
    std::cout << "Saved Approach 2 direct KLU benchmark to: approach2_direct_klu_speedup.csv\n";
    return 0;
}
