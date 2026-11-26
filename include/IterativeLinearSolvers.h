#pragma once

#include "freyalab/math.h"
#include <complex>
#include <vector>

struct IterativeSolveStats {
    bool converged = false;
    int iterations = 0;
    double relativeResidual = 0.0;
};

class IterativeLinearSolvers {
public:
    // Threshold above which 3D PDE solvers switch from direct KLU to ILU(0)-BiCGSTAB
    static constexpr int ITERATIVE_ACTIVATION_THRESHOLD = 1500;

    // --- Real-Valued ILU(0)-Preconditioned BiCGSTAB (for 3D Navier-Stokes & 3D Thermal FVM) ---
    static IterativeSolveStats solveBiCgStabIlu0(
        const CsrMatrix& A,
        const std::vector<double>& b,
        std::vector<double>& x,
        int maxIters = 600,
        double relTol = 1e-7);

    // --- Complex-Valued ILU(0)-Preconditioned BiCGSTAB (for 3D Vector Curl-Curl Maxwell FEM) ---
    static IterativeSolveStats solveBiCgStabIlu0Complex(
        const CsrMatrixComplex& A,
        const std::vector<std::complex<double>>& b,
        std::vector<std::complex<double>>& x,
        int maxIters = 800,
        double relTol = 1e-6);
};

