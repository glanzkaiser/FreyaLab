// TouchstoneNetwork.cpp
#include "freyalab/TouchstoneNetwork.h"
#include "freyalab/KLU.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace {
constexpr double TS_PI = 3.14159265358979323846;

std::string toUpperTs(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return s;
}

// Gauss-Jordan complex matrix inversion for N x N matrix
bool invertComplexMatrix(int n, std::vector<std::complex<double>>& A) {
    std::vector<std::complex<double>> inv(n * n, {0.0, 0.0});
    for (int i = 0; i < n; ++i) inv[i * n + i] = {1.0, 0.0};

    for (int col = 0; col < n; ++col) {
        int pivotRow = col;
        double maxAbs = std::abs(A[col * n + col]);
        for (int r = col + 1; r < n; ++r) {
            double v = std::abs(A[r * n + col]);
            if (v > maxAbs) {
                maxAbs = v;
                pivotRow = r;
            }
        }
        if (maxAbs < 1e-18) return false;

        if (pivotRow != col) {
            for (int c = 0; c < n; ++c) {
                std::swap(A[col * n + c], A[pivotRow * n + c]);
                std::swap(inv[col * n + c], inv[pivotRow * n + c]);
            }
        }

        std::complex<double> piv = A[col * n + col];
        for (int c = 0; c < n; ++c) {
            A[col * n + c]   /= piv;
            inv[col * n + c] /= piv;
        }

        for (int r = 0; r < n; ++r) {
            if (r == col) continue;
            std::complex<double> factor = A[r * n + col];
            if (factor == std::complex<double>(0.0, 0.0)) continue;
            for (int c = 0; c < n; ++c) {
                A[r * n + c]   -= factor * A[col * n + c];
                inv[r * n + c] -= factor * inv[col * n + c];
            }
        }
    }
    A = std::move(inv);
    return true;
}
} // namespace
TouchstoneNetwork::TouchstoneNetwork(const std::string& name,
                                     const std::vector<NetNode>& portNodes,
                                     int nPorts,
                                     const std::string& filepath,
                                     double z0Override)
    : Component(name, ComponentType::TRANSMISSION_LINE, portNodes),
      numPorts(std::max(1, nPorts)),
      touchstoneFilePath(filepath) {
    parseTouchstoneFile(filepath);
    if (z0Override > 0.0) {
        refImpedance = z0Override;
    }
    // Precompute DC / lowest-frequency Y-matrix once for fast transient stamping
    yDcCache = convertSToY(interpolateSMatrix(0.0));
}
void TouchstoneNetwork::parseTouchstoneFile(const std::string& filepath) {
    std::ifstream ifs(filepath);
    if (!ifs.is_open()) {
        throw std::runtime_error("Touchstone Error: Unable to open S-parameter file: " + filepath);
    }

    double freqScale = 1e9;  // Touchstone default is GHz
    std::string fmt  = "MA"; // Touchstone default is Magnitude-Angle
    refImpedance     = 50.0;

    std::vector<double> rawNumbers;
    std::string line;
    while (std::getline(ifs, line)) {
        size_t commentPos = line.find('!');
        if (commentPos != std::string::npos) {
            line = line.substr(0, commentPos);
        }
        size_t first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) continue;
        line = line.substr(first);

        if (line.front() == '#') {
            std::stringstream ss(line.substr(1));
            std::string tok;
            while (ss >> tok) {
                std::string up = toUpperTs(tok);
                if      (up == "HZ")  freqScale = 1.0;
                else if (up == "KHZ") freqScale = 1e3;
                else if (up == "MHZ") freqScale = 1e6;
                else if (up == "GHZ") freqScale = 1e9;
                else if (up == "RI" || up == "MA" || up == "DB") fmt = up;
                else if (up == "R") {
                    double rVal = 50.0;
                    if (ss >> rVal && rVal > 0.0) refImpedance = rVal;
                }
            }
            continue;
        }

        std::stringstream ss(line);
        double val = 0.0;
        while (ss >> val) {
            rawNumbers.push_back(val);
        }
    }

    const int n = numPorts;
    const size_t doublesPerFreq = 1 + 2 * static_cast<size_t>(n * n);
    if (rawNumbers.size() < doublesPerFreq) {
        throw std::runtime_error("Touchstone Error: Insufficient S-parameter entries in " + filepath);
    }

    freqTable.clear();
    for (size_t idx = 0; idx + doublesPerFreq <= rawNumbers.size(); idx += doublesPerFreq) {
        double currentFreqHz = rawNumbers[idx] * freqScale;

        // Touchstone 1.0 standard: a drop in frequency in a 2-port file marks the start
        // of the optional Noise Parameter block (Freq, Fmin, GammaOpt_mag, GammaOpt_ang, Rn)
        if (n == 2 && !freqTable.empty() && currentFreqHz < freqTable.back().freqHz) {
            break;
        }

        TouchstoneFreqPoint pt;
        pt.freqHz = currentFreqHz;
        pt.sMatrix.resize(n * n);

        for (int k = 0; k < n * n; ++k) {
            double v1 = rawNumbers[idx + 1 + 2 * k];
            double v2 = rawNumbers[idx + 2 + 2 * k];
            std::complex<double> sVal;
            if (fmt == "RI") {
                sVal = {v1, v2};
            } else if (fmt == "DB") {
                double mag = std::pow(10.0, v1 / 20.0);
                double rad = v2 * (TS_PI / 180.0);
                sVal = std::polar(mag, rad);
            } else { // "MA"
                double rad = v2 * (TS_PI / 180.0);
                sVal = std::polar(v1, rad);
            }

            // Touchstone 2-port standard orders entries as: S11, S21, S12, S22 (column-major)
            if (n == 2) {
                int r = k % 2;
                int c = k / 2;
                pt.sMatrix[r * 2 + c] = sVal;
            } else {
                pt.sMatrix[k] = sVal;
            }
        }
        freqTable.push_back(std::move(pt));
    }

    std::sort(freqTable.begin(), freqTable.end(),
              [](const TouchstoneFreqPoint& a, const TouchstoneFreqPoint& b) {
                  return a.freqHz < b.freqHz;
              });
}


std::vector<std::complex<double>> TouchstoneNetwork::interpolateSMatrix(double freqHz) const {
    const int n2 = numPorts * numPorts;
    if (freqTable.empty()) return std::vector<std::complex<double>>(n2, {0.0, 0.0});
    if (freqHz <= freqTable.front().freqHz || freqTable.size() == 1) return freqTable.front().sMatrix;
    if (freqHz >= freqTable.back().freqHz) return freqTable.back().sMatrix;

    auto upper = std::lower_bound(freqTable.begin(), freqTable.end(), freqHz,
                                  [](const TouchstoneFreqPoint& pt, double f) { return pt.freqHz < f; });
    if (upper == freqTable.begin()) return freqTable.front().sMatrix;
    if (upper == freqTable.end())   return freqTable.back().sMatrix;

    const auto& p1 = *(upper - 1);
    const auto& p2 = *upper;
    double df = p2.freqHz - p1.freqHz;
    double t = (df > 1e-12) ? ((freqHz - p1.freqHz) / df) : 0.0;

    // Magnitude-Phase interpolation with phase unwrapping to preserve insertion loss and group delay
    std::vector<std::complex<double>> out(n2);
    for (int k = 0; k < n2; ++k) {
        double mag1 = std::abs(p1.sMatrix[k]);
        double mag2 = std::abs(p2.sMatrix[k]);
        double mag  = (1.0 - t) * mag1 + t * mag2;

        double ang1 = std::arg(p1.sMatrix[k]);
        double ang2 = std::arg(p2.sMatrix[k]);
        double dAng = ang2 - ang1;
        while (dAng >  TS_PI) dAng -= 2.0 * TS_PI;
        while (dAng < -TS_PI) dAng += 2.0 * TS_PI;

        double ang = ang1 + t * dAng;
        out[k] = std::polar(mag, ang);
    }
    return out;
}


std::vector<std::complex<double>> TouchstoneNetwork::convertSToY(
    const std::vector<std::complex<double>>& sMat) const {
    const int n = numPorts;
    const double y0 = 1.0 / std::max(1e-6, refImpedance);

    // Compute (I + S) and (I - S)
    std::vector<std::complex<double>> iPlusS(n * n, {0.0, 0.0});
    std::vector<std::complex<double>> iMinusS(n * n, {0.0, 0.0});
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) {
            double eye = (r == c) ? 1.0 : 0.0;
            iPlusS[r * n + c]  = eye + sMat[r * n + c];
            iMinusS[r * n + c] = eye - sMat[r * n + c];
        }
    }

    if (!invertComplexMatrix(n, iPlusS)) {
        // Fallback small diagonal conductance if S == -I (ideal short)
        std::vector<std::complex<double>> yFallback(n * n, {0.0, 0.0});
        for (int i = 0; i < n; ++i) yFallback[i * n + i] = {1e3, 0.0};
        return yFallback;
    }

    // Y = Y0 * (I - S) * (I + S)^(-1)
    std::vector<std::complex<double>> yMat(n * n, {0.0, 0.0});
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) {
            std::complex<double> sum(0.0, 0.0);
            for (int k = 0; k < n; ++k) {
                sum += iMinusS[r * n + k] * iPlusS[k * n + c];
            }
            yMat[r * n + c] = y0 * sum;
        }
    }
    return yMat;
}

void TouchstoneNetwork::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                                           MnaIndex extraIdx) const {
    (void)extraIdx;
    const int n = numPorts;
    if (static_cast<int>(nodes.size()) < 2 * n) return;

    for (int i = 0; i < n; ++i) {
        MnaIndex riP = MnaIndex::fromNetNode(nodes[2 * i]);
        MnaIndex riM = MnaIndex::fromNetNode(nodes[2 * i + 1]);
        for (int j = 0; j < n; ++j) {
            MnaIndex cjP = MnaIndex::fromNetNode(nodes[2 * j]);
            MnaIndex cjM = MnaIndex::fromNetNode(nodes[2 * j + 1]);
            auto addPair = [&](MnaIndex r, MnaIndex c) {
                if (r.isValid() && c.isValid()) patterns.push_back({r, c});
            };
            addPair(riP, cjP); addPair(riP, cjM);
            addPair(riM, cjP); addPair(riM, cjM);
        }
    }
}

void TouchstoneNetwork::stamp(MnaMatrixContext& ctx) {
    const int n = numPorts;
    if (static_cast<int>(nodes.size()) < 2 * n || yDcCache.empty()) return;

    // Stamp precomputed lowest-frequency (DC) real conductance matrix Re(Y(f_min))
    for (int i = 0; i < n; ++i) {
        MnaIndex riP = MnaIndex::fromNetNode(nodes[2 * i]);
        MnaIndex riM = MnaIndex::fromNetNode(nodes[2 * i + 1]);
        for (int j = 0; j < n; ++j) {
            MnaIndex cjP = MnaIndex::fromNetNode(nodes[2 * j]);
            MnaIndex cjM = MnaIndex::fromNetNode(nodes[2 * j + 1]);
            double gij = yDcCache[i * n + j].real();
            if (std::abs(gij) < 1e-18) continue;

            if (riP.isValid() && cjP.isValid()) ctx.G.addValue(riP.idx, cjP.idx,  gij);
            if (riP.isValid() && cjM.isValid()) ctx.G.addValue(riP.idx, cjM.idx, -gij);
            if (riM.isValid() && cjP.isValid()) ctx.G.addValue(riM.idx, cjP.idx, -gij);
            if (riM.isValid() && cjM.isValid()) ctx.G.addValue(riM.idx, cjM.idx,  gij);
        }
    }
}

void TouchstoneNetwork::stampAC(CsrMatrixComplex& A_c,
                                std::vector<std::complex<double>>& B_c,
                                double omega,
                                const std::vector<double>& dcState,
                                double ambientTempCelsius) {
    (void)B_c; (void)dcState; (void)ambientTempCelsius;
    const int n = numPorts;
    if (static_cast<int>(nodes.size()) < 2 * n) return;

    constexpr double TWO_PI = 2.0 * TS_PI;
    double freqHz = omega / TWO_PI;
    auto sMat = interpolateSMatrix(freqHz);
    auto yMat = convertSToY(sMat);

    for (int i = 0; i < n; ++i) {
        MnaIndex riP = MnaIndex::fromNetNode(nodes[2 * i]);
        MnaIndex riM = MnaIndex::fromNetNode(nodes[2 * i + 1]);
        for (int j = 0; j < n; ++j) {
            MnaIndex cjP = MnaIndex::fromNetNode(nodes[2 * j]);
            MnaIndex cjM = MnaIndex::fromNetNode(nodes[2 * j + 1]);
            std::complex<double> yij = yMat[i * n + j];
            if (yij == std::complex<double>(0.0, 0.0)) continue;

            if (riP.isValid() && cjP.isValid()) A_c.addValue(riP.idx, cjP.idx,  yij);
            if (riP.isValid() && cjM.isValid()) A_c.addValue(riP.idx, cjM.idx, -yij);
            if (riM.isValid() && cjP.isValid()) A_c.addValue(riM.idx, cjP.idx, -yij);
            if (riM.isValid() && cjM.isValid()) A_c.addValue(riM.idx, cjM.idx,  yij);
        }
    }
}

double TouchstoneNetwork::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 2) return 0.0;
    return getSafeVoltage(state, nodes[0]) - getSafeVoltage(state, nodes[1]);
}

double TouchstoneNetwork::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    (void)extraIdx;
    const int n = numPorts;
    if (static_cast<int>(nodes.size()) < 2 * n || yDcCache.empty()) return 0.0;
    double iPort1 = 0.0;
    for (int j = 0; j < n; ++j) {
        double vj = getSafeVoltage(simCtx.state, nodes[2 * j]) - getSafeVoltage(simCtx.state, nodes[2 * j + 1]);
        iPort1 += yDcCache[j].real() * vj;
    }
    return iPort1;
}

