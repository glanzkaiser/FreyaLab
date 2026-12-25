// TouchstoneNetwork.h
#pragma once

#include "freyalab/CircuitComponents.h"
#include <complex>
#include <string>
#include <utility>
#include <vector>

struct TouchstoneFreqPoint {
    double freqHz = 0.0;
    std::vector<std::complex<double>> sMatrix; // Row-major N x N complex S-parameters
};

class TouchstoneNetwork : public Component {
private:
    int numPorts = 2;
    double refImpedance = 50.0;
    std::string touchstoneFilePath;
    std::vector<TouchstoneFreqPoint> freqTable;
    std::vector<std::complex<double>> yDcCache; // Cached low-frequency/DC Y-matrix for fast transient stamping

    void parseTouchstoneFile(const std::string& filepath);
    std::vector<std::complex<double>> interpolateSMatrix(double freqHz) const;
    std::vector<std::complex<double>> convertSToY(const std::vector<std::complex<double>>& sMat) const;

public:
    // nodes layout: {P1+, P1-, P2+, P2-, ..., PN+, PN-} (2 * numPorts nodes)
    TouchstoneNetwork(const std::string& name,
                      const std::vector<NetNode>& portNodes,
                      int nPorts,
                      const std::string& filepath,
                      double z0Override = -1.0);

    int getNumPorts() const { return numPorts; }
    double getReferenceImpedance() const { return refImpedance; }
    const std::string& getFilePath() const { return touchstoneFilePath; }

    void stamp(MnaMatrixContext& ctx) override;
    void getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateCurrent(const SimulationContext& simCtx,
                            MnaIndex extraIdx = MnaIndex{}) const override;
    double calculateVoltageDrop(const std::vector<double>& state) const override;
    void stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                 double omega, const std::vector<double>& dcState,
                 double ambientTempCelsius = 27.0) override;
};

