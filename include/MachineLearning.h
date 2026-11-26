#pragma once
#include <cstdint>
#include <random>
#include <string>
#include <vector>

namespace freyalab {

enum class ActivationType {
    RELU,
    TANH,
    SWISH,
    LINEAR
};

struct DenseLayer {
    int inDim = 0;
    int outDim = 0;
    ActivationType act = ActivationType::SWISH;

    std::vector<double> W;  // [outDim * inDim] row-major
    std::vector<double> b;  // [outDim]
    std::vector<double> dW; // Accumulated batch gradients
    std::vector<double> db;
    std::vector<double> mW, vW; // Adam 1st & 2nd moments
    std::vector<double> mb, vb;

    // Forward pass cache for backpropagation
    std::vector<double> lastInput;
    std::vector<double> lastPreAct;
    std::vector<double> lastOutput;

    DenseLayer(int inD, int outD, ActivationType activation, std::mt19937_64& rng);
    std::vector<double> forward(const std::vector<double>& x);
    std::vector<double> backward(const std::vector<double>& gradOut);
    void zeroGrad();
    void stepAdam(double lr, int tStep, double scaleGrad = 1.0,
                  double beta1 = 0.9, double beta2 = 0.999, double eps = 1e-8);
};

class SurrogateMlp {
public:
    SurrogateMlp(const std::vector<int>& layerDims,
                 ActivationType hiddenAct = ActivationType::SWISH,
                 uint64_t seed = 20261124ULL);

    void fitNormalizers(const std::vector<std::vector<double>>& X,
                        const std::vector<std::vector<double>>& Y);

    std::vector<double> predict(const std::vector<double>& rawX);
    double trainEpoch(const std::vector<std::vector<double>>& X,
                      const std::vector<std::vector<double>>& Y,
                      double learningRate = 1e-3,
                      int batchSize = 16);

    bool isFitted() const noexcept { return normalizersFitted; }

private:
    std::mt19937_64 rng;
    std::vector<DenseLayer> layers;
    std::vector<double> xMean, xStd, yMean, yStd;
    bool normalizersFitted = false;
    int adamStep = 0;
};

} // namespace freyalab

