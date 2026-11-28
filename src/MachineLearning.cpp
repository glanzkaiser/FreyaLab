// MachineLearning.cpp
#include "freyalab/MachineLearning.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace freyalab {

namespace {

inline double evalActivation(double z, ActivationType act) {
    switch (act) {
        case ActivationType::RELU:   return (z > 0.0) ? z : 0.0;
        case ActivationType::TANH:   return std::tanh(z);
        case ActivationType::SWISH: {
            double clamped = std::max(-40.0, std::min(40.0, z));
            return z / (1.0 + std::exp(-clamped));
        }
        case ActivationType::LINEAR:
        default:                     return z;
    }
}

inline double evalActivationDeriv(double z, double a, ActivationType act) {
    switch (act) {
        case ActivationType::RELU:   return (z > 0.0) ? 1.0 : 0.0;
        case ActivationType::TANH:   return 1.0 - a * a;
        case ActivationType::SWISH: {
            double clamped = std::max(-40.0, std::min(40.0, z));
            double sig = 1.0 / (1.0 + std::exp(-clamped));
            return sig + z * sig * (1.0 - sig);
        }
        case ActivationType::LINEAR:
        default:                     return 1.0;
    }
}

} // namespace

DenseLayer::DenseLayer(int inD, int outD, ActivationType activation, std::mt19937_64& rng)
    : inDim(inD), outDim(outD), act(activation),
      W(outD * inD, 0.0), b(outD, 0.0),
      dW(outD * inD, 0.0), db(outD, 0.0),
      mW(outD * inD, 0.0), vW(outD * inD, 0.0),
      mb(outD, 0.0), vb(outD, 0.0)
{
    // He/Xavier variance-preserving initialization
    double scale = (act == ActivationType::RELU || act == ActivationType::SWISH)
                       ? std::sqrt(2.0 / std::max(1, inDim))
                       : std::sqrt(2.0 / std::max(1, inDim + outDim));
    std::normal_distribution<double> dist(0.0, scale);
    for (double& w : W) {
        w = dist(rng);
    }
}

std::vector<double> DenseLayer::forward(const std::vector<double>& x) {
    lastInput = x;
    lastPreAct.assign(outDim, 0.0);
    lastOutput.assign(outDim, 0.0);

    for (int i = 0; i < outDim; ++i) {
        double sum = b[i];
        const int rowOffset = i * inDim;
        for (int j = 0; j < inDim; ++j) {
            sum += W[rowOffset + j] * x[j];
        }
        lastPreAct[i] = sum;
        lastOutput[i] = evalActivation(sum, act);
    }
    return lastOutput;
}

std::vector<double> DenseLayer::backward(const std::vector<double>& gradOut) {
    std::vector<double> gradIn(inDim, 0.0);
    for (int i = 0; i < outDim; ++i) {
        double delta = gradOut[i] * evalActivationDeriv(lastPreAct[i], lastOutput[i], act);
        db[i] += delta;
        const int rowOffset = i * inDim;
        for (int j = 0; j < inDim; ++j) {
            dW[rowOffset + j] += delta * lastInput[j];
            gradIn[j] += W[rowOffset + j] * delta;
        }
    }
    return gradIn;
}

void DenseLayer::zeroGrad() {
    std::fill(dW.begin(), dW.end(), 0.0);
    std::fill(db.begin(), db.end(), 0.0);
}

void DenseLayer::stepAdam(double lr, int tStep, double scaleGrad,
                          double beta1, double beta2, double eps) {
    double b1Corr = 1.0 - std::pow(beta1, tStep);
    double b2Corr = 1.0 - std::pow(beta2, tStep);

    for (size_t k = 0; k < W.size(); ++k) {
        double g = std::max(-5.0, std::min(5.0, dW[k] * scaleGrad));
        mW[k] = beta1 * mW[k] + (1.0 - beta1) * g;
        vW[k] = beta2 * vW[k] + (1.0 - beta2) * g * g;
        double mHat = mW[k] / b1Corr;
        double vHat = vW[k] / b2Corr;
        W[k] -= lr * mHat / (std::sqrt(vHat) + eps);
    }
    for (size_t i = 0; i < b.size(); ++i) {
        double g = std::max(-5.0, std::min(5.0, db[i] * scaleGrad));
        mb[i] = beta1 * mb[i] + (1.0 - beta1) * g;
        vb[i] = beta2 * vb[i] + (1.0 - beta2) * g * g;
        double mHat = mb[i] / b1Corr;
        double vHat = vb[i] / b2Corr;
        b[i] -= lr * mHat / (std::sqrt(vHat) + eps);
    }
}

SurrogateMlp::SurrogateMlp(const std::vector<int>& layerDims, ActivationType hiddenAct, uint64_t seed)
    : rng(seed)
{
    if (layerDims.size() < 2) {
        throw std::invalid_argument("SurrogateMlp requires at least input and output dimensions.");
    }
    for (size_t i = 0; i + 1 < layerDims.size(); ++i) {
        ActivationType act = (i + 2 == layerDims.size()) ? ActivationType::LINEAR : hiddenAct;
        layers.emplace_back(layerDims[i], layerDims[i + 1], act, rng);
    }
}

void SurrogateMlp::fitNormalizers(const std::vector<std::vector<double>>& X,
                                  const std::vector<std::vector<double>>& Y) {
    if (X.empty() || Y.empty() || X.size() != Y.size()) return;
    size_t nSamples = X.size();
    size_t xDim = X[0].size();
    size_t yDim = Y[0].size();

    xMean.assign(xDim, 0.0);
    xStd.assign(xDim, 1.0);
    yMean.assign(yDim, 0.0);
    yStd.assign(yDim, 1.0);

    for (size_t s = 0; s < nSamples; ++s) {
        for (size_t j = 0; j < xDim; ++j) xMean[j] += X[s][j];
        for (size_t j = 0; j < yDim; ++j) yMean[j] += Y[s][j];
    }
    for (size_t j = 0; j < xDim; ++j) xMean[j] /= static_cast<double>(nSamples);
    for (size_t j = 0; j < yDim; ++j) yMean[j] /= static_cast<double>(nSamples);

    std::vector<double> xVar(xDim, 0.0), yVar(yDim, 0.0);
    for (size_t s = 0; s < nSamples; ++s) {
        for (size_t j = 0; j < xDim; ++j) {
            double d = X[s][j] - xMean[j];
            xVar[j] += d * d;
        }
        for (size_t j = 0; j < yDim; ++j) {
            double d = Y[s][j] - yMean[j];
            yVar[j] += d * d;
        }
    }
    for (size_t j = 0; j < xDim; ++j) xStd[j] = std::max(1e-12, std::sqrt(xVar[j] / nSamples));
    for (size_t j = 0; j < yDim; ++j) yStd[j] = std::max(1e-12, std::sqrt(yVar[j] / nSamples));
    normalizersFitted = true;
}

std::vector<double> SurrogateMlp::predict(const std::vector<double>& rawX) {
    std::vector<double> cur = rawX;
    if (normalizersFitted && cur.size() == xMean.size()) {
        for (size_t j = 0; j < cur.size(); ++j) {
            cur[j] = (cur[j] - xMean[j]) / xStd[j];
        }
    }
    for (auto& layer : layers) {
        cur = layer.forward(cur);
    }
    if (normalizersFitted && cur.size() == yMean.size()) {
        for (size_t j = 0; j < cur.size(); ++j) {
            cur[j] = cur[j] * yStd[j] + yMean[j];
        }
    }
    return cur;
}

double SurrogateMlp::trainEpoch(const std::vector<std::vector<double>>& X,
                                const std::vector<std::vector<double>>& Y,
                                double learningRate,
                                int batchSize) {
    if (X.empty() || X.size() != Y.size()) return 0.0;
    if (!normalizersFitted) fitNormalizers(X, Y);

    size_t nSamples = X.size();
    std::vector<size_t> indices(nSamples);
    std::iota(indices.begin(), indices.end(), 0);
    std::shuffle(indices.begin(), indices.end(), rng);

    double totalLoss = 0.0;
    int bStep = std::max(1, batchSize);

    for (size_t start = 0; start < nSamples; start += bStep) {
        size_t end = std::min(nSamples, start + bStep);
        for (auto& layer : layers) layer.zeroGrad();

        for (size_t idx = start; idx < end; ++idx) {
            size_t s = indices[idx];
            std::vector<double> xNorm(X[s].size());
            std::vector<double> yNorm(Y[s].size());
            for (size_t j = 0; j < xNorm.size(); ++j) xNorm[j] = (X[s][j] - xMean[j]) / xStd[j];
            for (size_t j = 0; j < yNorm.size(); ++j) yNorm[j] = (Y[s][j] - yMean[j]) / yStd[j];

            std::vector<double> pred = xNorm;
            for (auto& layer : layers) pred = layer.forward(pred);

            std::vector<double> grad(pred.size(), 0.0);
            for (size_t j = 0; j < pred.size(); ++j) {
                double err = pred[j] - yNorm[j];
                totalLoss += 0.5 * err * err;
                grad[j] = err;
            }
            for (int l = static_cast<int>(layers.size()) - 1; l >= 0; --l) {
                grad = layers[l].backward(grad);
            }
        }

        ++adamStep;
        double invBatch = 1.0 / static_cast<double>(end - start);
        for (auto& layer : layers) {
            layer.stepAdam(learningRate, adamStep, invBatch);
        }
    }

    return totalLoss / static_cast<double>(nSamples);
}

} // namespace freyalab
