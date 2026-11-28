// ReinforcementLearning.cpp
#include "freyalab/ReinforcementLearning.h"
#include "freyalab/FileParser.h"
#include "freyalab/Netlist.h"
#include "freyalab/SimulationWorkspace.h"
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace freyalab {

ParallelCircuitSizerRL::ParallelCircuitSizerRL(const std::vector<DesignParamSpec>& space,
                                               uint64_t seed)
    : paramSpace(space),
      rng(seed),
      policyMean(space.size(), 0.5),
      policyStd(space.size(), 0.28)
{
    if (paramSpace.empty()) {
        throw std::invalid_argument("ParallelCircuitSizerRL requires at least one DesignParamSpec.");
    }
}

std::vector<double> ParallelCircuitSizerRL::decodeAction(const std::vector<double>& normAction) const {
    const size_t dim = paramSpace.size();
    std::vector<double> phys(dim, 0.0);

    for (size_t d = 0; d < dim; ++d) {
        double u = std::max(0.0, std::min(1.0, normAction[d]));
        double val = paramSpace[d].minVal + u * (paramSpace[d].maxVal - paramSpace[d].minVal);
        if (paramSpace[d].isInteger) {
            val = std::round(val);
            val = std::max(paramSpace[d].minVal, std::min(paramSpace[d].maxVal, val));
        }
        phys[d] = val;
    }
    return phys;
}

std::vector<double> ParallelCircuitSizerRL::sampleNormalizedAction() {
    const size_t dim = paramSpace.size();
    std::vector<double> act(dim, 0.5);

    for (size_t d = 0; d < dim; ++d) {
        std::normal_distribution<double> dist(policyMean[d], policyStd[d]);
        // Rejection-clamped Gaussian sample inside [0, 1]
        double sample = dist(rng);
        act[d] = std::max(0.0, std::min(1.0, sample));
    }
    return act;
}

SizingEpisodeResult ParallelCircuitSizerRL::optimize(const CircuitRewardFn& evaluateCircuit,
                                                     int generations,
                                                     int populationPerGen,
                                                     int eliteCount,
                                                     bool useSurrogateScreening) {
    const int dim = static_cast<int>(paramSpace.size());
    const int popSize = std::max(4, populationPerGen);
    const int nElites = std::max(2, std::min(eliteCount, popSize / 2));

    SizingEpisodeResult result;
    result.bestParams = decodeAction(policyMean);
    result.bestReward = -1e30;

    // Replay buffer of exact SPICE evaluations for online SurrogateMlp training
    std::vector<std::vector<double>> replayX;
    std::vector<std::vector<double>> replayY;
    SurrogateMlp surrogate({dim, 32, 32, 1}, ActivationType::SWISH, rng());

    for (int gen = 0; gen < generations; ++gen) {
        // 1. Generate candidate actions (oversample 4x when surrogate is warmed up)
        int poolSize = (useSurrogateScreening && surrogate.isFitted() && replayX.size() >= static_cast<size_t>(popSize))
                           ? (popSize * 4)
                           : popSize;

        std::vector<SizingCandidate> pool(poolSize);
        for (int i = 0; i < poolSize; ++i) {
            if (gen == 0) {
                // Stratified uniform exploration across parameter box on Generation 0
                std::vector<double> uAct(dim);
                for (int d = 0; d < dim; ++d) {
                    std::uniform_real_distribution<double> uDist(0.0, 1.0);
                    uAct[d] = (static_cast<double>(i) + uDist(rng)) / static_cast<double>(poolSize);
                }
                pool[i].normalizedAction = std::move(uAct);
            } else {
                pool[i].normalizedAction = sampleNormalizedAction();
            }
            pool[i].physicalParams = decodeAction(pool[i].normalizedAction);
        }

        // 2. Surrogate pre-screening: keep top (popSize - 2) predicted + 2 random explorers
        std::vector<SizingCandidate> batch(popSize);
        if (poolSize > popSize) {
            std::vector<std::pair<double, int>> scored(poolSize);
            for (int i = 0; i < poolSize; ++i) {
                double predReward = surrogate.predict(pool[i].normalizedAction)[0];
                scored[i] = {predReward, i};
            }
            std::sort(scored.begin(), scored.end(),
                      [](const auto& a, const auto& b) { return a.first > b.first; });

            int keepSurrogate = std::max(1, popSize - 2);
            for (int i = 0; i < keepSurrogate; ++i) {
                batch[i] = std::move(pool[scored[i].second]);
            }
            // Preserve 2 random candidates to prevent surrogate over-exploitation
            for (int i = keepSurrogate; i < popSize; ++i) {
                std::uniform_int_distribution<int> rDist(keepSurrogate, poolSize - 1);
                int randIdx = rDist(rng);
                std::swap(scored[i], scored[randIdx]);
                batch[i] = std::move(pool[scored[i].second]);
            }
        } else {
            batch = std::move(pool);
        }

        // 3. Evaluate all popSize candidates concurrently via OpenMP SPICE simulations
        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < popSize; ++i) {
            double r = evaluateCircuit(batch[i].physicalParams);
            if (!std::isfinite(r)) {
                r = -1e12;
            }
            batch[i].reward = r;
        }
        result.totalSimulations += popSize;

        // 4. Append exact evaluations to replay buffer & update SurrogateMlp
        double genMeanReward = 0.0;
        for (int i = 0; i < popSize; ++i) {
            genMeanReward += batch[i].reward;
            if (batch[i].reward > -1e11) {
                replayX.push_back(batch[i].normalizedAction);
                replayY.push_back({batch[i].reward});
            }
        }
        genMeanReward /= static_cast<double>(popSize);

        if (useSurrogateScreening && replayX.size() >= static_cast<size_t>(popSize)) {
            surrogate.fitNormalizers(replayX, replayY);
            for (int ep = 0; ep < 12; ++ep) {
                result.surrogateFinalMse = surrogate.trainEpoch(replayX, replayY, 2e-3, 16);
            }
        }

        // 5. Sort candidates by true SPICE reward and update elite Gaussian policy
        std::sort(batch.begin(), batch.end(),
                  [](const SizingCandidate& a, const SizingCandidate& b) {
                      return a.reward > b.reward;
                  });

        if (batch[0].reward > result.bestReward) {
            result.bestReward = batch[0].reward;
            result.bestParams = batch[0].physicalParams;
        }

        result.bestRewardHistory.push_back(result.bestReward);
        result.meanRewardHistory.push_back(genMeanReward);

        // Compute elite mean & standard deviation with exponential smoothing (alpha = 0.7)
        constexpr double alpha = 0.70;
        for (int d = 0; d < dim; ++d) {
            double eliteMean = 0.0;
            for (int e = 0; e < nElites; ++e) {
                eliteMean += batch[e].normalizedAction[d];
            }
            eliteMean /= static_cast<double>(nElites);

            double eliteVar = 0.0;
            for (int e = 0; e < nElites; ++e) {
                double diff = batch[e].normalizedAction[d] - eliteMean;
                eliteVar += diff * diff;
            }
            double eliteStd = std::sqrt(eliteVar / static_cast<double>(nElites));

            policyMean[d] = alpha * eliteMean + (1.0 - alpha) * policyMean[d];
            policyStd[d]  = std::max(0.02, alpha * eliteStd + (1.0 - alpha) * policyStd[d]);
        }
    }

    return result;
}

SizingEpisodeResult ParallelCircuitSizerRL::optimizeNetlistDeck(
    const std::string& netlistFilePath,
    const std::vector<DesignParamSpec>& space,
    const std::function<double(const ::Netlist&)>& measureRewardFn,
    int generations,
    int populationPerGen,
    int eliteCount,
    uint64_t seed)
{
    ParallelCircuitSizerRL optimizer(space, seed);

    auto evaluator = [&](const std::vector<double>& physParams) -> double {
        try {
            ::FileParser localParser;
            ::Netlist localNetlist;
            for (size_t d = 0; d < space.size(); ++d) {
                localParser.setParameterOverride(space[d].paramName, physParams[d]);
            }
            localParser.parseNetlistFile(netlistFilePath, localNetlist);
            localNetlist.buildSparsityPattern();

            if (!localNetlist.getAnalysisDirectives().empty()) {
                ::SimulationWorkspace ws;
                ws.setNetlist(std::shared_ptr<::Netlist>(&localNetlist, [](::Netlist*) {}));
                ws.executeBatchDirectives();
            } else {
                localNetlist.simulate(::NetlistSimulationOptions{});
            }

            return measureRewardFn(localNetlist);
        } catch (...) {
            return -1e12;
        }
    };

    return optimizer.optimize(evaluator, generations, populationPerGen, eliteCount, true);
}

} // namespace freyalab
