#pragma once
#include "MachineLearning.h"
#include <cstdint>
#include <functional>
#include <random>
#include <string>
#include <vector>

class Netlist;

namespace freyalab {

struct DesignParamSpec {
    std::string paramName; // SPICE .PARAM name, e.g. "NFIN_N", "L_GATE", "VDD"
    double minVal = 0.0;
    double maxVal = 1.0;
    bool isInteger = false;
};

struct SizingCandidate {
    std::vector<double> normalizedAction; // In [0, 1]^D
    std::vector<double> physicalParams;   // Scaled (and integer-rounded if requested)
    double reward = -1e30;
};

struct SizingEpisodeResult {
    std::vector<double> bestParams;
    double bestReward = -1e30;
    int totalSimulations = 0;
    double surrogateFinalMse = 0.0;
    std::vector<double> bestRewardHistory;
    std::vector<double> meanRewardHistory;
};

// Thread-safe callback: receives physical parameter vector matching paramSpace order,
// runs an isolated Netlist simulation, and returns a scalar figure-of-merit reward.
using CircuitRewardFn = std::function<double(const std::vector<double>& physicalParams)>;

class ParallelCircuitSizerRL {
public:
    ParallelCircuitSizerRL(const std::vector<DesignParamSpec>& space,
                           uint64_t seed = 20261124ULL);

    // Surrogate-assisted Cross-Entropy / Policy-Gradient RL optimizer with OpenMP evaluation
    SizingEpisodeResult optimize(const CircuitRewardFn& evaluateCircuit,
                                 int generations = 25,
                                 int populationPerGen = 24,
                                 int eliteCount = 6,
                                 bool useSurrogateScreening = true);

    // Convenience helper: automatically builds a thread-safe FileParser + Netlist + .MEASURE
    // evaluator for any SPICE netlist file, optimizing a user-defined reward over .MEASURE results.
    static SizingEpisodeResult optimizeNetlistDeck(
        const std::string& netlistFilePath,
        const std::vector<DesignParamSpec>& space,
        const std::function<double(const ::Netlist&)>& measureRewardFn,
        int generations = 25,
        int populationPerGen = 24,
        int eliteCount = 6,
        uint64_t seed = 20261124ULL);

private:
    std::vector<double> decodeAction(const std::vector<double>& normAction) const;
    std::vector<double> sampleNormalizedAction();

    std::vector<DesignParamSpec> paramSpace;
    std::mt19937_64 rng;
    std::vector<double> policyMean; // Normalized [0, 1] mean per parameter
    std::vector<double> policyStd;  // Normalized exploration std per parameter
};

} // namespace freyalab

