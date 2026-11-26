#pragma once

#include "freyalab/Netlist.h"
#include <functional>
#include <map>
#include <random>
#include <string>
#include <vector>

struct AlterScenario {
    std::string title;
    std::vector<std::string> overrideLines; // e.g. ".PARAM VDD=0.85", ".TEMP 105", ".LIB \"pdk.lib\" ff"
};

struct MonteCarloTrialResult {
    int trialIndex = 0;
    std::map<std::string, double> sampledParams;
    std::vector<MeasureResult> measurements;
};

struct MonteCarloMetricSummary {
    std::string measureName;
    std::string unit;
    int validTrials = 0;
    double mean = 0.0;
    double stdDev = 0.0;
    double minVal = 0.0;
    double maxVal = 0.0;
    double minus3Sigma = 0.0;
    double plus3Sigma = 0.0;
    std::vector<double> samples;
};

struct StatisticalSweepReport {
    bool isMonteCarlo = false;
    int totalRuns = 0;
    uint64_t seed = 42;
    std::vector<MonteCarloTrialResult> trials;
    std::vector<MonteCarloMetricSummary> summaries;
};

class StatisticalSweepRunner {
public:
    // Callback invoked on each freshly parsed & flattened Netlist instance (runs DC/AC/TRAN + .MEASURE)
    using SimulationExecutor = std::function<void(Netlist& netlist, const std::string& runTag)>;

    explicit StatisticalSweepRunner(uint64_t randomSeed = 20261123ULL);

    // Parses .ALTER blocks and .MC directives directly from a SPICE netlist file
    static bool extractStatisticalDirectives(
        const std::string& filepath,
        std::string& outBaseDeckText,
        std::vector<AlterScenario>& outAlterScenarios,
        int& outMcTrials,
        uint64_t& outSeed);

    // Evaluates SPICE mismatch expressions containing GAUSS(...), AGAUSS(...), UNIF(...), AUNIF(...)
    double sampleDistributionExpr(const std::string& expr,
                                  const std::map<std::string, double>& baseParams);

    // Executes all .ALTER corner scenarios sequentially and aggregates .MEASURE results
    StatisticalSweepReport runAlterScenarios(
        const std::string& baseNetlistPath,
        const SimulationExecutor& executor);

    // Executes N-trial Monte Carlo mismatch simulation with GAUSS/UNIF parameter perturbations
    StatisticalSweepReport runMonteCarlo(
        const std::string& netlistPath,
        int numTrials,
        const SimulationExecutor& executor);

    // Exports Monte Carlo trial matrix & summary statistics (mu, sigma, +/-3sigma) to CSV
    static bool exportReportCsv(const std::string& csvPath, const StatisticalSweepReport& report);

private:
    uint64_t seed;
    std::mt19937_64 rng;

    static std::vector<MonteCarloMetricSummary> aggregateSummaries(
        const std::vector<MonteCarloTrialResult>& trials);
};
