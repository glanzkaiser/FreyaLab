// StatisticalSweep.cpp
#include "freyalab/StatisticalSweep.h"
#include "freyalab/FileParser.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace {

std::string toUpperStr(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return s;
}

std::string trimStr(const std::string& s) {
    size_t first = s.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return "";
    size_t last = s.find_last_not_of(" \t\r\n");
    return s.substr(first, last - first + 1);
}

std::vector<std::string> splitArgsTopLevel(const std::string& inner) {
    std::vector<std::string> args;
    int depth = 0;
    size_t start = 0;
    for (size_t i = 0; i < inner.size(); ++i) {
        if (inner[i] == '(' || inner[i] == '{') ++depth;
        else if (inner[i] == ')' || inner[i] == '}') --depth;
        else if (inner[i] == ',' && depth == 0) {
            args.push_back(trimStr(inner.substr(start, i - start)));
            start = i + 1;
        }
    }
    args.push_back(trimStr(inner.substr(start)));
    return args;
}

} // namespace

StatisticalSweepRunner::StatisticalSweepRunner(uint64_t randomSeed)
    : seed(randomSeed), rng(randomSeed) {}

bool StatisticalSweepRunner::extractStatisticalDirectives(
    const std::string& filepath,
    std::string& outBaseDeckText,
    std::vector<AlterScenario>& outAlterScenarios,
    int& outMcTrials,
    uint64_t& outSeed)
{
    std::ifstream in(filepath);
    if (!in.is_open()) return false;

    outBaseDeckText.clear();
    outAlterScenarios.clear();
    outMcTrials = 0;

    AlterScenario* activeAlter = nullptr;
    std::string line;

    while (std::getline(in, line)) {
        std::string trimmed = trimStr(line);
        if (trimmed.empty() || trimmed.front() == '*') {
            if (!activeAlter) outBaseDeckText += line + "\n";
            continue;
        }

        std::stringstream ss(trimmed);
        std::string firstTok;
        ss >> firstTok;
        std::string upCmd = toUpperStr(firstTok);

        if (upCmd == ".ALTER") {
            AlterScenario scen;
            std::string titleRest;
            std::getline(ss, titleRest);
            scen.title = trimStr(titleRest);
            if (scen.title.empty()) {
                scen.title = "ALTER_" + std::to_string(outAlterScenarios.size() + 1);
            }
            outAlterScenarios.push_back(std::move(scen));
            activeAlter = &outAlterScenarios.back();
        } else if (upCmd == ".MC") {
            // Syntax: .MC 100 [SEED=12345]
            int nTrials = 0;
            if (ss >> nTrials && nTrials > 0) {
                outMcTrials = nTrials;
            }
            std::string extraTok;
            while (ss >> extraTok) {
                std::string upExtra = toUpperStr(extraTok);
                if (upExtra.rfind("SEED=", 0) == 0) {
                    try {
                        outSeed = static_cast<uint64_t>(std::stoull(extraTok.substr(5)));
                    } catch (...) {}
                }
            }
        } else if (upCmd == ".END") {
            activeAlter = nullptr;
            outBaseDeckText += ".END\n";
        } else if (activeAlter != nullptr) {
            activeAlter->overrideLines.push_back(trimmed);
        } else {
            outBaseDeckText += line + "\n";
        }
    }

    return true;
}

double StatisticalSweepRunner::sampleDistributionExpr(
    const std::string& expr,
    const std::map<std::string, double>& baseParams)
{
    FileParser helperParser;
    for (const auto& kv : baseParams) {
        helperParser.setParameterOverride(kv.first, kv.second);
    }

    std::string cleaned = trimStr(expr);
    if (cleaned.size() >= 2 && cleaned.front() == '{' && cleaned.back() == '}') {
        cleaned = trimStr(cleaned.substr(1, cleaned.size() - 2));
    }

    std::string up = toUpperStr(cleaned);
    size_t lp = cleaned.find('(');
    size_t rp = cleaned.rfind(')');

    if (lp != std::string::npos && rp != std::string::npos && rp > lp) {
        std::string funcName = trimStr(up.substr(0, lp));
        std::string inner = cleaned.substr(lp + 1, rp - lp - 1);
        auto args = splitArgsTopLevel(inner);

        if ((funcName == "GAUSS" || funcName == "AGAUSS") && args.size() >= 2) {
            double nom = helperParser.evaluateExpression(args.at(0));
            double spread = helperParser.evaluateExpression(args.at(1));
            double nSigma = (args.size() >= 3) ? std::max(0.5, helperParser.evaluateExpression(args.at(2))) : 3.0;
            double sigma = (funcName == "GAUSS") ? (std::abs(nom) * spread / nSigma) : (spread / nSigma);
            std::normal_distribution<double> dist(nom, std::max(0.0, sigma));
            return dist(rng);
        }

        if ((funcName == "UNIF" || funcName == "AUNIF") && args.size() >= 2) {
            double nom = helperParser.evaluateExpression(args.at(0));
            double spread = helperParser.evaluateExpression(args.at(1));
            double halfSpan = (funcName == "UNIF") ? (std::abs(nom) * spread) : spread;
            std::uniform_real_distribution<double> dist(nom - halfSpan, nom + halfSpan);
            return dist(rng);
        }
    }

    return helperParser.evaluateExpression(cleaned);
}


StatisticalSweepReport StatisticalSweepRunner::runAlterScenarios(
    const std::string& baseNetlistPath,
    const SimulationExecutor& executor)
{
    StatisticalSweepReport report;
    report.isMonteCarlo = false;
    report.seed = seed;

    std::string baseDeck;
    std::vector<AlterScenario> scenarios;
    int parsedMcTrials = 0;
    extractStatisticalDirectives(baseNetlistPath, baseDeck, scenarios, parsedMcTrials, report.seed);

    // Build list of runs: Nominal baseline + each .ALTER scenario
    std::vector<AlterScenario> allRuns;
    allRuns.push_back({ "NOMINAL", {} });
    for (auto& sc : scenarios) {
        allRuns.push_back(std::move(sc));
    }

    std::cout << "\n================================================================================\n"
              << "                  FREYALAB .ALTER MULTI-CORNER SCENARIO RUNNER                  \n"
              << "================================================================================\n";

    for (size_t idx = 0; idx < allRuns.size(); ++idx) {
        const auto& run = allRuns[idx];
        std::string tempDeckPath = "freyalab_alter_run_" + std::to_string(idx) + ".sp";
        {
            std::ofstream tmpOut(tempDeckPath);
            // Insert override lines right before .END (or at end of deck)
            size_t endPos = baseDeck.rfind(".END");
            if (endPos != std::string::npos) {
                tmpOut << baseDeck.substr(0, endPos);
                for (const auto& ov : run.overrideLines) tmpOut << ov << "\n";
                tmpOut << ".END\n";
            } else {
                tmpOut << baseDeck << "\n";
                for (const auto& ov : run.overrideLines) tmpOut << ov << "\n";
            }
        }

        Netlist net;
        FileParser parser;
        parser.parseNetlistFile(tempDeckPath, net);
        std::remove(tempDeckPath.c_str());

        std::cout << "[.ALTER " << idx << "] Scenario: " << run.title << "\n";
        if (executor) {
            executor(net, run.title);
        }

        MonteCarloTrialResult trial;
        trial.trialIndex = static_cast<int>(idx);
        trial.measurements = net.getMeasureResults();
        report.trials.push_back(std::move(trial));
    }

    report.totalRuns = static_cast<int>(report.trials.size());
    report.summaries = aggregateSummaries(report.trials);
    return report;
}

StatisticalSweepReport StatisticalSweepRunner::runMonteCarlo(
    const std::string& netlistPath,
    int numTrials,
    const SimulationExecutor& executor)
{
    StatisticalSweepReport report;
    report.isMonteCarlo = true;
    report.seed = seed;
    rng.seed(seed);

    // Scan netlist for .PARAM lines containing GAUSS / AGAUSS / UNIF / AUNIF
    std::map<std::string, std::string> stochasticParamExprs;
    std::map<std::string, double> deterministicBaseParams;

    std::ifstream in(netlistPath);
    std::string rawLine;
    while (std::getline(in, rawLine)) {
        std::string trimmed = trimStr(rawLine);
        if (trimmed.empty() || trimmed.front() == '*') continue;

        std::stringstream ss(trimmed);
        std::string cmd;
        ss >> cmd;
        if (toUpperStr(cmd) == ".PARAM") {
            std::string rest;
            std::getline(ss, rest);
            size_t eq = rest.find('=');
            if (eq != std::string::npos) {
                std::string k = toUpperStr(trimStr(rest.substr(0, eq)));
                std::string v = trimStr(rest.substr(eq + 1));
                std::string upV = toUpperStr(v);
                if (upV.find("GAUSS(") != std::string::npos ||
                    upV.find("UNIF(")  != std::string::npos) {
                    stochasticParamExprs[k] = v;
                } else {
                    FileParser fp;
                    deterministicBaseParams[k] = fp.evaluateExpression(v);
                }
            }
        }
    }

    int runs = std::max(1, numTrials);
    std::cout << "\n================================================================================\n"
              << "             FREYALAB MONTE CARLO (.MC) STATISTICAL MISMATCH ENGINE             \n"
              << "             Trials: " << runs << "  |  Seed: " << seed
              << "  |  Stochastic Params: " << stochasticParamExprs.size() << "\n"
              << "================================================================================\n";

    for (int t = 0; t < runs; ++t) {
        Netlist net;
        FileParser parser;

        std::map<std::string, double> trialSamples;
        for (const auto& kv : stochasticParamExprs) {
            double sampledVal = sampleDistributionExpr(kv.second, deterministicBaseParams);
            parser.setParameterOverride(kv.first, sampledVal);
            trialSamples[kv.first] = sampledVal;
        }

        parser.parseNetlistFile(netlistPath, net);
        if (executor) {
            executor(net, "MC_" + std::to_string(t));
        }

        MonteCarloTrialResult trial;
        trial.trialIndex = t;
        trial.sampledParams = std::move(trialSamples);
        trial.measurements = net.getMeasureResults();
        report.trials.push_back(std::move(trial));
    }

    report.totalRuns = runs;
    report.summaries = aggregateSummaries(report.trials);

    std::cout << "\n--------------------------------------------------------------------------------\n"
              << "  MONTE CARLO PARAMETRIC YIELD SUMMARY (Mean mu, StdDev sigma, +/-3sigma)\n"
              << "--------------------------------------------------------------------------------\n";
    for (const auto& s : report.summaries) {
        std::cout << "  " << std::left << std::setw(16) << s.measureName
                  << " | Valid: " << std::setw(4) << s.validTrials
                  << " | mu = " << std::scientific << std::setprecision(4) << s.mean
                  << " | sigma = " << s.stdDev
                  << " | [-3s, +3s] = [" << s.minus3Sigma << ", " << s.plus3Sigma << "] " << s.unit << "\n";
    }
    std::cout << "================================================================================\n\n";

    return report;
}


std::vector<MonteCarloMetricSummary> StatisticalSweepRunner::aggregateSummaries(
    const std::vector<MonteCarloTrialResult>& trials)
{
    std::map<std::string, MonteCarloMetricSummary> summaryMap;
    std::vector<std::string> order;

    for (const auto& tr : trials) {
        for (const auto& m : tr.measurements) {
            if (summaryMap.find(m.measureName) == summaryMap.end()) {
                MonteCarloMetricSummary s;
                s.measureName = m.measureName;
                s.unit = m.unit;
                summaryMap[m.measureName] = s;
                order.push_back(m.measureName);
            }
            if (m.passed && std::isfinite(m.value)) {
                summaryMap[m.measureName].samples.push_back(m.value);
            }
        }
    }

    std::vector<MonteCarloMetricSummary> out;
    for (const auto& name : order) {
        auto& s = summaryMap[name];
        int n = static_cast<int>(s.samples.size());
        s.validTrials = n;
        if (n > 0) {
            double sum = 0.0;
            s.minVal = s.samples.at(0);
            s.maxVal = s.samples.at(0);
            for (double v : s.samples) {
                sum += v;
                s.minVal = std::min(s.minVal, v);
                s.maxVal = std::max(s.maxVal, v);
            }
            s.mean = sum / n;

            double sqDiffSum = 0.0;
            for (double v : s.samples) {
                double d = v - s.mean;
                sqDiffSum += d * d;
            }
            s.stdDev = (n > 1) ? std::sqrt(sqDiffSum / (n - 1)) : 0.0;
            s.minus3Sigma = s.mean - 3.0 * s.stdDev;
            s.plus3Sigma  = s.mean + 3.0 * s.stdDev;
        }
        out.push_back(std::move(s));
    }
    return out;
}


bool StatisticalSweepRunner::exportReportCsv(const std::string& csvPath, const StatisticalSweepReport& report) {
    std::ofstream out(csvPath);
    if (!out.is_open()) return false;

    out << "Measure,ValidTrials,Mean,StdDev,Min,Max,Minus3Sigma,Plus3Sigma,Unit\n";
    for (const auto& s : report.summaries) {
        out << s.measureName << "," << s.validTrials << ","
            << s.mean << "," << s.stdDev << ","
            << s.minVal << "," << s.maxVal << ","
            << s.minus3Sigma << "," << s.plus3Sigma << ","
            << s.unit << "\n";
    }
    return true;
}
