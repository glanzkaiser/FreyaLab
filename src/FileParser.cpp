// FileParser.cpp
#include "freyalab/FileParser.h"
#include "freyalab/BehavioralSource.h"
#include "freyalab/CircuitComponents.h"
#include "freyalab/BSIM.h"
#include "freyalab/TransmissionLine.h"
#include "freyalab/TouchstoneNetwork.h"
#include "freyalab/EmergingDevices.h"
#include "freyalab/PiezoelectricMems.h"
#include "freyalab/PlasmaPhysicsSolver.h"
#include "freyalab/OpticsPhotonics.h"
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <cctype>
#include <stdexcept>
#include <cstring>
#include <functional>
#include <cmath>
#include <filesystem>
#include <iomanip>
namespace {
bool isEmergingTwoTerminalKeyword(const std::string& upperTok) {
    return upperTok == "MRAM" || upperTok == "STTMRAM" ||
           upperTok == "RERAM" || upperTok == "RRAM" ||
           upperTok == "MEMRISTOR" || upperTok == "HPMEMRISTOR" ||
           upperTok == "VTEAM" || upperTok == "YAKOPCIC";
}

bool isEmergingFourTerminalKeyword(const std::string& upperTok) {
    return upperTok == "MOS2"    || upperTok == "PMOS2"    || upperTok == "NMOS2"    ||
           upperTok == "CNTFET"  || upperTok == "PCNTFET"  || upperTok == "NCNTFET"  ||
           upperTok == "NCFET"   || upperTok == "PNCFET"   || upperTok == "NNCFET"   ||
           upperTok == "FEFET"   || upperTok == "PFEFET"   || upperTok == "NFEFET";
}

class SpiceExprParser {
public:
    SpiceExprParser(const std::string& src,
                    const std::map<std::string, double>& params,
                    std::function<double(const std::string&)> numParser)
        : s(src), pos(0), paramMap(params), parseEng(std::move(numParser)) {}

    double parse() {
        return parseAddSub();
    }

private:
    std::string s;
    size_t pos;
    const std::map<std::string, double>& paramMap;
    std::function<double(const std::string&)> parseEng;

    void skipWs() {
        while (pos < s.size() && (std::isspace(static_cast<unsigned char>(s[pos])) ||
                                  s[pos] == '{' || s[pos] == '}' || s[pos] == '\'')) {
            ++pos;
        }
    }

    double parseAddSub() {
        double left = parseMulDiv();
        while (true) {
            skipWs();
            if (pos < s.size() && s[pos] == '+') { ++pos; left += parseMulDiv(); }
            else if (pos < s.size() && s[pos] == '-') { ++pos; left -= parseMulDiv(); }
            else break;
        }
        return left;
    }

    double parseMulDiv() {
        double left = parsePower();
        while (true) {
            skipWs();
            if (pos < s.size() && s[pos] == '*') { ++pos; left *= parsePower(); }
            else if (pos < s.size() && s[pos] == '/') {
                ++pos;
                double denom = parsePower();
                left = (std::abs(denom) > 1e-30) ? (left / denom) : 0.0;
            } else break;
        }
        return left;
    }

    double parsePower() {
        double base = parseUnary();
        skipWs();
        if (pos + 1 < s.size() && s[pos] == '*' && s[pos + 1] == '*') {
            pos += 2;
            return std::pow(base, parsePower());
        }
        if (pos < s.size() && s[pos] == '^') {
            ++pos;
            return std::pow(base, parsePower());
        }
        return base;
    }

    double parseUnary() {
        skipWs();
        if (pos < s.size() && s[pos] == '+') { ++pos; return parseUnary(); }
        if (pos < s.size() && s[pos] == '-') { ++pos; return -parseUnary(); }
        return parsePrimary();
    }

    double parsePrimary() {
        skipWs();
        if (pos >= s.size()) return 0.0;

        if (s[pos] == '(') {
            ++pos;
            double v = parseAddSub();
            skipWs();
            if (pos < s.size() && s[pos] == ')') ++pos;
            return v;
        }

        // Numeric literal with SPICE engineering suffix (e.g., 14n, 1.8, 2.5e-6)
        if (std::isdigit(static_cast<unsigned char>(s[pos])) || s[pos] == '.') {
            size_t start = pos;
            while (pos < s.size() && (std::isalnum(static_cast<unsigned char>(s[pos])) || s[pos] == '.')) {
                // Handle signed scientific notation exponents such as 1e-9 or 1e+3
                if ((s[pos] == 'e' || s[pos] == 'E') && pos + 1 < s.size() &&
                    (s[pos + 1] == '+' || s[pos + 1] == '-')) {
                    pos += 2;
                    continue;
                }
                ++pos;
            }
            return parseEng(s.substr(start, pos - start));
        }

        // Parameter identifier or math function (SQRT, EXP, LOG, LN, LOG10, ABS, MIN, MAX)
        if (std::isalpha(static_cast<unsigned char>(s[pos])) || s[pos] == '_') {
            size_t start = pos;
            while (pos < s.size() && (std::isalnum(static_cast<unsigned char>(s[pos])) || s[pos] == '_')) {
                ++pos;
            }
            std::string ident = s.substr(start, pos - start);
            std::transform(ident.begin(), ident.end(), ident.begin(),
                           [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

            skipWs();
            if (pos < s.size() && s[pos] == '(') {
                ++pos;
                double arg1 = parseAddSub();
                double arg2 = 0.0;
                bool hasArg2 = false;
                skipWs();
                if (pos < s.size() && s[pos] == ',') {
                    ++pos;
                    arg2 = parseAddSub();
                    hasArg2 = true;
                }
                skipWs();
                if (pos < s.size() && s[pos] == ')') ++pos;

                if (ident == "SQRT") return std::sqrt(std::max(0.0, arg1));
                if (ident == "EXP")  return std::exp(std::min(arg1, 80.0));
                if (ident == "LN" || ident == "LOG") return std::log(std::max(1e-30, arg1));
                if (ident == "LOG10") return std::log10(std::max(1e-30, arg1));
                if (ident == "ABS")  return std::abs(arg1);
                if (ident == "MIN" && hasArg2) return std::min(arg1, arg2);
                if (ident == "MAX" && hasArg2) return std::max(arg1, arg2);
                return arg1;
            }

            auto it = paramMap.find(ident);
            if (it != paramMap.end()) {
                return it->second;
            }
            return 0.0;
        }

        return 0.0;
    }
};

std::string extractBracedExpr(const std::vector<std::string>& tokens, size_t& idx) {
    if (idx >= tokens.size()) return "";

    std::string combined = tokens[idx];
    int braceDepth = 0;
    for (char c : combined) {
        if (c == '{') ++braceDepth;
        else if (c == '}') --braceDepth;
    }
    ++idx;

    while (braceDepth > 0 && idx < tokens.size()) {
        combined += " " + tokens[idx];
        for (char c : tokens[idx]) {
            if (c == '{') ++braceDepth;
            else if (c == '}') --braceDepth;
        }
        ++idx;
    }

    return combined;
}

size_t findSubcktNameIdx(const std::vector<std::string>& toks) {
    size_t idx = toks.size() - 1;
    while (idx > 1) {
        std::string up = toks[idx];
        std::transform(up.begin(), up.end(), up.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        if (up.find('=') != std::string::npos || up == "PARAMS:" || up == "PARAMS") {
            --idx;
        } else {
            break;
        }
    }
    return idx;
}

int extractTierOverride(const std::vector<std::string>& toks, int fallbackTier) {
    for (size_t i = 1; i < toks.size(); ++i) {
        std::string up = toks[i];
        std::transform(up.begin(), up.end(), up.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        if (up.rfind("TIER=", 0) == 0 && up.size() > 5) {
            try {
                return std::max(0, std::stoi(up.substr(5)));
            } catch (...) {
                return fallbackTier;
            }
        }
    }
    return fallbackTier;
}

bool isPChannelKeyword(const std::string& upperTok) {
    return upperTok == "PMOS"       || upperTok == "PFET"       ||
           upperTok == "PFINFET"    || upperTok == "PGAA"       ||
           upperTok == "PGAAFET"    || upperTok == "PRIBBON"    ||
           upperTok == "PRIBBONFET";
}

bool isNChannelKeyword(const std::string& upperTok) {
    return upperTok == "NMOS"       || upperTok == "NFET"       ||
           upperTok == "NFINFET"    || upperTok == "NGAA"       ||
           upperTok == "NGAAFET"    || upperTok == "NRIBBON"    ||
           upperTok == "NRIBBONFET";
}

// Exclude multi-physics primitive prefixes starting with 'X' (XTAL, XFRM, XPLASMA)
// so Pass 2 does not misinterpret them as hierarchical .SUBCKT instantiations.
bool isReservedXPrefixDevice(const std::string& upperInstName) {
    return upperInstName.rfind("XTAL", 0) == 0 ||
           upperInstName.rfind("XFRM", 0) == 0 ||
           upperInstName.rfind("XPLASMA", 0) == 0;
}
} // namespace



void FileParser::collectExpandedLines(const std::string& filepath,
                                      const std::string& targetCorner,
                                      std::vector<std::string>& outLogicalLines,
                                      int depth) {
    if (depth > 32) {
        throw std::runtime_error("PDK Error: Maximum .INCLUDE/.LIB recursion depth (32) exceeded.");
    }

    std::ifstream file(filepath);
    if (!file.is_open()) {
        throw std::runtime_error("PDK Error: Unable to open included file: " + filepath);
    }

    namespace fs = std::filesystem;
    fs::path baseDir = fs::path(filepath).parent_path();

    bool insideLibFile = !targetCorner.empty();
    bool activeCornerMatch = !insideLibFile; // True if reading a normal file or .INCLUDE
    std::string upperTargetCorner = targetCorner;
    std::transform(upperTargetCorner.begin(), upperTargetCorner.end(), upperTargetCorner.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

    std::string rawLine;
    while (std::getline(file, rawLine)) {
        // 1. Find the first non-whitespace character
        size_t first = rawLine.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) continue;

        // 2. Treat '*' as a comment ONLY if it is the first non-whitespace character
        if (rawLine[first] == '*') continue;

        // 3. Strip inline comments starting with ';' or '//'
        size_t semiIdx = rawLine.find(';', first);
        size_t slashIdx = rawLine.find("//", first);
        size_t inlineCommentIdx = std::min(semiIdx, slashIdx);

        if (inlineCommentIdx != std::string::npos) {
            rawLine = rawLine.substr(0, inlineCommentIdx);
        }

        // 4. Trim leading and trailing whitespace
        size_t last = rawLine.find_last_not_of(" \t\r\n");
        if (last == std::string::npos || last < first) continue;
        std::string trimmed = rawLine.substr(first, last - first + 1);

        // Merge '+' continuation lines onto the preceding active statement
        if (trimmed.front() == '+') {
            if (activeCornerMatch && !outLogicalLines.empty()) {
                outLogicalLines.back() += " " + trimmed.substr(1);
            }
            continue;
        }

        std::stringstream ss(trimmed);
        std::string directive;
        ss >> directive;
        std::string dirUpper = directive;
        std::transform(dirUpper.begin(), dirUpper.end(), dirUpper.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

        if (dirUpper == ".LIB") {
            std::string arg1, arg2;
            ss >> arg1;
            if (ss >> arg2) {
                // Calling syntax: .LIB "sky130.lib.spice" tt
                arg1.erase(std::remove(arg1.begin(), arg1.end(), '"'), arg1.end());
                arg1.erase(std::remove(arg1.begin(), arg1.end(), '\''), arg1.end());
                fs::path subPath = fs::path(arg1).is_absolute() ? fs::path(arg1) : (baseDir / arg1);
                collectExpandedLines(subPath.string(), arg2, outLogicalLines, depth + 1);
            } else if (insideLibFile) {
                // Section header inside library file: .LIB tt
                std::string secUpper = arg1;
                std::transform(secUpper.begin(), secUpper.end(), secUpper.begin(),
                               [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                activeCornerMatch = (secUpper == upperTargetCorner);
            }
        } else if (dirUpper == ".ENDL") {
            if (insideLibFile) {
                activeCornerMatch = false;
            }
        } else if (dirUpper == ".INCLUDE" || dirUpper == ".INC") {
            if (activeCornerMatch) {
                std::string incFile;
                ss >> incFile;
                incFile.erase(std::remove(incFile.begin(), incFile.end(), '"'), incFile.end());
                incFile.erase(std::remove(incFile.begin(), incFile.end(), '\''), incFile.end());
                fs::path subPath = fs::path(incFile).is_absolute() ? fs::path(incFile) : (baseDir / incFile);
                collectExpandedLines(subPath.string(), "", outLogicalLines, depth + 1);
            }
        } else if (activeCornerMatch) {
            outLogicalLines.push_back(std::move(trimmed));
        }
    }
}

double FileParser::evaluateExpression(const std::string& exprStr) const {
    if (exprStr.empty()) return 0.0;
    SpiceExprParser evaluator(exprStr, paramRegistry,
                              [this](const std::string& tok) { return this->parseValue(tok); });
    return evaluator.parse();
}

void FileParser::parseParamDirective(const std::vector<std::string>& tokens) {
    // Syntax: .PARAM VDD=1.8 LMIN=14n W_EFF={4 * 67n}
    std::string joined;
    for (size_t i = 1; i < tokens.size(); ++i) {
        joined += tokens[i] + " ";
    }

    // Split each KEY = EXPR pair while preserving braced { ... } and parenthesized ( ... ) blocks
    size_t i = 0;
    while (i < joined.size()) {
        while (i < joined.size() && std::isspace(static_cast<unsigned char>(joined[i]))) ++i;
        if (i >= joined.size()) break;

        size_t eqPos = joined.find('=', i);
        if (eqPos == std::string::npos) break;

        std::string key = joined.substr(i, eqPos - i);
        key.erase(std::remove_if(key.begin(), key.end(),
                                 [](unsigned char c) { return std::isspace(c); }),
                  key.end());
        std::transform(key.begin(), key.end(), key.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

        size_t valStart = eqPos + 1;
        while (valStart < joined.size() && std::isspace(static_cast<unsigned char>(joined[valStart]))) ++valStart;

        int braceDepth = 0;
        int parenDepth = 0;
        size_t valEnd = valStart;
        while (valEnd < joined.size()) {
            char c = joined[valEnd];
            if (c == '{') ++braceDepth;
            else if (c == '}') --braceDepth;
            else if (c == '(') ++parenDepth;
            else if (c == ')') --parenDepth;
            else if (std::isspace(static_cast<unsigned char>(c)) && braceDepth == 0 && parenDepth == 0) {
                // Stop if the next whitespace-delimited token begins a new KEY= assignment
                size_t lookahead = valEnd;
                while (lookahead < joined.size() && std::isspace(static_cast<unsigned char>(joined[lookahead]))) ++lookahead;
                size_t nextEq = joined.find('=', lookahead);
                size_t nextSp = joined.find_first_of(" \t", lookahead);
                if (nextEq != std::string::npos && (nextSp == std::string::npos || nextEq < nextSp)) {
                    break;
                }
            }
            ++valEnd;
        }

        std::string expr = joined.substr(valStart, valEnd - valStart);
        if (!key.empty() && !expr.empty()) {
            if (lockedParams.find(key) == lockedParams.end()) {
                paramRegistry[key] = evaluateExpression(expr);
            }
        }
        i = valEnd;
    }
}

bool FileParser::evaluateCondition(const std::string& condExpr) const {
    std::string s = condExpr;
    // Strip outer whitespace and wrapping parentheses
    auto trim = [](std::string& str) {
        size_t f = str.find_first_not_of(" \t\r\n");
        if (f == std::string::npos) { str.clear(); return; }
        size_t l = str.find_last_not_of(" \t\r\n");
        str = str.substr(f, l - f + 1);
    };
    trim(s);
    while (s.size() >= 2 && s.front() == '(' && s.back() == ')') {
        int depth = 0;
        bool wrapsAll = true;
        for (size_t i = 0; i < s.size(); ++i) {
            if (s[i] == '(') ++depth;
            else if (s[i] == ')') --depth;
            if (depth == 0 && i + 1 < s.size()) { wrapsAll = false; break; }
        }
        if (!wrapsAll) break;
        s = s.substr(1, s.size() - 2);
        trim(s);
    }
    if (s.empty()) return false;

    // Logical OR (||) at top parenthesis depth
    int depth = 0;
    for (size_t i = 0; i + 1 < s.size(); ++i) {
        if (s[i] == '(') ++depth;
        else if (s[i] == ')') --depth;
        else if (depth == 0 && s[i] == '|' && s[i + 1] == '|') {
            return evaluateCondition(s.substr(0, i)) || evaluateCondition(s.substr(i + 2));
        }
    }

    // Logical AND (&&) at top parenthesis depth
    depth = 0;
    for (size_t i = 0; i + 1 < s.size(); ++i) {
        if (s[i] == '(') ++depth;
        else if (s[i] == ')') --depth;
        else if (depth == 0 && s[i] == '&' && s[i + 1] == '&') {
            return evaluateCondition(s.substr(0, i)) && evaluateCondition(s.substr(i + 2));
        }
    }

    // Unary logical NOT (!)
    if (s.front() == '!' && (s.size() < 2 || s[1] != '=')) {
        return !evaluateCondition(s.substr(1));
    }

    // Relational operators: ==, !=, <=, >=, <, >
    const std::vector<std::string> ops = {"==", "!=", "<=", ">=", "<", ">"};
    for (const auto& op : ops) {
        depth = 0;
        for (size_t i = 0; i + op.size() <= s.size(); ++i) {
            if (s[i] == '(') ++depth;
            else if (s[i] == ')') --depth;
            else if (depth == 0 && s.compare(i, op.size(), op) == 0) {
                double lhs = evaluateExpression(s.substr(0, i));
                double rhs = evaluateExpression(s.substr(i + op.size()));
                const double eps = 1e-12;
                if (op == "==") return std::abs(lhs - rhs) <= eps;
                if (op == "!=") return std::abs(lhs - rhs) > eps;
                if (op == "<=") return lhs <= rhs + eps;
                if (op == ">=") return lhs >= rhs - eps;
                if (op == "<")  return lhs < rhs - eps;
                if (op == ">")  return lhs > rhs + eps;
            }
        }
    }

    // Fallback: nonzero numeric expression evaluates to true
    return std::abs(evaluateExpression(s)) > 1e-12;
}

const ModelCardBlueprint* FileParser::resolveModelBin(const std::string& modelName,
                                                      double instL,
                                                      double instW) const {
    std::string upperName = modelName;
    std::transform(upperName.begin(), upperName.end(), upperName.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

    auto it = modelRegistry.find(upperName);
    if (it == modelRegistry.end() || it->second.empty()) {
        return nullptr;
    }

    const auto& bins = it->second;
    if (bins.size() == 1) {
        return &bins.front();
    }

    // Search for the bin whose [LMIN, LMAX] and [WMIN, WMAX] enclose (instL, instW)
    for (const auto& bin : bins) {
        const auto& p = bin.parameters;
        bool lMatch = true;
        bool wMatch = true;

        if (instL > 0.0) {
            auto lMinIt = p.find("LMIN");
            auto lMaxIt = p.find("LMAX");
            if (lMinIt != p.end() && instL < lMinIt->second * (1.0 - 1e-6)) lMatch = false;
            if (lMaxIt != p.end() && instL > lMaxIt->second * (1.0 + 1e-6)) lMatch = false;
        }
        if (instW > 0.0) {
            auto wMinIt = p.find("WMIN");
            auto wMaxIt = p.find("WMAX");
            if (wMinIt != p.end() && instW < wMinIt->second * (1.0 - 1e-6)) wMatch = false;
            if (wMaxIt != p.end() && instW > wMaxIt->second * (1.0 + 1e-6)) wMatch = false;
        }

        if (lMatch && wMatch) {
            return &bin;
        }
    }

    // Default fallback to the first declared bin
    return &bins.front();
}

void FileParser::parseModelDirective(const std::vector<std::string>& tokens) {
    // SPICE Syntax: .MODEL <ModelName[.Bin]> <ModelType> (PARAM1=VAL1 PARAM2=VAL2 ...)
    if (tokens.size() < 3) return;

    std::string rawName = tokens[1];
    std::string mType = tokens[2];
    std::transform(rawName.begin(), rawName.end(), rawName.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    std::transform(mType.begin(), mType.end(), mType.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

    // Strip numeric bin suffix if written as: .MODEL NFET.1 NMOS(LMIN=... LMAX=...)
    std::string baseName = rawName;
    size_t dotPos = rawName.find('.');
    if (dotPos != std::string::npos && dotPos > 0) {
        baseName = rawName.substr(0, dotPos);
    }

    // Strip attached opening parenthesis if written as: .MODEL NFET NMOS(VTH0=0.4 ...)
    size_t openParen = mType.find('(');
    std::string trailingFromType;
    if (openParen != std::string::npos) {
        trailingFromType = mType.substr(openParen + 1);
        mType = mType.substr(0, openParen);
    }

    ModelCardBlueprint card;
    card.modelName = baseName;
    card.modelType = mType;

    std::vector<std::string> paramTokens;
    if (!trailingFromType.empty()) paramTokens.push_back(trailingFromType);
    for (size_t i = 3; i < tokens.size(); ++i) {
        paramTokens.push_back(tokens[i]);
    }

    for (std::string tok : paramTokens) {
        tok.erase(std::remove(tok.begin(), tok.end(), '('), tok.end());
        tok.erase(std::remove(tok.begin(), tok.end(), ')'), tok.end());
        size_t eqPos = tok.find('=');
        if (eqPos == std::string::npos || eqPos == 0 || eqPos + 1 >= tok.size()) continue;

        std::string key = tok.substr(0, eqPos);
        std::string valExpr = tok.substr(eqPos + 1);
        std::transform(key.begin(), key.end(), key.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

        card.parameters[key] = evaluateExpression(valExpr);
    }

    bool hasBinBounds = card.parameters.count("LMIN") || card.parameters.count("LMAX") ||
                        card.parameters.count("WMIN") || card.parameters.count("WMAX");

    auto& binList = modelRegistry[baseName];
    if (hasBinBounds || dotPos != std::string::npos) {
        // Append as a geometry-binned variant under baseName
        binList.push_back(std::move(card));
    } else if (!binList.empty()) {
        // Merge/override into existing unbinned model card
        for (const auto& kv : card.parameters) {
            binList.front().parameters[kv.first] = kv.second;
        }
    } else {
        binList.push_back(std::move(card));
    }
}

void FileParser::applyModelCardToBsim(const ModelCardBlueprint& card, BsimCmgParameters& params) const {
    if (isPChannelKeyword(card.modelType)) {
        params.isNChannel = false;
    } else if (isNChannelKeyword(card.modelType)) {
        params.isNChannel = true;
    }

    for (const auto& kv : card.parameters) {
        const std::string& key = kv.first;
        double val = kv.second;
        params.rawOverrides[key] = val;

        if      (key == "TYPE")    params.isNChannel = (val >= 0.0);
        else if (key == "L")       params.L          = val;
        else if (key == "TFIN")    params.TFIN       = val;
        else if (key == "HFIN")    params.HFIN       = val;
        else if (key == "WSHEET")  params.WSHEET     = val;
        else if (key == "NFIN")    params.NFIN       = static_cast<int>(std::max(1.0, val));
        else if (key == "EOT")     params.EOT        = val;
        else if (key == "VTH0")    params.VTH0       = val;
        else if (key == "NFACTOR") params.NFACTOR    = val;
        else if (key == "ETA0")    params.ETA0       = val;
        else if (key == "DVT0")    params.DVT0       = val;
        else if (key == "U0")      params.U0         = val;
        else if (key == "VSAT")    params.VSAT       = val;
        else if (key == "PCLM")    params.PCLM       = val;
        else if (key == "DELTA")   params.DELTA      = val;
        else if (key == "CGS0")    params.CGS0       = val;
        else if (key == "CGD0")    params.CGD0       = val;
        else if (key == "CJD")     params.CJD        = val;
        else if (key == "CJS")     params.CJS        = val;
        else if (key == "CJSW")    params.CJSW       = val;
        else if (key == "PB" || key == "VJ") params.PB = val;
        else if (key == "MJ")      params.MJ         = val;
        else if (key == "MJSW")    params.MJSW       = val;
        else if (key == "FC")      params.FC         = val;
    }
}


NetNode FileParser::splitTerminalNode(Netlist& netlist,
                                      const std::string& instanceName,
                                      const std::string& suffix,
                                      NetNode externalNode,
                                      const std::string& modelName,
                                      const std::string& paramKey,
                                      const std::map<std::string, double>& inlineOverrides) {
    double rVal = 0.0;

    // 1. Check .MODEL parameter map first (using L/W overrides if present for binned models)
    double instL = inlineOverrides.count("L") ? inlineOverrides.at("L") : -1.0;
    double instW = inlineOverrides.count("W") ? inlineOverrides.at("W") : -1.0;
    if (const ModelCardBlueprint* card = resolveModelBin(modelName, instL, instW)) {
        auto paramIt = card->parameters.find(paramKey);
        if (paramIt != card->parameters.end()) {
            rVal = paramIt->second;
        }
    }

    // 2. Inline instance parameter overrides .MODEL (e.g., M1 D G S B NFET RD=12)
    auto inlineIt = inlineOverrides.find(paramKey);
    if (inlineIt != inlineOverrides.end()) {
        rVal = inlineIt->second;
    }

    // Opt-in guard: preserve exact external node and zero extra matrix rows if <= 0
    if (rVal <= 1e-12) {
        return externalNode;
    }

    std::string internalNodeName = instanceName + "_INT_" + suffix;
    NetNode internalNode = getOrAssignNode(internalNodeName, netlist);

    netlist.addComponent(std::make_shared<Resistor>(
        instanceName + "_" + suffix,
        std::vector<NetNode>{externalNode, internalNode},
        rVal
    ));

    return internalNode;
}

FileParser::FileParser() {

    nodeMap["0"]   = NetNode{0};
    nodeMap["GND"] = NetNode{0};
}

NetNode FileParser::getOrAssignNode(const std::string& nodeName) {
    std::string upperName = nodeName;
    std::transform(upperName.begin(), upperName.end(), upperName.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

    if (upperName == "0" || upperName == "GND") {
        return NetNode{0};
    }

    auto it = nodeMap.find(upperName);
    if (it != nodeMap.end()) {
        return it->second;
    }

    nodeCounter++;
    NetNode assigned{nodeCounter};
    nodeMap[upperName] = assigned;
    return assigned;
}

NetNode FileParser::getOrAssignNode(const std::string& nodeName, Netlist& netlist) {
    std::string upperName = nodeName;
    std::transform(upperName.begin(), upperName.end(), upperName.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

    if (upperName == "0" || upperName == "GND") {
        return NetNode{0};
    }

    auto it = nodeMap.find(upperName);
    if (it != nodeMap.end()) {
        return it->second;
    }

    nodeCounter++;
    NetNode assigned{nodeCounter};
    nodeMap[upperName] = assigned;
    netlist.setNodeName(assigned, upperName);

    return assigned;
}

double FileParser::parseValue(const std::string& valStr) const {
    if (valStr.empty()) return 0.0;

    std::string cleanStr = valStr;
    if (cleanStr.back() == ',' || cleanStr.back() == ';') {
        cleanStr.pop_back();
    }

    size_t idx = 0;
    double baseVal = 0.0;
    try {
        baseVal = std::stod(cleanStr, &idx);
    } catch (const std::invalid_argument&) {
        return 0.0;
    } catch (const std::out_of_range&) {
        std::cerr << "Parser Warning: Value out of range [" << cleanStr << "], clamping to 0.0" << std::endl;
        return 0.0;
    }

    if (idx >= cleanStr.size()) return baseVal;

    std::string suffixStr = cleanStr.substr(idx);

    // Check for multibyte UTF-8 micro prefixes before running character transforms
    if (suffixStr.find("μ") == 0 || suffixStr.find("µ") == 0) {
        return baseVal * 1e-6;
    }

    std::transform(suffixStr.begin(), suffixStr.end(), suffixStr.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

    if (suffixStr.empty()) return baseVal;

    char suffix = suffixStr[0];
    if (suffix == 'f') return baseVal * 1e-15;
    if (suffix == 'p') return baseVal * 1e-12;
    if (suffix == 'n') return baseVal * 1e-9;
    if (suffix == 'u') return baseVal * 1e-6;

    if (suffix == 'm') {
        if (suffixStr.find("meg") == 0) {
            return baseVal * 1e6;
        }
        return baseVal * 1e-3;
    }
    if (suffix == 'k') return baseVal * 1e3;
    if (suffix == 'g') return baseVal * 1e9;
    if (suffix == 't') return baseVal * 1e12;

    return baseVal;
}

std::vector<NetNode> FileParser::parseNodes(const std::vector<std::string>& tokens, size_t count) {
    if (tokens.size() < count + 1) {
        throw std::runtime_error("Malformed declaration: missing structural node parameters");
    }

    std::vector<NetNode> mappedNodes;
    mappedNodes.reserve(count);
    for (size_t i = 1; i <= count; ++i) {
        mappedNodes.push_back(getOrAssignNode(tokens[i]));
    }
    return mappedNodes;
}

std::vector<NetNode> FileParser::parseNodes(const std::vector<std::string>& tokens, size_t count, Netlist& netlist) {
    if (tokens.size() < count + 1) {
        throw std::runtime_error("Malformed declaration: missing structural node parameters");
    }

    std::vector<NetNode> parsed;
    parsed.reserve(count);
    for (size_t i = 1; i <= count; ++i) {
        parsed.push_back(getOrAssignNode(tokens[i], netlist));
    }
    return parsed;
}

GateType FileParser::parseGateType(const std::string& gateStr) {
    std::string cleanStr = gateStr;
    std::transform(cleanStr.begin(), cleanStr.end(), cleanStr.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

    if (cleanStr == "AND")  return GateType::AND;
    if (cleanStr == "OR")   return GateType::OR;
    if (cleanStr == "NAND") return GateType::NAND;
    if (cleanStr == "NOR")  return GateType::NOR;
    if (cleanStr == "XOR")  return GateType::XOR;
    if (cleanStr == "XNOR") return GateType::XNOR;
    if (cleanStr == "NOT")  return GateType::NOT;

    throw std::runtime_error("Unrecognized GateType token parameter: " + gateStr);
}
// Parses all key=value BSIM-CMG 112.1.0 parameters:
// 1. Populates params.rawOverrides[KEY] so any OSDI parameter is forwarded automatically.
// 2. Updates Phase-1 fallback fields for built-in execution when bsimcmg.osdi is absent.
void FileParser::parseBsimInlineParams(const std::vector<std::string>& tokens,
                                       size_t startIdx,
                                       BsimCmgParameters& params) {
    for (size_t i = startIdx; i < tokens.size(); ++i) {
        size_t eqPos = tokens[i].find('=');
        if (eqPos == std::string::npos || eqPos == 0 || eqPos + 1 >= tokens[i].size()) {
            continue;
        }

        std::string key = tokens[i].substr(0, eqPos);
        std::string valStr = tokens[i].substr(eqPos + 1);
        std::transform(key.begin(), key.end(), key.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

        if (key == "TYPE") {
            std::string upperVal = valStr;
            std::transform(upperVal.begin(), upperVal.end(), upperVal.begin(),
                           [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
            if (isPChannelKeyword(upperVal)) {
                params.isNChannel = false;
            } else if (isNChannelKeyword(upperVal)) {
                params.isNChannel = true;
            } else {
                params.isNChannel = (evaluateExpression(valStr) >= 0.0);
            }
            continue;
        }

        double val = evaluateExpression(valStr);
        // Forward every key=value pair directly to BSIM-CMG 112.1.0 OSDI parameter table
        params.rawOverrides[key] = val;

        // Synchronize Phase-1 built-in fallback struct fields
        if      (key == "L")       params.L       = val;
        else if (key == "TFIN")    params.TFIN    = val;
        else if (key == "HFIN")    params.HFIN    = val;
        else if (key == "WSHEET")  params.WSHEET  = val;
        else if (key == "NFIN")    params.NFIN    = static_cast<int>(std::max(1.0, val));
        else if (key == "EOT")     params.EOT     = val;
        else if (key == "VTH0")    params.VTH0    = val;
        else if (key == "NFACTOR") params.NFACTOR = val;
        else if (key == "ETA0")    params.ETA0    = val;
        else if (key == "DVT0")    params.DVT0    = val;
        else if (key == "U0")      params.U0      = val;
        else if (key == "VSAT")    params.VSAT    = val;
        else if (key == "PCLM")    params.PCLM    = val;
        else if (key == "DELTA")   params.DELTA   = val;
        else if (key == "CGS0")    params.CGS0       = val;
        else if (key == "CGD0")    params.CGD0       = val;
        else if (key == "CJD")     params.CJD        = val;
        else if (key == "CJS")     params.CJS        = val;
        else if (key == "CJSW")    params.CJSW       = val;
        else if (key == "PB" || key == "VJ") params.PB = val;
        else if (key == "MJ")      params.MJ         = val;
        else if (key == "MJSW")    params.MJSW       = val;
        else if (key == "FC")      params.FC         = val;
    }
}


// ==========================================================================
// PASS 2: RECURSIVE SUB-CIRCUIT BLOCKS FLATTENING LAYERS
// ==========================================================================
void FileParser::flattenSubcircuitInstance(
    const std::string& instanceName,
    const std::string& subcircuitTypeName,
    const std::vector<std::string>& actualNodes,
    const std::string& hierarchicalPrefix,
    std::vector<std::vector<std::string>>& globalFlattenedTokens,
    int currentTier
) {
    auto toUpper = [](std::string s) {
        std::transform(s.begin(), s.end(), s.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        return s;
    };

    std::string typeUpper = toUpper(subcircuitTypeName);

    auto it = subcircuitRegistry.find(typeUpper);
    if (it == subcircuitRegistry.end()) {
        throw std::runtime_error("Hierarchical Error: Subcircuit blueprint macro not found: " + subcircuitTypeName);
    }

    const auto& blueprint = it->second;
    if (actualNodes.size() != blueprint.formalPorts.size()) {
        throw std::runtime_error("Terminal mismatch on subcircuit instance '" + instanceName +
                                 "'. Expected " + std::to_string(blueprint.formalPorts.size()) +
                                 " ports, received " + std::to_string(actualNodes.size()));
    }

    std::map<std::string, std::string> portMapping;
    for (size_t i = 0; i < blueprint.formalPorts.size(); ++i) {
        portMapping[toUpper(blueprint.formalPorts.at(i))] = actualNodes.at(i);
    }

    std::string newPrefix = hierarchicalPrefix.empty() ? instanceName : hierarchicalPrefix + ":" + instanceName;

    auto resolveNode = [&](const std::string& rawNode) -> std::string {
        std::string upperNode = toUpper(rawNode);
        auto portIt = portMapping.find(upperNode);
        if (portIt != portMapping.end()) {
            return portIt->second;
        }
        if (upperNode == "0" || upperNode == "GND") {
            return "0";
        }
        return newPrefix + "_" + rawNode;
    };

    for (const auto& lineTokens : blueprint.internalLines) {
        if (lineTokens.empty()) continue;

        std::string upperLineInst = toUpper(lineTokens.front());
        char firstChar = static_cast<char>(std::tolower(static_cast<unsigned char>(lineTokens.front().front())));
        // Treat 'X' lines as nested subcircuits only if they are not XTAL/XFRM/XPLASMA primitives
        if (firstChar == 'x' && !isReservedXPrefixDevice(upperLineInst)) {
            if (lineTokens.size() < 3) {
                throw std::runtime_error("Hierarchical Error: Malformed nested subcircuit call inside " + subcircuitTypeName);
            }

            size_t subNameIdx = findSubcktNameIdx(lineTokens);
            std::string nestedInstance = lineTokens.front();
            std::string nestedType     = lineTokens[subNameIdx];
            int nestedTier             = extractTierOverride(lineTokens, currentTier);

            std::vector<std::string> nestedActualNodes;
            nestedActualNodes.reserve(subNameIdx - 1);
            for (size_t i = 1; i < subNameIdx; ++i) {
                nestedActualNodes.push_back(resolveNode(lineTokens[i]));
            }
            flattenSubcircuitInstance(nestedInstance, nestedType, nestedActualNodes, newPrefix, globalFlattenedTokens, nestedTier);
        } else {
            std::vector<std::string> expandedLine = lineTokens;
            expandedLine.front() = newPrefix + ":" + lineTokens.front();

            size_t nodeCount = 2;

            if (firstChar == 'm') {
                // Dynamically detect if a logic gate keyword appears at index >= 2
                size_t gateIdx = 0;
                for (size_t k = 2; k < lineTokens.size(); ++k) {
                    std::string tokUpper = toUpper(lineTokens.at(k));
                    if (tokUpper == "NOT"  || tokUpper == "AND"  || tokUpper == "OR"   ||
                        tokUpper == "NAND" || tokUpper == "NOR"  || tokUpper == "XOR"  || tokUpper == "XNOR") {
                        gateIdx = k;
                        break;
                    }
                }
                if (gateIdx > 0) {
                    nodeCount = gateIdx - 1; // Supports arbitrary input counts + Out
                } else {
                    auto isKnownModelToken = [&](const std::string& tok) {
                        return tok == "NMOS" || tok == "PMOS" ||
                               tok.find("FINFET") != std::string::npos ||
                               tok.find("RIBBON") != std::string::npos ||
                               tok.find("GAA")    != std::string::npos ||
                               modelRegistry.find(tok) != modelRegistry.end();
                    };

                    nodeCount = 3; // Default: Drain Gate Source
                    if (lineTokens.size() >= 6 && lineTokens.at(4).find('=') == std::string::npos) {
                        std::string tok4 = toUpper(lineTokens.at(4));
                        std::string tok5 = toUpper(lineTokens.at(5));
                        // 4 terminals {D, G, S, B} if tok4 is a node (not a model) and tok5 is the model name
                        if (!isKnownModelToken(tok4) && tok5.find('=') == std::string::npos) {
                            nodeCount = 4;
                        }
                    }
                }
            } else if (firstChar == 'q') {
                nodeCount = 3; // Collector Base Emitter
            } else if (firstChar == 'e' || firstChar == 'g' || firstChar == 'o' || firstChar == 'w' || firstChar == 's') {
                nodeCount = 4; // N+ N- NC+ NC- or P1+ P1- P2+ P2-
            }

            if (firstChar == 'k') {
                if (expandedLine.size() > 1) expandedLine[1] = newPrefix + ":" + expandedLine[1];
                if (expandedLine.size() > 2) expandedLine[2] = newPrefix + ":" + expandedLine[2];
            } else {
                for (size_t i = 1; i <= nodeCount && i < expandedLine.size(); ++i) {
                    expandedLine.at(i) = resolveNode(expandedLine.at(i));
                }
            }

            if (firstChar == 'b' && expandedLine.size() > 3) {
                for (size_t k = 3; k < expandedLine.size(); ++k) {
                    std::string& tok = expandedLine[k];
                    std::string rewritten;
                    size_t pos = 0;
                    while (pos < tok.size()) {
                        bool isVFunc = (tok[pos] == 'v' || tok[pos] == 'V') &&
                                       (pos == 0 || !std::isalnum(static_cast<unsigned char>(tok[pos - 1])));
                        if (isVFunc && pos + 1 < tok.size() && tok[pos + 1] == '(') {
                            size_t closeParen = tok.find(')', pos + 2);
                            if (closeParen != std::string::npos) {
                                std::string inner = tok.substr(pos + 2, closeParen - (pos + 2));
                                size_t comma = inner.find(',');
                                if (comma == std::string::npos) {
                                    std::string n1 = inner;
                                    n1.erase(std::remove_if(n1.begin(), n1.end(),
                                                            [](unsigned char c) { return std::isspace(c); }),
                                             n1.end());
                                    rewritten += "V(" + resolveNode(n1) + ")";
                                } else {
                                    std::string n1 = inner.substr(0, comma);
                                    std::string n2 = inner.substr(comma + 1);
                                    n1.erase(std::remove_if(n1.begin(), n1.end(),
                                                            [](unsigned char c) { return std::isspace(c); }),
                                             n1.end());
                                    n2.erase(std::remove_if(n2.begin(), n2.end(),
                                                            [](unsigned char c) { return std::isspace(c); }),
                                             n2.end());
                                    rewritten += "V(" + resolveNode(n1) + "," + resolveNode(n2) + ")";
                                }
                                pos = closeParen + 1;
                                continue;
                            }
                        }
                        rewritten += tok[pos++];
                    }
                    tok = std::move(rewritten);
                }
            }
            instanceTierMap[expandedLine.front()] = currentTier;
            globalFlattenedTokens.push_back(std::move(expandedLine));
        }
    }
}

void FileParser::parseNetlistFile(const std::string& filename, Netlist& netlist) {
    std::vector<std::vector<std::string>> primaryTokens;
    SubcircuitBlueprint* currentSubcircuitScope = nullptr;

    // -----------------------------------------------------------------
    // PASS 1: EXPAND .INCLUDE / .LIB CORNERS, MERGE '+', & EXTRACT .SUBCKT
    // -----------------------------------------------------------------
    std::vector<std::string> logicalLines;
    collectExpandedLines(filename, "", logicalLines, 0);

    struct ConditionalFrame {
        bool parentActive = true;
        bool currentBranchActive = false;
        bool anyBranchTaken = false;
    };
    std::vector<ConditionalFrame> condStack;
    auto isCondActive = [&condStack]() {
        return condStack.empty() || condStack.back().currentBranchActive;
    };

    for (const auto& logicalLine : logicalLines) {
        std::stringstream ss(logicalLine);
        std::string token;
        std::vector<std::string> tokens;
        while (ss >> token) {
            tokens.push_back(token);
        }

        if (tokens.empty()) continue;

        std::string cmdName = tokens.front();
        std::transform(cmdName.begin(), cmdName.end(), cmdName.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

        // Handle .IF / .ELSEIF / .ELSE / .ENDIF blocks
        if (cmdName == ".IF" || cmdName.rfind(".IF(", 0) == 0) {
            std::string expr = logicalLine.substr(logicalLine.find_first_of(" \t("));
            bool parentOk = isCondActive();
            bool condTrue = parentOk && evaluateCondition(expr);
            condStack.push_back(ConditionalFrame{parentOk, condTrue, condTrue});
            continue;
        }
        else if (cmdName == ".ELSEIF" || cmdName.rfind(".ELSEIF(", 0) == 0) {
            if (condStack.empty()) {
                throw std::runtime_error("Syntax Error: .ELSEIF without matching .IF");
            }
            auto& top = condStack.back();
            std::string expr = logicalLine.substr(logicalLine.find_first_of(" \t("));
            if (top.parentActive && !top.anyBranchTaken && evaluateCondition(expr)) {
                top.currentBranchActive = true;
                top.anyBranchTaken = true;
            } else {
                top.currentBranchActive = false;
            }
            continue;
        }
        else if (cmdName == ".ELSE") {
            if (condStack.empty()) {
                throw std::runtime_error("Syntax Error: .ELSE without matching .IF");
            }
            auto& top = condStack.back();
            top.currentBranchActive = (top.parentActive && !top.anyBranchTaken);
            if (top.currentBranchActive) top.anyBranchTaken = true;
            continue;
        }
        else if (cmdName == ".ENDIF") {
            if (condStack.empty()) {
                throw std::runtime_error("Syntax Error: .ENDIF without matching .IF");
            }
            condStack.pop_back();
            continue;
        }

        // Skip statements inside inactive .IF / .ELSEIF / .ELSE branches
        if (!isCondActive()) {
            continue;
        }

        if (cmdName == ".SUBCKT") {
            if (tokens.size() < 3) {
                throw std::runtime_error("Malformed .SUBCKT description format.");
            }
            std::string subName = tokens.at(1);
            std::transform(subName.begin(), subName.end(), subName.begin(),
                           [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

            SubcircuitBlueprint blueprint;
            blueprint.name = subName;
            for (size_t i = 2; i < tokens.size(); ++i) {
                std::string tokUpper = tokens.at(i);
                std::transform(tokUpper.begin(), tokUpper.end(), tokUpper.begin(),
                               [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                if (tokUpper == "PARAMS:" || tokUpper == "PARAMS" || tokUpper.find('=') != std::string::npos) {
                    break;
                }
                blueprint.formalPorts.push_back(tokens.at(i));
            }

            subcircuitRegistry[subName] = blueprint;
            currentSubcircuitScope = &subcircuitRegistry[subName];

        }
        else if (cmdName == ".ENDS") {
            currentSubcircuitScope = nullptr;
        }
        else if (currentSubcircuitScope != nullptr) {
            currentSubcircuitScope->internalLines.push_back(tokens);
        }
        else if (cmdName == ".PARAM") {
            parseParamDirective(tokens);
        }
        else if (cmdName == ".MODEL") {
            parseModelDirective(tokens);
        }
        else {
            primaryTokens.push_back(tokens);
        }
    }

    instanceTierMap.clear();

    // -----------------------------------------------------------------
    // PASS 2: COMPUTE HIERARCHICAL FLATTENING
    // -----------------------------------------------------------------
    std::vector<std::vector<std::string>> fullyFlattenedTokens;

    for (const auto& tokens : primaryTokens) {
        if (tokens.empty()) continue;
        std::string upperTopInst = tokens.front();
        std::transform(upperTopInst.begin(), upperTopInst.end(), upperTopInst.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

        char firstChar = static_cast<char>(std::tolower(static_cast<unsigned char>(tokens.front().front())));
        // Treat 'X' lines as hierarchical subcircuits only if they are not XTAL/XFRM/XPLASMA primitives
        if (firstChar == 'x' && !isReservedXPrefixDevice(upperTopInst)) {
            if (tokens.size() < 3) {
                throw std::runtime_error("Malformed subcircuit call instance (X-card) configuration.");
            }

            size_t subNameIdx = findSubcktNameIdx(tokens);
            std::string instanceName       = tokens.front();
            std::string subcircuitTypeName = tokens[subNameIdx];
            int rootTier                   = extractTierOverride(tokens, 0);

            std::vector<std::string> actualNodes;
            actualNodes.reserve(subNameIdx - 1);
            for (size_t i = 1; i < subNameIdx; ++i) {
                actualNodes.push_back(tokens[i]);
            }

            flattenSubcircuitInstance(instanceName, subcircuitTypeName, actualNodes, "", fullyFlattenedTokens, rootTier);
        } else {
            int topTier = extractTierOverride(tokens, 0);
            if (topTier > 0) {
                instanceTierMap[tokens.front()] = topTier;
            }
            fullyFlattenedTokens.push_back(tokens);
        }
    }

    // -----------------------------------------------------------------
    // PASS 3: DUALLY MATCHED MOSFET / BSIM-CMG / GATE & BJT CONSTRUCTORS
    // -----------------------------------------------------------------
    struct DeferredMutualK {
        std::string name;
        std::string l1Name;
        std::string l2Name;
        double kVal = 0.0;
    };
    std::vector<DeferredMutualK> deferredMutualCards;
    for (const auto& tokens : fullyFlattenedTokens) {
        if (tokens.empty()) continue;

        std::string compName = tokens.front();
        // Extract primitive name after the last ':' hierarchy separator (e.g., "X_STAGE1:E_AMP" -> "E_AMP")
        size_t lastColon = compName.rfind(':');
        std::string leafName = (lastColon != std::string::npos && lastColon + 1 < compName.size())
                                   ? compName.substr(lastColon + 1)
                                   : compName;
        char compTypeIndicator = static_cast<char>(std::tolower(static_cast<unsigned char>(leafName.front())));

        try {
            // =================================================================
            // SIMULATION & PDK DIRECTIVES: .PARAM, .MODEL, .OP, .DC, .AC, .TRAN
            // =================================================================
            if (compTypeIndicator == '.') {
                std::string directive = compName;
                std::transform(directive.begin(), directive.end(), directive.begin(),
                               [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
		if (directive == ".TEMP" && tokens.size() >= 2) {
		    size_t tempIdx = 1;
                    double tempC = evaluateExpression(extractBracedExpr(tokens, tempIdx));
                    netlist.setTemperatureCelsius(tempC);
		} else if (directive == ".TSV" && tokens.size() >= 3) {
                    // Dot-prefixed vertical TSV interconnect: .TSV TierA_Net TierB_Net [R=...] [L=...] [C=...]
                    std::vector<NetNode> endNodes = parseNodes(tokens, 2, netlist);
                    double rTsv = 0.035, lTsv = 12e-12, cOx = 45e-15;
                    for (size_t k = 3; k < tokens.size(); ++k) {
                        size_t eq = tokens[k].find('=');
                        if (eq == std::string::npos) continue;
                        std::string key = tokens[k].substr(0, eq);
                        std::transform(key.begin(), key.end(), key.begin(),
                                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                        double val = evaluateExpression(tokens[k].substr(eq + 1));
                        if      (key == "R" || key == "RTSV") rTsv = std::max(1e-6, val);
                        else if (key == "L" || key == "LTSV") lTsv = std::max(0.0,  val);
                        else if (key == "C" || key == "COX")  cOx  = std::max(0.0,  val);
                    }
                    std::string tsvUid = "TSV_" + std::to_string(endNodes[0].id) + "_" + std::to_string(endNodes[1].id);
                    NetNode midNode = getOrAssignNode(tsvUid + "_MID", netlist);
                    netlist.addComponent(std::make_shared<Resistor>(tsvUid + "_R", std::vector<NetNode>{endNodes[0], midNode}, rTsv));
                    if (lTsv > 0.0) {
                        netlist.addComponent(std::make_shared<Inductor>(tsvUid + "_L", std::vector<NetNode>{midNode, endNodes[1]}, lTsv));
                    } else {
                        netlist.addComponent(std::make_shared<Resistor>(tsvUid + "_LSHORT", std::vector<NetNode>{midNode, endNodes[1]}, 1e-6));
                    }
                    if (cOx > 0.0) {
                        netlist.addComponent(std::make_shared<Capacitor>(tsvUid + "_C1", std::vector<NetNode>{endNodes[0], NetNode{0}}, 0.5 * cOx));
                        netlist.addComponent(std::make_shared<Capacitor>(tsvUid + "_C2", std::vector<NetNode>{endNodes[1], NetNode{0}}, 0.5 * cOx));
                    }
		} else if (directive == ".PSS" && tokens.size() >= 2) {
                    // Syntax: .PSS <f0_Hz> [tstab]
                    AnalysisDirective cmd;
                    cmd.kind = AnalysisDirective::Kind::PSS;
                    size_t fIdx = 1;
                    cmd.pssFundFreq = evaluateExpression(extractBracedExpr(tokens, fIdx));
                    if (tokens.size() >= 3) {
                        size_t tIdx = 2;
                        cmd.pssStabTime = evaluateExpression(extractBracedExpr(tokens, tIdx));
                    }
                    netlist.addAnalysisDirective(cmd);
		} else if (directive == ".PNOISE" && tokens.size() >= 6) {
                    // Syntax: .PNOISE V(outPos [, outNeg]) DEC|OCT|LIN pts fstart fstop [maxsideband]
                    AnalysisDirective cmd;
                    cmd.kind = AnalysisDirective::Kind::PNOISE;

                    size_t cursor = 1;
                    std::string outSpec = tokens.at(cursor++);
                    while (outSpec.find('(') != std::string::npos &&
                           outSpec.find(')') == std::string::npos &&
                           cursor < tokens.size()) {
                        outSpec += tokens.at(cursor++);
                    }

                    size_t lParen = outSpec.find('(');
                    size_t rParen = outSpec.rfind(')');
                    if (lParen != std::string::npos && rParen != std::string::npos && rParen > lParen) {
                        std::string inside = outSpec.substr(lParen + 1, rParen - lParen - 1);
                        size_t commaPos = inside.find(',');
                        if (commaPos != std::string::npos) {
                            std::string posStr = inside.substr(0, commaPos);
                            std::string negStr = inside.substr(commaPos + 1);
                            posStr.erase(std::remove_if(posStr.begin(), posStr.end(), ::isspace), posStr.end());
                            negStr.erase(std::remove_if(negStr.begin(), negStr.end(), ::isspace), negStr.end());
                            cmd.noiseOutPos = getOrAssignNode(posStr, netlist);
                            cmd.noiseOutNeg = getOrAssignNode(negStr, netlist);
                        } else {
                            inside.erase(std::remove_if(inside.begin(), inside.end(), ::isspace), inside.end());
                            cmd.noiseOutPos = getOrAssignNode(inside, netlist);
                            cmd.noiseOutNeg = NetNode{0};
                        }
                    }

                    if (cursor + 3 < tokens.size()) {
                        std::string scale = tokens.at(cursor++);
                        std::transform(scale.begin(), scale.end(), scale.begin(),
                                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                        cmd.acScaleType = scale;

                        int pts = std::max(2, static_cast<int>(std::round(evaluateExpression(extractBracedExpr(tokens, cursor)))));
                        cmd.acStartFreq = std::max(1e-3, evaluateExpression(extractBracedExpr(tokens, cursor)));
                        cmd.acStopFreq  = std::max(cmd.acStartFreq, evaluateExpression(extractBracedExpr(tokens, cursor)));

                        if (scale == "DEC") {
                            double decades = std::max(1.0, std::log10(cmd.acStopFreq / cmd.acStartFreq));
                            cmd.acPoints = static_cast<int>(std::round(pts * decades)) + 1;
                        } else if (scale == "OCT") {
                            double octaves = std::max(1.0, std::log2(cmd.acStopFreq / cmd.acStartFreq));
                            cmd.acPoints = static_cast<int>(std::round(pts * octaves)) + 1;
                        } else {
                            cmd.acPoints = pts;
                        }

                        if (cursor < tokens.size()) {
                            cmd.pnoiseMaxSideband = std::max(1, static_cast<int>(std::round(evaluateExpression(extractBracedExpr(tokens, cursor)))));
                        }
                        netlist.addAnalysisDirective(cmd);
                    }
		} else if (directive == ".HB" && tokens.size() >= 2) {
                    // Syntax: .HB <fundamental_freq_Hz> [num_harmonics]
                    AnalysisDirective cmd;
                    cmd.kind = AnalysisDirective::Kind::HB;
                    size_t fIdx = 1;
                    cmd.hbFundFreq = evaluateExpression(extractBracedExpr(tokens, fIdx));
                    if (tokens.size() >= 3) {
                        size_t hIdx = 2;
                        cmd.hbHarmonics = std::max(1, static_cast<int>(std::round(evaluateExpression(extractBracedExpr(tokens, hIdx)))));
                    } else {
                        cmd.hbHarmonics = 7;
                    }
                    netlist.addAnalysisDirective(cmd);
		} else if (directive == ".NOISE" && tokens.size() >= 6) {
                    // Syntax: .NOISE V(outPos [, outNeg]) inputSource DEC|OCT|LIN pts fstart fstop
                    AnalysisDirective cmd;
                    cmd.kind = AnalysisDirective::Kind::NOISE;

                    // Merge V(...) tokens if spaces appear inside parentheses, e.g., V(out+ , out-)
                    size_t cursor = 1;
                    std::string outSpec = tokens.at(cursor++);
                    while (outSpec.find('(') != std::string::npos &&
                           outSpec.find(')') == std::string::npos &&
                           cursor < tokens.size()) {
                        outSpec += tokens.at(cursor++);
                    }

                    // Extract node name(s) inside V(...)
                    size_t lParen = outSpec.find('(');
                    size_t rParen = outSpec.rfind(')');
                    if (lParen != std::string::npos && rParen != std::string::npos && rParen > lParen) {
                        std::string inside = outSpec.substr(lParen + 1, rParen - lParen - 1);
                        size_t commaPos = inside.find(',');
                        if (commaPos != std::string::npos) {
                            std::string posStr = inside.substr(0, commaPos);
                            std::string negStr = inside.substr(commaPos + 1);
                            posStr.erase(std::remove_if(posStr.begin(), posStr.end(), ::isspace), posStr.end());
                            negStr.erase(std::remove_if(negStr.begin(), negStr.end(), ::isspace), negStr.end());
                            cmd.noiseOutPos = getOrAssignNode(posStr, netlist);
                            cmd.noiseOutNeg = getOrAssignNode(negStr, netlist);
                        } else {
                            inside.erase(std::remove_if(inside.begin(), inside.end(), ::isspace), inside.end());
                            cmd.noiseOutPos = getOrAssignNode(inside, netlist);
                            cmd.noiseOutNeg = NetNode{0}; // Ground reference
                        }
                    }

                    if (cursor + 4 < tokens.size()) {
                        cmd.noiseInputSource = tokens.at(cursor++);

                        std::string scale = tokens.at(cursor++);
                        std::transform(scale.begin(), scale.end(), scale.begin(),
                                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                        cmd.acScaleType = scale;

                        int pts = std::max(2, static_cast<int>(evaluateExpression(extractBracedExpr(tokens, cursor))));
                        cmd.acStartFreq = std::max(1e-3, evaluateExpression(extractBracedExpr(tokens, cursor)));
                        cmd.acStopFreq  = std::max(cmd.acStartFreq, evaluateExpression(extractBracedExpr(tokens, cursor)));

                        if (scale == "DEC") {
                            double decades = std::max(1.0, std::log10(cmd.acStopFreq / cmd.acStartFreq));
                            cmd.acPoints = static_cast<int>(std::round(pts * decades)) + 1;
                        } else if (scale == "OCT") {
                            double octaves = std::max(1.0, std::log2(cmd.acStopFreq / cmd.acStartFreq));
                            cmd.acPoints = static_cast<int>(std::round(pts * octaves)) + 1;
                        } else {
                            cmd.acPoints = pts;
                        }

                        netlist.addAnalysisDirective(cmd);
                    }
                } else if (directive == ".OP") {
                    AnalysisDirective cmd;
                    cmd.kind = AnalysisDirective::Kind::DC_OP;
                    netlist.addAnalysisDirective(cmd);
                } else if (directive == ".DC" && tokens.size() >= 5) {
                    AnalysisDirective cmd;
                    cmd.kind = AnalysisDirective::Kind::DC_SWEEP;
                    cmd.dcSourceName = tokens.at(1);
                    cmd.dcStart = parseValue(tokens.at(2));
                    cmd.dcStop  = parseValue(tokens.at(3));
                    cmd.dcStep  = parseValue(tokens.at(4));
                    netlist.addAnalysisDirective(cmd);
                } else if (directive == ".AC" && tokens.size() >= 5) {
                    AnalysisDirective cmd;
                    cmd.kind = AnalysisDirective::Kind::AC_SWEEP;
                    std::string scale = tokens.at(1);
                    std::transform(scale.begin(), scale.end(), scale.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                    cmd.acScaleType = scale;
                    int pts = std::max(2, static_cast<int>(parseValue(tokens.at(2))));
                    cmd.acStartFreq = std::max(1e-3, parseValue(tokens.at(3)));
                    cmd.acStopFreq  = std::max(cmd.acStartFreq, parseValue(tokens.at(4)));

                    if (scale == "DEC") {
                        double decades = std::max(1.0, std::log10(cmd.acStopFreq / cmd.acStartFreq));
                        cmd.acPoints = static_cast<int>(std::round(pts * decades)) + 1;
                    } else if (scale == "OCT") {
                        double octaves = std::max(1.0, std::log2(cmd.acStopFreq / cmd.acStartFreq));
                        cmd.acPoints = static_cast<int>(std::round(pts * octaves)) + 1;
                    } else {
                        cmd.acPoints = pts;
                    }
                    netlist.addAnalysisDirective(cmd);
                } else if (directive == ".TRAN" && tokens.size() >= 3) {
                    AnalysisDirective cmd;
                    cmd.kind = AnalysisDirective::Kind::TRANSIENT;
                    cmd.tranStep = std::max(1e-15, parseValue(tokens.at(1)));
                    cmd.tranStop = std::max(cmd.tranStep, parseValue(tokens.at(2)));

                    // Parse optional numeric timing parameters and the UIC flag in any order
                    size_t numericArgIdx = 0;
                    for (size_t k = 3; k < tokens.size(); ++k) {
                        std::string optUpper = tokens.at(k);
                        std::transform(optUpper.begin(), optUpper.end(), optUpper.begin(),
                                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                        if (optUpper == "UIC") {
                            cmd.useInitialConditions = true;
                        } else {
                            double val = evaluateExpression(optUpper);
                            if (numericArgIdx == 0)      cmd.tranStart = std::max(0.0, val);
                            else if (numericArgIdx == 1) cmd.tranMaxDt = std::max(cmd.tranStep, val);
                            ++numericArgIdx;
                        }
                    }
                    netlist.addAnalysisDirective(cmd);
		} else if (directive == ".STEP" && tokens.size() >= 5) {
		    // Syntax:
		    //   .STEP PARAM <Name> <Start> <Stop> <Step>
		    //   .STEP TEMP <Start> <Stop> <Step>
		    StepDirective stepCmd;
		    stepCmd.active = true;

		    std::string mode = tokens[1];
		    std::transform(mode.begin(), mode.end(), mode.begin(),
				   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

		    if (mode == "PARAM" && tokens.size() >= 6) {
			stepCmd.isTempSweep = false;
			stepCmd.paramName = tokens[2];
			std::transform(stepCmd.paramName.begin(), stepCmd.paramName.end(), stepCmd.paramName.begin(),
				       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
			stepCmd.startVal = evaluateExpression(tokens[3]);
			stepCmd.stopVal  = evaluateExpression(tokens[4]);
			stepCmd.stepVal  = std::abs(evaluateExpression(tokens[5]));
			netlist.setStepDirective(stepCmd);
		    } else if (mode == "TEMP") {
			stepCmd.isTempSweep = true;
			stepCmd.paramName = "TEMP";
			stepCmd.startVal = evaluateExpression(tokens[2]);
			stepCmd.stopVal  = evaluateExpression(tokens[3]);
			stepCmd.stepVal  = std::abs(evaluateExpression(tokens[4]));
			netlist.setStepDirective(stepCmd);
		    }
		} else if ((directive == ".MEASURE" || directive == ".MEAS") && tokens.size() >= 4) {
                    // Supported SPICE syntaxes:
                    //   .MEASURE TRAN tpd_hl TRIG V(in) VAL=0.9 RISE=1 TARG V(out) VAL=0.9 FALL=1
                    //   .MEASURE TRAN slew_r TRIG V(out) VAL=0.2 RISE=1 TARG V(out) VAL=1.6 RISE=1
                    //   .MEASURE TRAN i_avg AVG I(VDD) FROM=2n TO=20n
                    //   .MEASURE TRAN v_max MAX V(out) FROM=0 TO=10n
                    //   .MEASURE AC bw_3db WHEN VDB(out)=-3.0
                    auto toUp = [](std::string s) {
                        std::transform(s.begin(), s.end(), s.begin(),
                                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                        return s;
                    };

                    MeasureDirective m;
                    std::string domStr = toUp(tokens[1]);
                    size_t nameIdx = 2;
                    if (domStr == "TRAN")      m.domain = MeasureDirective::Domain::TRAN;
                    else if (domStr == "AC")   m.domain = MeasureDirective::Domain::AC;
                    else if (domStr == "DC")   m.domain = MeasureDirective::Domain::DC;
                    else {
                        // Default to TRAN if domain keyword was omitted
                        m.domain = MeasureDirective::Domain::TRAN;
                        nameIdx = 1;
                    }

                    if (nameIdx >= tokens.size()) continue;
                    m.measureName = tokens[nameIdx];

                    // Helper to parse V(a), V(a,b), VDB(a), or I(Vsrc)
                    auto bindSignalSpec = [&](const std::string& rawSpec,
                                              NetNode& outP, NetNode& outN,
                                              bool& outIsCurr, std::string& outSrcName,
                                              bool& outIsDb) {
                        std::string up = toUp(rawSpec);
                        outIsCurr = false;
                        outIsDb = (up.rfind("VDB(", 0) == 0);
                        size_t lp = rawSpec.find('(');
                        size_t rp = rawSpec.rfind(')');
                        if (lp == std::string::npos || rp == std::string::npos || rp <= lp) return;

                        std::string inside = rawSpec.substr(lp + 1, rp - lp - 1);
                        inside.erase(std::remove_if(inside.begin(), inside.end(), ::isspace), inside.end());

                        if (up.rfind("I(", 0) == 0) {
                            outIsCurr = true;
                            outSrcName = inside;
                        } else {
                            size_t comma = inside.find(',');
                            if (comma == std::string::npos) {
                                outP = getOrAssignNode(inside, netlist);
                                outN = NetNode{0};
                            } else {
                                outP = getOrAssignNode(inside.substr(0, comma), netlist);
                                outN = getOrAssignNode(inside.substr(comma + 1), netlist);
                            }
                        }
                    };

                    for (size_t k = nameIdx + 1; k < tokens.size(); ++k) {
                        std::string kw = toUp(tokens[k]);

                        if (kw == "TRIG" && k + 1 < tokens.size()) {
                            m.func = MeasureDirective::Func::TRIG_TARG;
                            m.trigExpr = tokens[++k];
                            bindSignalSpec(m.trigExpr, m.trigPos, m.trigNeg,
                                           m.isCurrentMeasure, m.currentSourceName, m.isDbMagnitude);
                            while (k + 1 < tokens.size()) {
                                std::string sub = toUp(tokens[k + 1]);
                                if (sub == "TARG" || sub == "FROM" || sub == "TO") break;
                                ++k;
                                size_t eq = sub.find('=');
                                if (eq != std::string::npos) {
                                    std::string key = sub.substr(0, eq);
                                    double val = evaluateExpression(tokens[k].substr(eq + 1));
                                    if (key == "VAL")        m.trigVal = val;
                                    else if (key == "RISE")  { m.trigEdge =  1; m.trigOccurrence = std::max(1, (int)val); }
                                    else if (key == "FALL")  { m.trigEdge = -1; m.trigOccurrence = std::max(1, (int)val); }
                                    else if (key == "CROSS") { m.trigEdge =  0; m.trigOccurrence = std::max(1, (int)val); }
                                }
                            }
                        } else if (kw == "TARG" && k + 1 < tokens.size()) {
                            m.targExpr = tokens[++k];
                            bool dummyCurr = false, dummyDb = false;
                            std::string dummySrc;
                            bindSignalSpec(m.targExpr, m.targPos, m.targNeg, dummyCurr, dummySrc, dummyDb);
                            while (k + 1 < tokens.size()) {
                                std::string sub = toUp(tokens[k + 1]);
                                if (sub == "FROM" || sub == "TO") break;
                                ++k;
                                size_t eq = sub.find('=');
                                if (eq != std::string::npos) {
                                    std::string key = sub.substr(0, eq);
                                    double val = evaluateExpression(tokens[k].substr(eq + 1));
                                    if (key == "VAL")        m.targVal = val;
                                    else if (key == "RISE")  { m.targEdge =  1; m.targOccurrence = std::max(1, (int)val); }
                                    else if (key == "FALL")  { m.targEdge = -1; m.targOccurrence = std::max(1, (int)val); }
                                    else if (key == "CROSS") { m.targEdge =  0; m.targOccurrence = std::max(1, (int)val); }
                                }
                            }
                        } else if ((kw == "AVG" || kw == "RMS" || kw == "MAX" || kw == "MIN" || kw == "PP") &&
                                   k + 1 < tokens.size()) {
                            if (kw == "AVG")      m.func = MeasureDirective::Func::AVG;
                            else if (kw == "RMS") m.func = MeasureDirective::Func::RMS;
                            else if (kw == "MAX") m.func = MeasureDirective::Func::MAX;
                            else if (kw == "MIN") m.func = MeasureDirective::Func::MIN;
                            else                  m.func = MeasureDirective::Func::PP;

                            m.targetExpr = tokens[++k];
                            bindSignalSpec(m.targetExpr, m.targetPos, m.targetNeg,
                                           m.isCurrentMeasure, m.currentSourceName, m.isDbMagnitude);
                        } else if (kw == "WHEN" && k + 1 < tokens.size()) {
                            m.func = MeasureDirective::Func::WHEN;
                            std::string cond = tokens[++k];
                            size_t eq = cond.find('=');
                            if (eq != std::string::npos) {
                                m.targetExpr = cond.substr(0, eq);
                                m.whenVal = evaluateExpression(cond.substr(eq + 1));
                                bindSignalSpec(m.targetExpr, m.targetPos, m.targetNeg,
                                               m.isCurrentMeasure, m.currentSourceName, m.isDbMagnitude);
                            }
                        } else if (kw.rfind("FROM=", 0) == 0) {
                            m.fromVal = evaluateExpression(tokens[k].substr(5));
                        } else if (kw.rfind("TO=", 0) == 0) {
                            m.toVal = evaluateExpression(tokens[k].substr(3));
                        }
                    }

                    netlist.addMeasureDirective(m);
                }
            }
            // =================================================================
            // EMERGING 2-TERMINAL eNVM CELLS (MRAM / RERAM):
            //   R_M1 N1 N2 MRAM [RP=2.5k TMR=1.8 IC0=45u MAG=-1]
            //   R_R1 N1 N2 RERAM [GMIN=0.2n GMAX=1.8n VSET=0.9 VRESET=-0.85 GAP=1.5n]
            // =================================================================
            std::string tok3Upper = (tokens.size() >= 4) ? tokens[3] : "";
            std::transform(tok3Upper.begin(), tok3Upper.end(), tok3Upper.begin(),
                           [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
            std::string tok4Upper = (tokens.size() >= 5) ? tokens[4] : "";
            std::transform(tok4Upper.begin(), tok4Upper.end(), tok4Upper.begin(),
                           [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

            // Resolve .MODEL type if a model card was referenced
            std::string resolvedModType3 = tok3Upper;
            if (const auto* m3 = resolveModelBin(tok3Upper)) resolvedModType3 = m3->modelType;
            std::string resolvedModType4 = tok4Upper;
            if (const auto* m4 = resolveModelBin(tok4Upper)) resolvedModType4 = m4->modelType;

            if ((compTypeIndicator == 'r' || compTypeIndicator == 'n' || compTypeIndicator == 'y') &&
                tokens.size() >= 4 && isEmergingTwoTerminalKeyword(resolvedModType3))
            {
                std::vector<NetNode> endNodes = parseNodes(tokens, 2, netlist);
                std::map<std::string, double> kvMap;
                if (const auto* m3 = resolveModelBin(tok3Upper)) kvMap = m3->parameters;

                for (size_t k = 4; k < tokens.size(); ) {
                    std::string tok = extractBracedExpr(tokens, k);
                    size_t eq = tok.find('=');
                    if (eq == std::string::npos) continue;
                    std::string key = tok.substr(0, eq);
                    std::transform(key.begin(), key.end(), key.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                    kvMap[key] = evaluateExpression(tok.substr(eq + 1));
                }
                if (resolvedModType3 == "MRAM" || resolvedModType3 == "STTMRAM") {
                    MramParams mp;
                    if (kvMap.count("RP"))   mp.rParallel  = std::max(10.0, kvMap["RP"]);
                    if (kvMap.count("TMR"))  mp.tmrRatio   = std::max(0.0, kvMap["TMR"]);
                    if (kvMap.count("VH"))   mp.vHalfTmr   = std::max(0.05, kvMap["VH"]);
                    if (kvMap.count("IC0"))  mp.ic0        = std::max(1e-9, kvMap["IC0"]);
                    if (kvMap.count("TAU"))  mp.tauSwitch  = std::max(1e-12, kvMap["TAU"]);
                    if (kvMap.count("MAG"))  mp.initialMag = std::max(-1.0, std::min(1.0, kvMap["MAG"]));
                    netlist.addComponent(std::make_shared<MramCell>(compName, endNodes, mp));
                } else if (resolvedModType3 == "MEMRISTOR" || resolvedModType3 == "HPMEMRISTOR" ||
                           resolvedModType3 == "VTEAM"     || resolvedModType3 == "YAKOPCIC") {
                    MemristorParams mp;
                    if (resolvedModType3 == "VTEAM")         mp.modelKind = MemristorModelKind::VTEAM;
                    else if (resolvedModType3 == "YAKOPCIC") mp.modelKind = MemristorModelKind::YAKOPCIC;

                    // Shared & HP TiO2 parameters
                    if (kvMap.count("RON"))      mp.rOn          = std::max(1.0, kvMap["RON"]);
                    if (kvMap.count("ROFF"))     mp.rOff         = std::max(mp.rOn, kvMap["ROFF"]);
                    if (kvMap.count("DFILM"))    mp.dFilm        = std::max(1e-9, kvMap["DFILM"]);
                    if (kvMap.count("MUV"))      mp.muV          = std::max(1e-18, kvMap["MUV"]);
                    if (kvMap.count("P"))        mp.windowOrderP = std::max(1, static_cast<int>(std::round(kvMap["P"])));
                    if (kvMap.count("X0"))       mp.initialX     = std::max(0.0, std::min(1.0, kvMap["X0"]));

                    // VTEAM parameters
                    if (kvMap.count("VON"))      mp.vOn          = kvMap["VON"];
                    if (kvMap.count("VOFF"))     mp.vOff         = kvMap["VOFF"];
                    if (kvMap.count("KON"))      mp.kOn          = kvMap["KON"];
                    if (kvMap.count("KOFF"))     mp.kOff         = kvMap["KOFF"];
                    if (kvMap.count("ALPHAON"))  mp.alphaOn      = kvMap["ALPHAON"];
                    if (kvMap.count("ALPHAOFF")) mp.alphaOff     = kvMap["ALPHAOFF"];
                    if (kvMap.count("EXPIV"))    mp.vteamExpIv   = (kvMap["EXPIV"] > 0.5);

                    // Yakopcic parameters
                    if (kvMap.count("A1"))       mp.a1           = kvMap["A1"];
                    if (kvMap.count("A2"))       mp.a2           = kvMap["A2"];
                    if (kvMap.count("B"))        mp.bSinh        = kvMap["B"];
                    if (kvMap.count("VP"))       mp.vp           = kvMap["VP"];
                    if (kvMap.count("VN"))       mp.vn           = kvMap["VN"];
                    if (kvMap.count("AP"))       mp.ap           = kvMap["AP"];
                    if (kvMap.count("AN"))       mp.an           = kvMap["AN"];
                    if (kvMap.count("XP"))       mp.xp           = kvMap["XP"];
                    if (kvMap.count("XN"))       mp.xn           = kvMap["XN"];
                    if (kvMap.count("ALPHAP"))   mp.alphap       = kvMap["ALPHAP"];
                    if (kvMap.count("ALPHAN"))   mp.alphan       = kvMap["ALPHAN"];

                    netlist.addComponent(std::make_shared<MemristorCell>(compName, endNodes, mp));
                } else {
                    ReRamParams rp;

                    if (kvMap.count("GMIN"))   rp.gMin       = std::max(0.05e-9, kvMap["GMIN"]);
                    if (kvMap.count("GMAX"))   rp.gMax       = std::max(rp.gMin, kvMap["GMAX"]);
                    if (kvMap.count("G0"))     rp.g0         = std::max(1e-11, kvMap["G0"]);
                    if (kvMap.count("I0"))     rp.i0         = std::max(1e-9, kvMap["I0"]);
                    if (kvMap.count("V0"))     rp.v0         = std::max(0.02, kvMap["V0"]);
                    if (kvMap.count("VSET"))   rp.vSet       = kvMap["VSET"];
                    if (kvMap.count("VRESET")) rp.vReset     = kvMap["VRESET"];
                    if (kvMap.count("VEL0"))   rp.vel0       = std::max(1e-3, kvMap["VEL0"]);
                    if (kvMap.count("GAP"))    rp.initialGap = std::max(rp.gMin, std::min(rp.gMax, kvMap["GAP"]));
                    netlist.addComponent(std::make_shared<ReRamCell>(compName, endNodes, rp));
                }
            }
            // =================================================================
            // EMERGING 4-TERMINAL FETs & FeFETs:
            //   Mname D G S [B] <MOS2|CNTFET|NCFET|FEFET> [W=... L=... ...]
            // =================================================================
            else if (compTypeIndicator == 'm' && tokens.size() >= 4 &&
                     (isEmergingFourTerminalKeyword(resolvedModType4) ||
                      isEmergingFourTerminalKeyword(resolvedModType3)))
            {
                bool hasBodyPin = isEmergingFourTerminalKeyword(resolvedModType4);
                size_t modelTokIdx = hasBodyPin ? 4 : 3;
                std::string rawMod = hasBodyPin ? tok4Upper : tok3Upper;
                std::string effType = hasBodyPin ? resolvedModType4 : resolvedModType3;

                std::vector<NetNode> fetNodes = parseNodes(tokens, hasBodyPin ? 4 : 3, netlist);
                if (fetNodes.size() == 3) fetNodes.push_back(NetNode{0});

                std::map<std::string, double> kvMap;
                if (const auto* mCard = resolveModelBin(rawMod)) kvMap = mCard->parameters;

                for (size_t k = modelTokIdx + 1; k < tokens.size(); ) {
                    std::string tok = extractBracedExpr(tokens, k);
                    size_t eq = tok.find('=');
                    if (eq == std::string::npos) continue;
                    std::string key = tok.substr(0, eq);
                    std::transform(key.begin(), key.end(), key.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                    kvMap[key] = evaluateExpression(tok.substr(eq + 1));
                }

                bool isPChan = (!effType.empty() && effType[0] == 'P');

                if (effType.find("MOS2") != std::string::npos) {
                    Mos2FetParams p;
                    p.isNChannel = !isPChan;
                    if (kvMap.count("W"))    p.W        = std::max(10e-9, kvMap["W"]);
                    if (kvMap.count("L"))    p.L        = std::max(2e-9,  kvMap["L"]);
                    if (kvMap.count("TOX"))  p.tox      = std::max(0.4e-9, kvMap["TOX"]);
                    if (kvMap.count("VTH0")) p.vth0     = std::abs(kvMap["VTH0"]);
                    if (kvMap.count("MU0"))  p.mu0      = std::max(1e-5, kvMap["MU0"]);
                    if (kvMap.count("VSAT")) p.vsat     = std::max(1e3, kvMap["VSAT"]);
                    if (kvMap.count("RC"))   p.rContact = std::max(0.0, kvMap["RC"]);
                    netlist.addComponent(std::make_shared<Mos2Fet>(compName, fetNodes, p));
                } else if (effType.find("CNTFET") != std::string::npos) {
                    CntFetParams p;
                    p.isNChannel = !isPChan;
                    if (kvMap.count("TUBES"))    p.tubes        = std::max(1, static_cast<int>(std::round(kvMap["TUBES"])));
                    if (kvMap.count("NFIN"))     p.tubes        = std::max(1, static_cast<int>(std::round(kvMap["NFIN"])));
                    if (kvMap.count("DIAMETER")) p.diameter     = std::max(0.5e-9, kvMap["DIAMETER"]);
                    if (kvMap.count("PITCH"))    p.pitch        = std::max(1e-9, kvMap["PITCH"]);
                    if (kvMap.count("L"))        p.L            = std::max(2e-9, kvMap["L"]);
                    if (kvMap.count("TOX"))      p.tox          = std::max(0.4e-9, kvMap["TOX"]);
                    if (kvMap.count("BALL"))     p.ballisticEff = std::max(0.05, std::min(1.0, kvMap["BALL"]));
                    netlist.addComponent(std::make_shared<CntFet>(compName, fetNodes, p));
                } else if (effType.find("NCFET") != std::string::npos) {
                    NcFetParams p;
                    p.isNChannel = !isPChan;
                    if (kvMap.count("W"))     p.W       = std::max(10e-9, kvMap["W"]);
                    if (kvMap.count("L"))     p.L       = std::max(2e-9,  kvMap["L"]);
                    if (kvMap.count("TFE"))   p.tFe     = std::max(0.5e-9, kvMap["TFE"]);
                    if (kvMap.count("VTH0"))  p.vth0    = std::abs(kvMap["VTH0"]);
                    if (kvMap.count("KGAIN")) p.kGain   = std::max(1e-6, kvMap["KGAIN"]);
                    netlist.addComponent(std::make_shared<NcFet>(compName, fetNodes, p));
                } else { // FEFET / PFEFET / NFEFET
                    FeFetParams p;
                    p.isNChannel = !isPChan;
                    if (kvMap.count("W"))     p.W            = std::max(10e-9, kvMap["W"]);
                    if (kvMap.count("L"))     p.L            = std::max(2e-9,  kvMap["L"]);
                    if (kvMap.count("VTH0"))  p.vthCenter    = std::abs(kvMap["VTH0"]);
                    if (kvMap.count("MW"))    p.memoryWindow = std::max(0.05, kvMap["MW"]);
                    if (kvMap.count("VC"))    p.vCoercive    = std::max(0.1, kvMap["VC"]);
                    if (kvMap.count("TAU"))   p.tauPol       = std::max(1e-12, kvMap["TAU"]);
                    if (kvMap.count("POL"))   p.initialPol   = std::max(-1.0, std::min(1.0, kvMap["POL"]));
                    netlist.addComponent(std::make_shared<FeFetCell>(compName, fetNodes, p));
                }
            }
	    // =================================================================
            // RESISTOR PARSING: Rname N1 N2 Value_or_{Expr} [TC1=val_or_{Expr}]
            // =================================================================
            else if (compTypeIndicator == 'r' && tokens.size() >= 4) {
                std::vector<NetNode> nodes = parseNodes(tokens, 2, netlist);
                size_t valIdx = 3;
                double val = evaluateExpression(extractBracedExpr(tokens, valIdx));

                auto resistor = std::make_shared<Resistor>(compName, nodes, val);

                // Parse optional trailing parameters (e.g., TC1=3.9e-3 or TC1={expr})
                while (valIdx < tokens.size()) {
                    std::string param = tokens.at(valIdx);
                    std::string upperParam = param;
                    std::transform(upperParam.begin(), upperParam.end(), upperParam.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

                    if (upperParam.rfind("TC1=", 0) == 0) {
                        std::string rhs = param.substr(4);
                        if (!rhs.empty()) {
                            // Handle inline TC1=3.9e-3 or TC1={expr}
                            std::vector<std::string> subTokens = { rhs };
                            for (size_t k = valIdx + 1; k < tokens.size() && rhs.find('{') != std::string::npos && rhs.find('}') == std::string::npos; ++k) {
                                subTokens.push_back(tokens.at(k));
                                valIdx = k;
                            }
                            size_t subIdx = 0;
                            double tc1Val = evaluateExpression(extractBracedExpr(subTokens, subIdx));
                            resistor->setTc1(tc1Val);
                        }
                        valIdx++;
                    } else {
                        valIdx++;
                    }
                }

                netlist.addComponent(resistor);
            }
            // =================================================================
            // VOLTAGE SOURCE PARSING:
            //   Vname N1 N2 [DC] Val [AC Mag Phase] [PULSE(V1 V2 TD TR TF PW PER)]
            // =================================================================
            // =================================================================
            // VOLTAGE SOURCE PARSING:
            //   Vname N1 N2 [DC Val] [AC Mag Phase] [PULSE|SIN|EXP|SFFM|AM|PWL(...)]
            // =================================================================
            else if (compTypeIndicator == 'v' && tokens.size() >= 4) {
                std::vector<NetNode> nodes = parseNodes(tokens, 2, netlist);
                double dcVal = 0.0;
                double acMag = 0.0;
                double acPhase = 0.0;
                bool acFound = false;
                bool dcExplicit = false;

                // Helper to extract and evaluate parenthesized SPICE waveform arguments
                auto extractWaveformArgs = [&](size_t& cur) -> std::vector<double> {
                    std::string block = tokens.at(cur);
                    ++cur;
                    int parenDepth = 0;
                    for (char c : block) {
                        if (c == '(') ++parenDepth;
                        else if (c == ')') --parenDepth;
                    }
                    while (parenDepth > 0 && cur < tokens.size()) {
                        block += " " + tokens.at(cur);
                        for (char c : tokens.at(cur)) {
                            if (c == '(') ++parenDepth;
                            else if (c == ')') --parenDepth;
                        }
                        ++cur;
                    }

                    size_t lParen = block.find('(');
                    size_t rParen = block.rfind(')');
                    std::string inner = (lParen != std::string::npos && rParen != std::string::npos && rParen > lParen)
                                            ? block.substr(lParen + 1, rParen - lParen - 1)
                                            : "";

                    std::replace(inner.begin(), inner.end(), ',', ' ');
                    std::vector<std::string> rawArgs;
                    std::stringstream wss(inner);
                    std::string wTok;
                    while (wss >> wTok) {
                        rawArgs.push_back(wTok);
                    }

                    std::vector<double> vals;
                    size_t idx = 0;
                    while (idx < rawArgs.size()) {
                        vals.push_back(evaluateExpression(extractBracedExpr(rawArgs, idx)));
                    }
                    return vals;
                };

                auto isTransientKeyword = [](const std::string& s) {
                    return s.rfind("pulse", 0) == 0 ||
                           s.rfind("sin", 0)   == 0 ||
                           s.rfind("exp", 0)   == 0 ||
                           s.rfind("sffm", 0)  == 0 ||
                           s.rfind("am", 0)    == 0 ||
                           s.rfind("pwl", 0)   == 0;
                };

                size_t cursor = 3;
                std::string tok3Lower = tokens.at(cursor);
                std::transform(tok3Lower.begin(), tok3Lower.end(), tok3Lower.begin(),
                               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

                if (tok3Lower == "dc") {
                    ++cursor;
                    if (cursor < tokens.size()) {
                        dcVal = evaluateExpression(extractBracedExpr(tokens, cursor));
                        dcExplicit = true;
                    }
                } else if (tok3Lower != "ac" && !isTransientKeyword(tok3Lower)) {
                    dcVal = evaluateExpression(extractBracedExpr(tokens, cursor));
                    dcExplicit = true;
                }

                // Deferred waveform attachment state
                enum class ParsedWave { NONE, PULSE, SIN, EXP, SFFM, AM, PWL };
                ParsedWave waveKind = ParsedWave::NONE;
                std::vector<double> waveArgs;

                // Scan remaining tokens for AC and/or transient waveform specifications
                while (cursor < tokens.size()) {
                    std::string kw = tokens.at(cursor);
                    std::transform(kw.begin(), kw.end(), kw.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

                    if (kw == "ac") {
                        acFound = true;
                        ++cursor;
                        acMag = (cursor < tokens.size())
                                    ? evaluateExpression(extractBracedExpr(tokens, cursor))
                                    : 1.0;
                        acPhase = (cursor < tokens.size())
                                      ? evaluateExpression(extractBracedExpr(tokens, cursor))
                                      : 0.0;
                    } else if (kw.rfind("pulse", 0) == 0) {
                        waveKind = ParsedWave::PULSE;
                        waveArgs = extractWaveformArgs(cursor);
                    } else if (kw.rfind("sin", 0) == 0) {
                        waveKind = ParsedWave::SIN;
                        waveArgs = extractWaveformArgs(cursor);
                    } else if (kw.rfind("exp", 0) == 0) {
                        waveKind = ParsedWave::EXP;
                        waveArgs = extractWaveformArgs(cursor);
                    } else if (kw.rfind("sffm", 0) == 0) {
                        waveKind = ParsedWave::SFFM;
                        waveArgs = extractWaveformArgs(cursor);
                    } else if (kw.rfind("am", 0) == 0) {
                        waveKind = ParsedWave::AM;
                        waveArgs = extractWaveformArgs(cursor);
                    } else if (kw.rfind("pwl", 0) == 0) {
                        waveKind = ParsedWave::PWL;
                        waveArgs = extractWaveformArgs(cursor);
                    } else {
                        ++cursor;
                    }
                }

                // Resolve implicit t=0 DC operating point if no explicit DC value was specified
                if (!dcExplicit) {
                    if (waveKind == ParsedWave::PULSE && !waveArgs.empty()) {
                        dcVal = waveArgs[0];
                    } else if (waveKind == ParsedWave::SIN && !waveArgs.empty()) {
                        double vo = waveArgs[0];
                        double va = (waveArgs.size() >= 2) ? waveArgs[1] : 0.0;
                        double phaseDeg = (waveArgs.size() >= 6) ? waveArgs[5] : 0.0;
                        dcVal = vo + va * std::sin(phaseDeg * (3.14159265358979323846 / 180.0));
                    } else if (waveKind == ParsedWave::EXP && !waveArgs.empty()) {
                        dcVal = waveArgs[0];
                    } else if (waveKind == ParsedWave::SFFM && !waveArgs.empty()) {
                        dcVal = waveArgs[0];
                    } else if (waveKind == ParsedWave::PWL && waveArgs.size() >= 2) {
                        dcVal = waveArgs[1];
                    }
                }

                auto vSource = std::make_shared<VoltageSource>(compName, nodes, dcVal);
                if (acFound) {
                    vSource->setAcParameters(acMag, acPhase);
                }

                if (waveKind == ParsedWave::PULSE) {
                    double v1  = (waveArgs.size() >= 1) ? waveArgs[0] : 0.0;
                    double v2  = (waveArgs.size() >= 2) ? waveArgs[1] : 5.0;
                    double td  = (waveArgs.size() >= 3) ? waveArgs[2] : 0.0;
                    double tr  = (waveArgs.size() >= 4) ? std::max(1e-15, waveArgs[3]) : 1e-12;
                    double tf  = (waveArgs.size() >= 5) ? std::max(1e-15, waveArgs[4]) : 1e-12;
                    double pw  = (waveArgs.size() >= 6) ? waveArgs[5] : 10e-6;
                    double per = (waveArgs.size() >= 7) ? std::max(1e-15, waveArgs[6]) : 20e-6;
                    vSource->setPulseParameters(v1, v2, td, tr, tf, pw, per);
                } else if (waveKind == ParsedWave::SIN) {
                    double vo    = (waveArgs.size() >= 1) ? waveArgs[0] : 0.0;
                    double va    = (waveArgs.size() >= 2) ? waveArgs[1] : 0.0;
                    double freq  = (waveArgs.size() >= 3) ? waveArgs[2] : 1e3;
                    double td    = (waveArgs.size() >= 4) ? waveArgs[3] : 0.0;
                    double theta = (waveArgs.size() >= 5) ? waveArgs[4] : 0.0;
                    double phase = (waveArgs.size() >= 6) ? waveArgs[5] : 0.0;
                    vSource->setSineParameters(vo, va, freq, td, theta, phase);
                } else if (waveKind == ParsedWave::EXP) {
                    double v1   = (waveArgs.size() >= 1) ? waveArgs[0] : 0.0;
                    double v2   = (waveArgs.size() >= 2) ? waveArgs[1] : 0.0;
                    double td1  = (waveArgs.size() >= 3) ? waveArgs[2] : 0.0;
                    double tau1 = (waveArgs.size() >= 4) ? waveArgs[3] : 1e-6;
                    double td2  = (waveArgs.size() >= 5) ? waveArgs[4] : 1e-6;
                    double tau2 = (waveArgs.size() >= 6) ? waveArgs[5] : 1e-6;
                    vSource->setExpParameters(v1, v2, td1, tau1, td2, tau2);
                } else if (waveKind == ParsedWave::SFFM) {
                    double vo  = (waveArgs.size() >= 1) ? waveArgs[0] : 0.0;
                    double va  = (waveArgs.size() >= 2) ? waveArgs[1] : 0.0;
                    double fc  = (waveArgs.size() >= 3) ? waveArgs[2] : 1e6;
                    double mdi = (waveArgs.size() >= 4) ? waveArgs[3] : 0.0;
                    double fs  = (waveArgs.size() >= 5) ? waveArgs[4] : 0.0;
                    vSource->setSffmParameters(vo, va, fc, mdi, fs);
                } else if (waveKind == ParsedWave::AM) {
                    double sa = (waveArgs.size() >= 1) ? waveArgs[0] : 0.0;
                    double oc = (waveArgs.size() >= 2) ? waveArgs[1] : 0.0;
                    double fm = (waveArgs.size() >= 3) ? waveArgs[2] : 1e3;
                    double fc = (waveArgs.size() >= 4) ? waveArgs[3] : 1e6;
                    double td = (waveArgs.size() >= 5) ? waveArgs[4] : 0.0;
                    vSource->setAmParameters(sa, oc, fm, fc, td);
                } else if (waveKind == ParsedWave::PWL) {
                    std::vector<std::pair<double, double>> pts;
                    pts.reserve(waveArgs.size() / 2);
                    for (size_t i = 0; i + 1 < waveArgs.size(); i += 2) {
                        pts.emplace_back(waveArgs[i], waveArgs[i + 1]);
                    }
                    vSource->setPwlPoints(std::move(pts));
                }

                netlist.addComponent(vSource);
            }
            // =================================================================
            // CURRENT SOURCE PARSING:
            //   Iname N+ N- [DC Val] [AC Mag Phase] [PULSE|SIN|EXP|SFFM|AM|PWL(...)]
            // =================================================================
            else if (compTypeIndicator == 'i' && tokens.size() >= 4) {
                std::vector<NetNode> nodes = parseNodes(tokens, 2, netlist);
                double dcVal = 0.0;
                double acMag = 0.0;
                double acPhase = 0.0;
                bool acFound = false;
                bool dcExplicit = false;

                auto extractWaveformArgs = [&](size_t& cur) -> std::vector<double> {
                    std::string block = tokens.at(cur);
                    ++cur;
                    int parenDepth = 0;
                    for (char c : block) {
                        if (c == '(') ++parenDepth;
                        else if (c == ')') --parenDepth;
                    }
                    while (parenDepth > 0 && cur < tokens.size()) {
                        block += " " + tokens.at(cur);
                        for (char c : tokens.at(cur)) {
                            if (c == '(') ++parenDepth;
                            else if (c == ')') --parenDepth;
                        }
                        ++cur;
                    }

                    size_t lParen = block.find('(');
                    size_t rParen = block.rfind(')');
                    std::string inner = (lParen != std::string::npos && rParen != std::string::npos && rParen > lParen)
                                            ? block.substr(lParen + 1, rParen - lParen - 1)
                                            : "";

                    std::replace(inner.begin(), inner.end(), ',', ' ');
                    std::vector<std::string> rawArgs;
                    std::stringstream wss(inner);
                    std::string wTok;
                    while (wss >> wTok) {
                        rawArgs.push_back(wTok);
                    }

                    std::vector<double> vals;
                    size_t idx = 0;
                    while (idx < rawArgs.size()) {
                        vals.push_back(evaluateExpression(extractBracedExpr(rawArgs, idx)));
                    }
                    return vals;
                };

                auto isTransientKeyword = [](const std::string& s) {
                    return s.rfind("pulse", 0) == 0 ||
                           s.rfind("sin", 0)   == 0 ||
                           s.rfind("exp", 0)   == 0 ||
                           s.rfind("sffm", 0)  == 0 ||
                           s.rfind("am", 0)    == 0 ||
                           s.rfind("pwl", 0)   == 0;
                };

                size_t cursor = 3;
                std::string tok3Lower = tokens.at(cursor);
                std::transform(tok3Lower.begin(), tok3Lower.end(), tok3Lower.begin(),
                               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

                if (tok3Lower == "dc") {
                    ++cursor;
                    if (cursor < tokens.size()) {
                        dcVal = evaluateExpression(extractBracedExpr(tokens, cursor));
                        dcExplicit = true;
                    }
                } else if (tok3Lower != "ac" && !isTransientKeyword(tok3Lower)) {
                    dcVal = evaluateExpression(extractBracedExpr(tokens, cursor));
                    dcExplicit = true;
                }

                enum class ParsedWave { NONE, PULSE, SIN, EXP, SFFM, AM, PWL };
                ParsedWave waveKind = ParsedWave::NONE;
                std::vector<double> waveArgs;

                while (cursor < tokens.size()) {
                    std::string kw = tokens.at(cursor);
                    std::transform(kw.begin(), kw.end(), kw.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

                    if (kw == "ac") {
                        acFound = true;
                        ++cursor;
                        acMag = (cursor < tokens.size())
                                    ? evaluateExpression(extractBracedExpr(tokens, cursor))
                                    : 1.0;
                        acPhase = (cursor < tokens.size())
                                      ? evaluateExpression(extractBracedExpr(tokens, cursor))
                                      : 0.0;
                    } else if (kw.rfind("pulse", 0) == 0) {
                        waveKind = ParsedWave::PULSE;
                        waveArgs = extractWaveformArgs(cursor);
                    } else if (kw.rfind("sin", 0) == 0) {
                        waveKind = ParsedWave::SIN;
                        waveArgs = extractWaveformArgs(cursor);
                    } else if (kw.rfind("exp", 0) == 0) {
                        waveKind = ParsedWave::EXP;
                        waveArgs = extractWaveformArgs(cursor);
                    } else if (kw.rfind("sffm", 0) == 0) {
                        waveKind = ParsedWave::SFFM;
                        waveArgs = extractWaveformArgs(cursor);
                    } else if (kw.rfind("am", 0) == 0) {
                        waveKind = ParsedWave::AM;
                        waveArgs = extractWaveformArgs(cursor);
                    } else if (kw.rfind("pwl", 0) == 0) {
                        waveKind = ParsedWave::PWL;
                        waveArgs = extractWaveformArgs(cursor);
                    } else {
                        ++cursor;
                    }
                }

                if (!dcExplicit) {
                    if (waveKind == ParsedWave::PULSE && !waveArgs.empty()) {
                        dcVal = waveArgs[0];
                    } else if (waveKind == ParsedWave::SIN && !waveArgs.empty()) {
                        double io = waveArgs[0];
                        double ia = (waveArgs.size() >= 2) ? waveArgs[1] : 0.0;
                        double phaseDeg = (waveArgs.size() >= 6) ? waveArgs[5] : 0.0;
                        dcVal = io + ia * std::sin(phaseDeg * (3.14159265358979323846 / 180.0));
                    } else if (waveKind == ParsedWave::EXP && !waveArgs.empty()) {
                        dcVal = waveArgs[0];
                    } else if (waveKind == ParsedWave::SFFM && !waveArgs.empty()) {
                        dcVal = waveArgs[0];
                    } else if (waveKind == ParsedWave::PWL && waveArgs.size() >= 2) {
                        dcVal = waveArgs[1];
                    }
                }

                auto iSource = std::make_shared<CurrentSource>(compName, nodes, dcVal);
                if (acFound) {
                    iSource->setAcParameters(acMag, acPhase);
                }

                if (waveKind == ParsedWave::PULSE) {
                    double i1  = (waveArgs.size() >= 1) ? waveArgs[0] : 0.0;
                    double i2  = (waveArgs.size() >= 2) ? waveArgs[1] : 1e-3;
                    double td  = (waveArgs.size() >= 3) ? waveArgs[2] : 0.0;
                    double tr  = (waveArgs.size() >= 4) ? std::max(1e-15, waveArgs[3]) : 1e-12;
                    double tf  = (waveArgs.size() >= 5) ? std::max(1e-15, waveArgs[4]) : 1e-12;
                    double pw  = (waveArgs.size() >= 6) ? waveArgs[5] : 10e-6;
                    double per = (waveArgs.size() >= 7) ? std::max(1e-15, waveArgs[6]) : 20e-6;
                    iSource->setPulseParameters(i1, i2, td, tr, tf, pw, per);
                } else if (waveKind == ParsedWave::SIN) {
                    double io    = (waveArgs.size() >= 1) ? waveArgs[0] : 0.0;
                    double ia    = (waveArgs.size() >= 2) ? waveArgs[1] : 0.0;
                    double freq  = (waveArgs.size() >= 3) ? waveArgs[2] : 1e3;
                    double td    = (waveArgs.size() >= 4) ? waveArgs[3] : 0.0;
                    double theta = (waveArgs.size() >= 5) ? waveArgs[4] : 0.0;
                    double phase = (waveArgs.size() >= 6) ? waveArgs[5] : 0.0;
                    iSource->setSineParameters(io, ia, freq, td, theta, phase);
                } else if (waveKind == ParsedWave::EXP) {
                    double i1   = (waveArgs.size() >= 1) ? waveArgs[0] : 0.0;
                    double i2   = (waveArgs.size() >= 2) ? waveArgs[1] : 0.0;
                    double td1  = (waveArgs.size() >= 3) ? waveArgs[2] : 0.0;
                    double tau1 = (waveArgs.size() >= 4) ? waveArgs[3] : 1e-6;
                    double td2  = (waveArgs.size() >= 5) ? waveArgs[4] : 1e-6;
                    double tau2 = (waveArgs.size() >= 6) ? waveArgs[5] : 1e-6;
                    iSource->setExpParameters(i1, i2, td1, tau1, td2, tau2);
                } else if (waveKind == ParsedWave::SFFM) {
                    double io  = (waveArgs.size() >= 1) ? waveArgs[0] : 0.0;
                    double ia  = (waveArgs.size() >= 2) ? waveArgs[1] : 0.0;
                    double fc  = (waveArgs.size() >= 3) ? waveArgs[2] : 1e6;
                    double mdi = (waveArgs.size() >= 4) ? waveArgs[3] : 0.0;
                    double fs  = (waveArgs.size() >= 5) ? waveArgs[4] : 0.0;
                    iSource->setSffmParameters(io, ia, fc, mdi, fs);
                } else if (waveKind == ParsedWave::AM) {
                    double sa = (waveArgs.size() >= 1) ? waveArgs[0] : 0.0;
                    double oc = (waveArgs.size() >= 2) ? waveArgs[1] : 0.0;
                    double fm = (waveArgs.size() >= 3) ? waveArgs[2] : 1e3;
                    double fc = (waveArgs.size() >= 4) ? waveArgs[3] : 1e6;
                    double td = (waveArgs.size() >= 5) ? waveArgs[4] : 0.0;
                    iSource->setAmParameters(sa, oc, fm, fc, td);
                } else if (waveKind == ParsedWave::PWL) {
                    std::vector<std::pair<double, double>> pts;
		    pts.reserve(waveArgs.size() / 2);
		    for (size_t i = 0; i + 1 < waveArgs.size(); i += 2) {
			pts.emplace_back(waveArgs[i], waveArgs[i + 1]);
		    }
		    iSource->setPwlPoints(std::move(pts));
		}
		netlist.addComponent(iSource);
	    }
            // =================================================================
            // CAPACITOR PARSING: Cname N1 N2 Value_or_{Expr}
            // =================================================================
            else if (compTypeIndicator == 'c' && tokens.size() >= 4) {
                std::vector<NetNode> nodes = parseNodes(tokens, 2, netlist);
                size_t valIdx = 3;
                double val = evaluateExpression(extractBracedExpr(tokens, valIdx));
                netlist.addComponent(std::make_shared<Capacitor>(compName, nodes, val));
            }
            // =================================================================
            // INDUCTOR PARSING: Lname N1 N2 Value_or_{Expr}
            // =================================================================
            else if (compTypeIndicator == 'l' && tokens.size() >= 4) {
                std::vector<NetNode> nodes = parseNodes(tokens, 2, netlist);
                size_t valIdx = 3;
                double val = evaluateExpression(extractBracedExpr(tokens, valIdx));
                netlist.addComponent(std::make_shared<Inductor>(compName, nodes, val));
            }
            // =================================================================
            // SILICON PHOTONICS ELECTRO-OPTIC MODULATOR (EOM):
            //   EOMname Vp Vm Pin Pout [VPI=2.2] [IL=2.8] [ER=22] [LEN=1.5m] [CJ=0.35p]
            // =================================================================
            else if ((leafName.rfind("EOM", 0) == 0 || leafName.rfind("eom", 0) == 0 ||
                      leafName.rfind("MZM", 0) == 0 || leafName.rfind("mzm", 0) == 0) &&
                     tokens.size() >= 5) {
                std::vector<NetNode> mNodes = parseNodes(tokens, 4, netlist);
                freyalab::ElectroOpticModulatorParams ep;
                for (size_t k = 5; k < tokens.size(); ) {
                    std::string tok = extractBracedExpr(tokens, k);
                    size_t eq = tok.find('=');
                    if (eq == std::string::npos) continue;
                    std::string key = tok.substr(0, eq);
                    std::transform(key.begin(), key.end(), key.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                    double val = evaluateExpression(tok.substr(eq + 1));
                    if      (key == "VPI")  ep.vPi             = val;
                    else if (key == "BIAS") ep.staticBiasRad   = val;
                    else if (key == "IL")   ep.insertionLossDb = val;
                    else if (key == "ER")   ep.extinctionDb    = val;
                    else if (key == "LEN")  ep.armLengthMm     = val * 1e3;
                    else if (key == "CJ")   ep.cJunctionF      = val;
                    else if (key == "RS")   ep.rSeriesOhm      = val;
                }
                netlist.addComponent(std::make_shared<freyalab::ElectroOpticModulator>(compName, mNodes, ep));
            }
            // =================================================================
            // SILICON PHOTONICS PHOTODIODE (PD):
            //   PDname Anode Cathode Pin [RESP=0.85] [IDARK=15n] [GAIN=1.0] [CJ=0.12p]
            // =================================================================
            else if ((leafName.rfind("PD", 0) == 0 || leafName.rfind("pd", 0) == 0) &&
                     tokens.size() >= 4) {
                std::vector<NetNode> pdNodes = parseNodes(tokens, 3, netlist);
                freyalab::PhotodiodeParams pp;
                for (size_t k = 4; k < tokens.size(); ) {
                    std::string tok = extractBracedExpr(tokens, k);
                    size_t eq = tok.find('=');
                    if (eq == std::string::npos) continue;
                    std::string key = tok.substr(0, eq);
                    std::transform(key.begin(), key.end(), key.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                    double val = evaluateExpression(tok.substr(eq + 1));
                    if      (key == "RESP")  pp.responsivityAW = val;
                    else if (key == "IDARK") pp.darkCurrentA   = val;
                    else if (key == "GAIN")  pp.apdGain        = val;
                    else if (key == "CJ")    pp.cJunctionF     = val;
                    else if (key == "RSH")   pp.rShuntOhm      = val;
                }
                netlist.addComponent(std::make_shared<freyalab::PhotodiodeComponent>(compName, pdNodes, pp));
            }
            // =================================================================
            // TOUCHSTONE MULTI-PORT S-PARAMETER NETWORK PARSING (.s1p / .s2p / .sNp):
            //   Sname P1+ P1- P2+ P2- [PN+ PN-] FILE="path/to/net.s2p" [Z0=50]
            //   Sname P1+ P1- P2+ P2- path/to/net.s2p [Z0=50]
            // =================================================================
            else if (compTypeIndicator == 's' && tokens.size() >= 4 &&
                     ([&]() {
                         for (size_t k = 3; k < tokens.size(); ++k) {
                             std::string low = tokens[k];
                             std::transform(low.begin(), low.end(), low.begin(),
                                            [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
                             if (low.rfind("file=", 0) == 0 || low.rfind("touchstone=", 0) == 0 ||
                                 (low.size() >= 4 && low[low.size() - 4] == '.' && low[low.size() - 3] == 's' && low.back() == 'p')) {
                                 return true;
                             }
                         }
                         return false;
                     })()) {
                std::string tsPath;
                double z0Override = -1.0;
                size_t firstParamIdx = tokens.size();

                for (size_t k = 3; k < tokens.size(); ++k) {
                    std::string tok = tokens[k];
                    std::string low = tok;
                    std::transform(low.begin(), low.end(), low.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

                    if (low.rfind("file=", 0) == 0) {
                        tsPath = tok.substr(5);
                        firstParamIdx = std::min(firstParamIdx, k);
                    } else if (low.rfind("touchstone=", 0) == 0) {
                        tsPath = tok.substr(11);
                        firstParamIdx = std::min(firstParamIdx, k);
                    } else if (low.rfind("z0=", 0) == 0) {
                        z0Override = evaluateExpression(tok.substr(3));
                        firstParamIdx = std::min(firstParamIdx, k);
                    } else if (low.size() >= 4 && low[low.size() - 4] == '.' && low[low.size() - 3] == 's' && low.back() == 'p') {
                        tsPath = tok;
                        firstParamIdx = std::min(firstParamIdx, k);
                    }
                }

                tsPath.erase(std::remove(tsPath.begin(), tsPath.end(), '"'), tsPath.end());
                tsPath.erase(std::remove(tsPath.begin(), tsPath.end(), '\''), tsPath.end());

                // Resolve relative path against the active netlist directory
                namespace fs = std::filesystem;
                fs::path resolvedPath = fs::path(tsPath).is_absolute()
                                            ? fs::path(tsPath)
                                            : (fs::path(filename).parent_path() / tsPath);

                size_t nodeTokenCount = (firstParamIdx > 1) ? (firstParamIdx - 1) : 0;
                if (nodeTokenCount < 2 || (nodeTokenCount % 2) != 0) {
                    throw std::runtime_error("Touchstone S-card requires even number of port terminal nodes (P1+ P1- ...).");
                }
                int nPorts = static_cast<int>(nodeTokenCount / 2);
                std::vector<NetNode> portNodes = parseNodes(tokens, nodeTokenCount, netlist);

                netlist.addComponent(std::make_shared<TouchstoneNetwork>(
                    compName, portNodes, nPorts, resolvedPath.string(), z0Override
                ));
            }
            // =================================================================
            // VOLTAGE-CONTROLLED SWITCH PARSING:
            //   Sname N+ N- NC+ NC- [ModelName] [RON=1] [ROFF=1e6] [VT=0.5] [VH=0.05]
            // =================================================================
            else if (compTypeIndicator == 's' && tokens.size() >= 5) {

                auto toUpper = [](std::string s) {
                    std::transform(s.begin(), s.end(), s.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                    return s;
                };

                std::vector<NetNode> swNodes = parseNodes(tokens, 4, netlist);
                double ron  = 1.0;
                double roff = 1e6;
                double vt   = 0.5;
                double vh   = 0.05;

                size_t paramStart = 5;
                if (tokens.size() >= 6 && tokens[5].find('=') == std::string::npos) {
                    std::string modName = toUpper(tokens[5]);
                    if (const auto* mCard = resolveModelBin(modName)) {
                        const auto& p = mCard->parameters;
                        if (p.count("RON"))  ron  = p.at("RON");
                        if (p.count("ROFF")) roff = p.at("ROFF");
                        if (p.count("VT"))   vt   = p.at("VT");
                        if (p.count("VON"))  vt   = 0.5 * (p.at("VON") + (p.count("VOFF") ? p.at("VOFF") : 0.0));
                        if (p.count("VH"))   vh   = p.at("VH");
                    }
                    paramStart = 6;
                }

                for (size_t k = paramStart; k < tokens.size(); ) {
                    std::string tok = extractBracedExpr(tokens, k);
                    size_t eq = tok.find('=');
                    if (eq == std::string::npos) continue;
                    std::string key = toUpper(tok.substr(0, eq));
                    double val = evaluateExpression(tok.substr(eq + 1));
                    if      (key == "RON")  ron  = val;
                    else if (key == "ROFF") roff = val;
                    else if (key == "VT")   vt   = val;
                    else if (key == "VH")   vh   = val;
                }

                netlist.addComponent(std::make_shared<VoltageControlledSwitch>(
                    compName, swNodes, ron, roff, vt, vh
                ));
            }
            // =================================================================
            // IDEAL 4-TERMINAL TRANSFORMER PARSING:
            //   TFname P1+ P1- P2+ P2- [N=turnsRatio | turnsRatio]
            //   XFRMname P1+ P1- P2+ P2- [N=turnsRatio | turnsRatio]
            // =================================================================
            else if ((leafName.rfind("TF", 0) == 0 || leafName.rfind("tf", 0) == 0 ||
                      leafName.rfind("XFRM", 0) == 0 || leafName.rfind("xfrm", 0) == 0) &&
                     tokens.size() >= 5) {
                std::vector<NetNode> tfNodes = parseNodes(tokens, 4, netlist);
                double nRatio = 1.0;
                double npVal = -1.0;
                double nsVal = -1.0;

                for (size_t k = 5; k < tokens.size(); ) {
                    std::string tok = extractBracedExpr(tokens, k);
                    size_t eq = tok.find('=');
                    if (eq != std::string::npos) {
                        std::string key = tok.substr(0, eq);
                        std::transform(key.begin(), key.end(), key.begin(),
                                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                        double val = evaluateExpression(tok.substr(eq + 1));
                        if      (key == "N" || key == "RATIO") nRatio = val;
                        else if (key == "NP")                  npVal  = val;
                        else if (key == "NS")                  nsVal  = val;
                    } else {
                        nRatio = evaluateExpression(tok);
                    }
                }
                if (npVal > 0.0 && nsVal > 0.0) {
                    nRatio = npVal / nsVal;
                }

                netlist.addComponent(std::make_shared<IdealTransformer>(compName, tfNodes, nRatio));
            }
            // =================================================================
            // MUTUAL INDUCTANCE PARSING: Kname L1 L2 coupling_k
            // =================================================================
            else if (compTypeIndicator == 'k' && tokens.size() >= 4) {
                size_t valIdx = 3;
                double kVal = evaluateExpression(extractBracedExpr(tokens, valIdx));
                deferredMutualCards.push_back({compName, tokens.at(1), tokens.at(2), kVal});
            }
	    // =================================================================
            // DIODE PARSING: Dname Anode Cathode
            // =================================================================
            else if (compTypeIndicator == 'd' && tokens.size() >= 3) {
                std::vector<NetNode> nodes = parseNodes(tokens, 2, netlist);
                netlist.addComponent(std::make_shared<Diode>(compName, nodes));
            }
            // =================================================================
            // UNIFIED 'M' PARSER:
            //   1. Behavioral Logic Gates: Mgate InA [InB ...] Out GATE [vThresh vHigh vLow rOut]
            //   2. BSIM-CMG Multi-Gate:    Mname D G S [B] FINFET|NFINFET|PFINFET|NRIBBON|NGAA|ModelName [L=... NFIN=...]
            //   3. Standard Level-1 FET:   Mname D G S [B] NMOS|PMOS|ModelName
            // =================================================================
            else if (compTypeIndicator == 'm' && tokens.size() >= 3) {
                auto toUpper = [](std::string s) {
                    std::transform(s.begin(), s.end(), s.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                    return s;
                };

                // Step A: Dynamically detect if this 'M' card is a Behavioral Logic Gate
                size_t gateTokenIdx = 0;
                for (size_t i = 2; i < tokens.size(); ++i) {
                    std::string t = toUpper(tokens.at(i));
                    if (t == "NOT"  || t == "AND"  || t == "OR"  ||
                        t == "NAND" || t == "NOR"  || t == "XOR" || t == "XNOR") {
                        gateTokenIdx = i;
                        break;
                    }
                }

                if (gateTokenIdx > 0) {
                    size_t nodeCount = gateTokenIdx - 1;
                    std::vector<NetNode> nodes = parseNodes(tokens, nodeCount, netlist);
                    GateType gateType = parseGateType(tokens.at(gateTokenIdx));

                    double vThresh = -1.0; // Auto-detect 0.5 * (vHigh + vLow) from circuit supply
                    double vHigh   = -1.0; // Auto-detect from circuit VDD/VCC (fallback 5.0 V)
                    double vLow    = 0.0;
                    double rOut    = 10.0;

                    size_t posIdx = 0;
                    for (size_t k = gateTokenIdx + 1; k < tokens.size(); ++k) {
                        const std::string& tok = tokens.at(k);
                        size_t eqPos = tok.find('=');
                        if (eqPos != std::string::npos) {
                            std::string key = toUpper(tok.substr(0, eqPos));
                            double val = evaluateExpression(tok.substr(eqPos + 1));
                            if (key == "VTHRESH" || key == "VT")      vThresh = val;
                            else if (key == "VHIGH" || key == "VDD")  vHigh   = val;
                            else if (key == "VLOW"  || key == "VSS")  vLow    = val;
                            else if (key == "ROUT")                   rOut    = val;
                        } else {
                            double val = evaluateExpression(tok);
                            if (posIdx == 0)      vThresh = val;
                            else if (posIdx == 1) vHigh   = val;
                            else if (posIdx == 2) vLow    = val;
                            else if (posIdx == 3) rOut    = val;
                            ++posIdx;
                        }
                    }

                    netlist.addComponent(std::make_shared<BehaviorLogicGateComponent>(
                        compName, nodes, gateType, vThresh, vHigh, vLow, rOut
                    ));
                }

                else if (tokens.size() >= 4) {
                    // Step B: Physical Transistor (3-node {D, G, S} or 4-node {D, G, S, B})
                    auto isKnownModelToken = [&](const std::string& tok) {
                        return tok == "NMOS" || tok == "PMOS" ||
                               isEmergingFourTerminalKeyword(tok) ||
                               tok.find("FINFET") != std::string::npos ||
                               tok.find("RIBBON") != std::string::npos ||
                               tok.find("GAA")    != std::string::npos ||
                               modelRegistry.find(tok) != modelRegistry.end();
                    };

                    std::string modelTokenUpper = "NMOS";
                    size_t modelIdx = 4;

                    // 4 terminals {D, G, S, B} if tok4 is a Bulk node (not a model) and tok5 is the model name
                    if (tokens.size() >= 6 && tokens.at(4).find('=') == std::string::npos) {
                        std::string tok4 = toUpper(tokens.at(4));
                        std::string tok5 = toUpper(tokens.at(5));
                        if (!isKnownModelToken(tok4) && tok5.find('=') == std::string::npos) {
                            modelIdx = 5;
                        }
                    }

                    // Parse 4 nodes {D, G, S, B} if Bulk is present, otherwise 3 nodes {D, G, S}
                    size_t terminalCount = (modelIdx == 5) ? 4 : 3;
                    std::vector<NetNode> nodes = parseNodes(tokens, terminalCount, netlist);

                    if (tokens.size() > modelIdx && tokens.at(modelIdx).find('=') == std::string::npos) {
                        modelTokenUpper = toUpper(tokens.at(modelIdx));
                    }

                    // Resolve .MODEL card metadata if registered (initial lookup before inline L/W)
                    const ModelCardBlueprint* initialModelCard = resolveModelBin(modelTokenUpper);
                    std::string resolvedModelType = initialModelCard
                                                        ? initialModelCard->modelType
                                                        : modelTokenUpper;

                    // Helper to parse inline KEY=VAL parameters for emerging devices
                    auto parseKeyVals = [&](auto&& setter) {
                        for (size_t k = modelIdx + 1; k < tokens.size(); ++k) {
                            size_t eqPos = tokens.at(k).find('=');
                            if (eqPos != std::string::npos) {
                                std::string key = toUpper(tokens.at(k).substr(0, eqPos));
                                double val = evaluateExpression(tokens.at(k).substr(eqPos + 1));
                                setter(key, val);
                            }
                        }
                    };

                    // Dispatch Emerging Post-Silicon FETs (FeFET, NCFET, CNTFET, MoS2)
                    if (isEmergingFourTerminalKeyword(modelTokenUpper) ||
                        isEmergingFourTerminalKeyword(resolvedModelType)) {
                        std::string devType = isEmergingFourTerminalKeyword(resolvedModelType)
                                                  ? resolvedModelType
                                                  : modelTokenUpper;
                        bool isNCh = (devType.front() != 'P');

                        if (devType.find("FEFET") != std::string::npos) {
                            FeFetParams p;
                            p.isNChannel = isNCh;
                            parseKeyVals([&](const std::string& k, double v) {
                                if (k == "W") p.W = v;
                                else if (k == "L") p.L = v;
                                else if (k == "VTH0" || k == "VTH") p.vthCenter = v;
                                else if (k == "MW") p.memoryWindow = v;
                                else if (k == "VC") p.vCoercive = v;
                                else if (k == "TAUPOL" || k == "TAU") p.tauPol = v;
                                else if (k == "KGAIN" || k == "KP") p.kGain = v;
                                else if (k == "LAMBDA") p.lambda = v;
                                else if (k == "POL") p.initialPol = v;
                            });
                            netlist.addComponent(std::make_shared<FeFetCell>(compName, nodes, p));
                        }
                        else if (devType.find("NCFET") != std::string::npos) {
                            NcFetParams p;
                            p.isNChannel = isNCh;
                            parseKeyVals([&](const std::string& k, double v) {
                                if (k == "W") p.W = v;
                                else if (k == "L") p.L = v;
                                else if (k == "TFE") p.tFe = v;
                                else if (k == "ALPHAFE") p.alphaFe = v;
                                else if (k == "BETAFE") p.betaFe = v;
                                else if (k == "CMOS") p.cMos = v;
                                else if (k == "VTH0" || k == "VTH") p.vth0 = v;
                                else if (k == "KGAIN" || k == "KP") p.kGain = v;
                                else if (k == "LAMBDA") p.lambda = v;
                            });
                            netlist.addComponent(std::make_shared<NcFet>(compName, nodes, p));
                        }
                        else if (devType.find("CNTFET") != std::string::npos) {
                            CntFetParams p;
                            p.isNChannel = isNCh;
                            parseKeyVals([&](const std::string& k, double v) {
                                if (k == "TUBES") p.tubes = std::max(1, static_cast<int>(std::round(v)));
                                else if (k == "DIAMETER" || k == "DCNT") p.diameter = v;
                                else if (k == "PITCH") p.pitch = v;
                                else if (k == "L") p.L = v;
                                else if (k == "TOX") p.tox = v;
                                else if (k == "EPSR") p.epsR = v;
                                else if (k == "BALLISTICEFF" || k == "EFF") p.ballisticEff = v;
                                else if (k == "LAMBDA") p.lambda = v;
                            });
                            netlist.addComponent(std::make_shared<CntFet>(compName, nodes, p));
                        }
                        else { // MOS2 / NMOS2 / PMOS2
                            Mos2FetParams p;
                            p.isNChannel = isNCh;
                            parseKeyVals([&](const std::string& k, double v) {
                                if (k == "W") p.W = v;
                                else if (k == "L") p.L = v;
                                else if (k == "TOX") p.tox = v;
                                else if (k == "VTH0" || k == "VTH") p.vth0 = v;
                                else if (k == "MU0") p.mu0 = v;
                                else if (k == "VSAT") p.vsat = v;
                                else if (k == "RCONTACT") p.rContact = v;
                                else if (k == "SSFACTOR") p.ssFactor = v;
                                else if (k == "LAMBDA") p.lambda = v;
                            });
                            netlist.addComponent(std::make_shared<Mos2Fet>(compName, nodes, p));
                        }
                    }
                    else {
                        // Collect inline KEY=VAL overrides so RD/RS/RG/RB work both in .MODEL and on M-cards
                        std::map<std::string, double> inlineKv;
                        for (size_t k = modelIdx + 1; k < tokens.size(); ++k) {
                            size_t eqPos = tokens.at(k).find('=');
                            if (eqPos != std::string::npos) {
                                std::string key = toUpper(tokens.at(k).substr(0, eqPos));
                                inlineKv[key] = evaluateExpression(tokens.at(k).substr(eqPos + 1));
                            }
                        }

                        // Opt-in node splitting: creates internal nodes only if RD/RS/RG/RB > 0
                        if (nodes.size() >= 3) {
                            nodes[0] = splitTerminalNode(netlist, compName, "RD", nodes[0], modelTokenUpper, "RD", inlineKv);
                            nodes[1] = splitTerminalNode(netlist, compName, "RG", nodes[1], modelTokenUpper, "RG", inlineKv);
                            nodes[2] = splitTerminalNode(netlist, compName, "RS", nodes[2], modelTokenUpper, "RS", inlineKv);
                        }
                        if (nodes.size() >= 4) {
                            nodes[3] = splitTerminalNode(netlist, compName, "RB", nodes[3], modelTokenUpper, "RB", inlineKv);
                        }

                        bool isMultiGateKeyword =
                            (modelTokenUpper == "FINFET"     ||
                             isNChannelKeyword(modelTokenUpper) || isPChannelKeyword(modelTokenUpper) ||
                             isNChannelKeyword(resolvedModelType) || isPChannelKeyword(resolvedModelType) ||
                             resolvedModelType == "BSIMCMG"  || resolvedModelType == "BSIMCMG_VA");

                        // Select the exact geometry-binned .MODEL card matching inline L and W
                        double instL = inlineKv.count("L") ? inlineKv["L"] : -1.0;
                        double instW = inlineKv.count("W") ? inlineKv["W"] : -1.0;
                        const ModelCardBlueprint* binnedModelCard = resolveModelBin(modelTokenUpper, instL, instW);
                        if (binnedModelCard) {
                            resolvedModelType = binnedModelCard->modelType;
                        }

                        // Dispatch BSIM-CMG Multi-Gate FET (or any .MODEL card with L/W/VTH0 overrides)
                        if (isMultiGateKeyword || binnedModelCard != nullptr) {
                            BsimCmgParameters bsimParams;
                            if (binnedModelCard != nullptr) {
                                bsimParams.isNChannel = !isPChannelKeyword(resolvedModelType);
                            } else {
                                bsimParams.isNChannel = !isPChannelKeyword(modelTokenUpper) &&
                                                        (modelTokenUpper.front() != 'P');
                            }
                            ComponentType compSubType = ComponentType::FINFET;
                            if (modelTokenUpper.find("RIBBON") != std::string::npos ||
                                resolvedModelType.find("RIBBON") != std::string::npos) {
                                compSubType = ComponentType::RIBBONFET;
                                bsimParams.geomod = MultiGateGeometry::GAA_NANOSHEET;
                            } else if (modelTokenUpper.find("GAA") != std::string::npos ||
                                       resolvedModelType.find("GAA") != std::string::npos) {
                                compSubType = ComponentType::GAA_FET;
                                bsimParams.geomod = MultiGateGeometry::GAA_NANOSHEET;
                            } else {
                                compSubType = ComponentType::FINFET;
                                bsimParams.geomod = MultiGateGeometry::FINFET_TRIGATE;
                            }

                            // 1. Inherit selected geometry-binned .MODEL card parameters first
                            if (binnedModelCard != nullptr) {
                                applyModelCardToBsim(*binnedModelCard, bsimParams);
                            }

                            // 2. Apply inline instance overrides (e.g., TYPE=PMOS L={L_MIN} NFIN=4)
                            parseBsimInlineParams(tokens, modelIdx + 1, bsimParams);

                            netlist.addComponent(std::make_shared<BsimCmgFet>(
                                compName, nodes, compSubType, bsimParams
                            ));
                        }
                        else {
                            // Dispatch Standard Level-1 Planar MOSFET (NMOS / PMOS)
                            bool isNMOS = (modelTokenUpper != "PMOS");
                            auto mos = std::make_shared<Mosfet>(compName, nodes, isNMOS);

                            MosfetJunctionParams jp;
                            auto readJp = [&](const std::string& k, double v) {
                                if      (k == "CJD")  jp.cjd  = v;
                                else if (k == "CJS")  jp.cjs  = v;
                                else if (k == "CJSW") jp.cjsw = v;
                                else if (k == "PB" || k == "VJ") jp.pb = v;
                                else if (k == "MJ")   jp.mj   = v;
                                else if (k == "MJSW") jp.mjsw = v;
                                else if (k == "FC")   jp.fc   = v;
                            };
                            if (binnedModelCard) {
                                for (const auto& kv : binnedModelCard->parameters) readJp(kv.first, kv.second);
                            }
                            for (const auto& kv : inlineKv) readJp(kv.first, kv.second);
                            mos->setJunctionParams(jp);

                            netlist.addComponent(mos);
                        }
                    }
                }
            }
            // =================================================================
            // BJT PARSING: Qname Collector Base Emitter [ModelName|npn|pnp] [RC=... RB=... RE=...]
            // =================================================================
            else if (compTypeIndicator == 'q' && tokens.size() >= 4) {
                auto toUpper = [](std::string s) {
                    std::transform(s.begin(), s.end(), s.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                    return s;
                };

                std::vector<NetNode> nodes = parseNodes(tokens, 3, netlist);
                bool isNPN = true;
                std::string modelTokenUpper;

                if (tokens.size() >= 5 && tokens.at(4).find('=') == std::string::npos) {
                    modelTokenUpper = toUpper(tokens.at(4));
                    if (const auto* qModel = resolveModelBin(modelTokenUpper)) {
                        isNPN = (qModel->modelType != "PNP");
                    } else if (modelTokenUpper == "PNP") {
                        isNPN = false;
                    }
                }

                std::map<std::string, double> inlineKv;
                for (size_t k = 4; k < tokens.size(); ++k) {
                    size_t eqPos = tokens.at(k).find('=');
                    if (eqPos != std::string::npos) {
                        std::string key = toUpper(tokens.at(k).substr(0, eqPos));
                        inlineKv[key] = evaluateExpression(tokens.at(k).substr(eqPos + 1));
                    }
                }

                nodes[0] = splitTerminalNode(netlist, compName, "RC", nodes[0], modelTokenUpper, "RC", inlineKv);
                nodes[1] = splitTerminalNode(netlist, compName, "RB", nodes[1], modelTokenUpper, "RB", inlineKv);
                nodes[2] = splitTerminalNode(netlist, compName, "RE", nodes[2], modelTokenUpper, "RE", inlineKv);

                netlist.addComponent(std::make_shared<VbicBjtAdvanced>(compName, nodes, isNPN));
            }
            // =================================================================
            // LOSSY TRANSMISSION LINE PARSING:
            //   Oname P1+ P1- P2+ P2- [R=...] [L=...] [G=...] [C=...] [LEN=...]
            //   Wname P1+ P1- P2+ P2- [R=...] [L=...] [G=...] [C=...] [LEN=...]
            // =================================================================
            else if ((compTypeIndicator == 'o' || compTypeIndicator == 'w') && tokens.size() >= 5) {
                std::vector<NetNode> nodes = parseNodes(tokens, 4, netlist);
                freyalab::LossyLineParameters lp;

                for (size_t k = 5; k < tokens.size(); ++k) {
                    std::string kv = tokens.at(k);
                    size_t eq = kv.find('=');
                    if (eq == std::string::npos) continue;

                    std::string key = kv.substr(0, eq);
                    std::transform(key.begin(), key.end(), key.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                    double val = evaluateExpression(kv.substr(eq + 1));

                    if (key == "R")                         lp.R_per_m = val;
                    else if (key == "L")                    lp.L_per_m = val;
                    else if (key == "G")                    lp.G_per_m = val;
                    else if (key == "C")                    lp.C_per_m = val;
                    else if (key == "LEN" || key == "L_M")  lp.length  = val;
                }

                netlist.addComponent(std::make_shared<freyalab::LossyTransmissionLine>(compName, nodes, lp));
            }
            // =================================================================
            // NONLINEAR RF PLASMA SHEATH COMPONENT:
            //   PLASMAname n+ n- [C0=45p] [R=12] [VREF=15] [ISAT=0.08] [TE=3.0]
            //   XPLASMAname n+ n- [C0=45p] [R=12] [VREF=15] [ISAT=0.08] [TE=3.0]
            // =================================================================
            else if (tokens.size() >= 3 &&
                     (leafName.rfind("PLASMA", 0) == 0 || leafName.rfind("plasma", 0) == 0 ||
                      leafName.rfind("XPLASMA", 0) == 0 || leafName.rfind("xplasma", 0) == 0)) {
                std::vector<NetNode> nodes = parseNodes(tokens, 2, netlist);
                freyalab::PlasmaSheathParams pp;

                for (size_t k = 3; k < tokens.size(); ++k) {
                    std::string kv = tokens.at(k);
                    size_t eqPos = kv.find('=');
                    if (eqPos == std::string::npos) continue;

                    std::string pKey = kv.substr(0, eqPos);
                    std::transform(pKey.begin(), pKey.end(), pKey.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                    double pVal = evaluateExpression(kv.substr(eqPos + 1));

                    if (pKey == "C0" || pKey == "CSH")        pp.cSheath0F      = pVal;
                    else if (pKey == "R" || pKey == "RP")     pp.rPlasmaOhm     = pVal;
                    else if (pKey == "VREF")                  pp.vRefVolt       = pVal;
                    else if (pKey == "ISAT")                  pp.ionSatCurrentA = pVal;
                    else if (pKey == "TE")                    pp.electronTempEv = pVal;
                }

                netlist.addComponent(std::make_shared<freyalab::PlasmaSheathComponent>(compName, nodes, pp));
            }
            // =================================================================
            // VOLTAGE-CONTROLLED VOLTAGE SOURCE (VCVS):
            //   Ename N+ N- NC+ NC- Gain
            // =================================================================
            else if (compTypeIndicator == 'e' && tokens.size() >= 6) {
                std::vector<NetNode> outNodes = parseNodes(tokens, 2, netlist);
                size_t gainIdx = 5;
                double gain = evaluateExpression(extractBracedExpr(tokens, gainIdx));

                std::ostringstream exprOss;
                exprOss << std::setprecision(15) << gain << " * V(" << tokens.at(3) << "," << tokens.at(4) << ")";

                auto resolver = [this, &netlist](const std::string& rawNode) -> NetNode {
                    return this->getOrAssignNode(rawNode, netlist);
                };

                netlist.addComponent(std::make_shared<BehavioralSource>(
                    compName, outNodes, BehavioralSource::Mode::VOLTAGE, exprOss.str(), paramRegistry, resolver
                ));
            }
            // =================================================================
            // PIEZOELECTRIC CRYSTAL / FBAR / MEMS RESONATOR PARSING:
            //   XTALname N1 N2 [FS=10Meg] [Q=50000] [KEFF2=0.002] [C0=2.5p]
            //   PIEZOname N1 N2 [RM=12] [LM=2.5m] [CM=10f] [C0=2.5p] [TCF1=0] [TCF2=-35n]
            // =================================================================
            else if ((leafName.rfind("XTAL", 0) == 0 || leafName.rfind("xtal", 0) == 0 ||
                      leafName.rfind("PIEZO", 0) == 0 || leafName.rfind("piezo", 0) == 0) &&
                     tokens.size() >= 3) {
                std::vector<NetNode> pNodes = parseNodes(tokens, 2, netlist);
                double fs = 0.0, q = 50000.0, keff2 = 0.002, c0 = 2.5e-12;
                double rm = 12.0, lm = 2.5e-3, cm = 10e-15, tcf1 = 0.0, tcf2 = -3.5e-8;

                for (size_t k = 3; k < tokens.size(); ) {
                    std::string tok = extractBracedExpr(tokens, k);
                    size_t eq = tok.find('=');
                    if (eq == std::string::npos) continue;
                    std::string key = tok.substr(0, eq);
                    std::transform(key.begin(), key.end(), key.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                    double val = evaluateExpression(tok.substr(eq + 1));
                    if      (key == "FS")    fs    = val;
                    else if (key == "Q")     q     = val;
                    else if (key == "KEFF2") keff2 = val;
                    else if (key == "C0")    c0    = val;
                    else if (key == "RM")    rm    = val;
                    else if (key == "LM")    lm    = val;
                    else if (key == "CM")    cm    = val;
                    else if (key == "TCF1")  tcf1  = val;
                    else if (key == "TCF2")  tcf2  = val;
                }

                freyalab::PiezoelectricResonatorParams pp = (fs > 0.0)
                    ? freyalab::PiezoelectricResonator::fromPhysicalSpecs(fs, q, keff2, c0)
                    : freyalab::PiezoelectricResonatorParams{c0, tcf1, tcf2, {{rm, lm, cm}}};
                pp.tcf1 = tcf1;
                pp.tcf2 = tcf2;
                netlist.addComponent(std::make_shared<freyalab::PiezoelectricResonator>(compName, pNodes, pp));
            }
	    // =================================================================
            // BEHAVIORAL SOURCE PARSING:
            //   Bname N+ N- V=<expression>
            //   Bname N+ N- I=<expression>
            // =================================================================
            else if (compTypeIndicator == 'b' && tokens.size() >= 4) {
                std::vector<NetNode> nodes = parseNodes(tokens, 2, netlist);

                // Concatenate all tokens starting from index 3 to capture spaced formulas
                std::string rhsSpec;
                for (size_t k = 3; k < tokens.size(); ++k) {
                    if (!rhsSpec.empty()) rhsSpec += " ";
                    rhsSpec += tokens.at(k);
                }

                size_t eqPos = rhsSpec.find('=');
                if (eqPos == std::string::npos || eqPos == 0 || eqPos + 1 >= rhsSpec.size()) {
                    throw std::runtime_error("Malformed Behavioral B-source syntax (expected V=<expr> or I=<expr>).");
                }

                std::string modeStr = rhsSpec.substr(0, eqPos);
                modeStr.erase(std::remove_if(modeStr.begin(), modeStr.end(), ::isspace), modeStr.end());
                std::transform(modeStr.begin(), modeStr.end(), modeStr.begin(),
                               [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

                BehavioralSource::Mode bMode = BehavioralSource::Mode::CURRENT;
                if (modeStr == "V") {
                    bMode = BehavioralSource::Mode::VOLTAGE;
                } else if (modeStr == "I") {
                    bMode = BehavioralSource::Mode::CURRENT;
                } else {
                    throw std::runtime_error("Unsupported Behavioral B-source mode '" + modeStr + "' (use V= or I=).");
                }

                std::string exprBody = rhsSpec.substr(eqPos + 1);

                // Bind node name resolver so V(nodeName) inside expression maps to NetNode
                auto resolver = [this, &netlist](const std::string& rawNode) -> NetNode {
                    return this->getOrAssignNode(rawNode, netlist);
                };

                netlist.addComponent(std::make_shared<BehavioralSource>(
                    compName, nodes, bMode, exprBody, paramRegistry, resolver
                ));
            }
            // =================================================================
            // 3D-IC THROUGH-SILICON VIA (TSV) / HYBRID-BONDING INTERCONNECT:
            //   TSVname TierA_Net TierB_Net [R=0.035] [L=12p] [C=45f]
            //   .TSV    TierA_Net TierB_Net [R=0.035] [L=12p] [C=45f]
            // =================================================================
            else if ((leafName.size() >= 3 &&
                      (leafName.rfind("TSV", 0) == 0 || leafName.rfind("tsv", 0) == 0 ||
                       leafName == ".TSV" || leafName == ".tsv")) &&
                     tokens.size() >= 3) {
                std::vector<NetNode> endNodes = parseNodes(tokens, 2, netlist);

                // Realistic default 3D-IC copper TSV parasitics (diameter ~5 um, height ~50 um)
                double rTsv = 0.035;  // 35 mOhm
                double lTsv = 12e-12; // 12 pH
                double cOx  = 45e-15; // 45 fF oxide liner capacitance

                for (size_t k = 3; k < tokens.size(); ++k) {
                    std::string kv = tokens.at(k);
                    size_t eq = kv.find('=');
                    if (eq == std::string::npos) continue;

                    std::string key = kv.substr(0, eq);
                    std::transform(key.begin(), key.end(), key.begin(),
                                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
                    double val = evaluateExpression(kv.substr(eq + 1));

                    if      (key == "R" || key == "RTSV") rTsv = std::max(1e-6, val);
                    else if (key == "L" || key == "LTSV") lTsv = std::max(0.0,  val);
                    else if (key == "C" || key == "COX")  cOx  = std::max(0.0,  val);
                }

                NetNode midNode = getOrAssignNode(compName + "_MID", netlist);
                NetNode gndNode{0};

                // Lumped Pi-Model RLC Vertical Interconnect:
                //   endNodes[0] --[R_TSV]-- midNode --[L_TSV]-- endNodes[1]
                //   plus C_ox/2 shunt capacitors at both ends to GND
                netlist.addComponent(std::make_shared<Resistor>(compName + "_R", std::vector<NetNode>{endNodes[0], midNode}, rTsv));
                if (lTsv > 0.0) {
                    netlist.addComponent(std::make_shared<Inductor>(compName + "_L", std::vector<NetNode>{midNode, endNodes[1]}, lTsv));
                } else {
                    netlist.addComponent(std::make_shared<Resistor>(compName + "_LSHORT", std::vector<NetNode>{midNode, endNodes[1]}, 1e-6));
                }
                if (cOx > 0.0) {
                    netlist.addComponent(std::make_shared<Capacitor>(compName + "_C1", std::vector<NetNode>{endNodes[0], gndNode}, 0.5 * cOx));
                    netlist.addComponent(std::make_shared<Capacitor>(compName + "_C2", std::vector<NetNode>{endNodes[1], gndNode}, 0.5 * cOx));
                }
            }
        }
        catch (const std::exception& e) {
            std::cerr << "Parser Warning: Skipping malformed line entry element ["
                      << compName << "]: " << e.what() << std::endl;
        }
    }

    // Commit 3D-IC silicon die tier assignments to the unified Netlist
    for (const auto& kv : instanceTierMap) {
        netlist.setComponentTier(kv.first, kv.second);
    }
    // Resolve deferred K-cards now that all L inductors exist in netlist
    for (const auto& kCard : deferredMutualCards) {
        Inductor* ptr1 = nullptr;
        Inductor* ptr2 = nullptr;

        netlist.inspectComponents([&](Component& comp, MnaIndex) {
            if (auto* ind = dynamic_cast<Inductor*>(&comp)) {
                if (comp.getName() == kCard.l1Name) ptr1 = ind;
                if (comp.getName() == kCard.l2Name) ptr2 = ind;
            }
        });

        if (!ptr1 || !ptr2) {
            std::cerr << "Parser Warning: Mutual inductance [" << kCard.name
                      << "] references unknown inductor(s): "
                      << kCard.l1Name << ", " << kCard.l2Name << std::endl;
            continue;
        }
        netlist.addComponent(std::make_shared<MutualInductance>(kCard.name, ptr1, ptr2, kCard.kVal));
    }

    // Propagate .TEMP (and per-tier temperature overrides) to BSIM-CMG OSDI devices
    netlist.inspectComponents([&netlist](Component& comp, MnaIndex) {
        if (auto* finfet = dynamic_cast<BsimCmgFet*>(&comp)) {
            int tier = netlist.getComponentTier(comp.getName());
            finfet->setAmbientTemperature(netlist.getTierTemperatureCelsius(tier));
        }
    });
}
