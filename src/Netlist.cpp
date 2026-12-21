// Netlist.cpp
#include "freyalab/KLU.h"
#include "freyalab/BSIM.h"
#include "freyalab/Netlist.h"
#include "freyalab/CircuitComponents.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
struct NrWorkspace {
    std::vector<double> iterV;
    std::vector<double> prevIterV;
    std::vector<double> olderIterV;
    std::vector<double> searchDir;
    std::vector<double> gv;
    std::vector<double> trialV;
    std::vector<double> backupState;
    std::vector<double> backupHistoricV;

    // Small-circuit direct CSR-LU reusable buffers
    CsrMatrix L;
    CsrMatrix U;
    std::vector<int> P;
    const CsrMatrix* cachedGPtr = nullptr;
    int cachedPatternSize = -1;
    int cachedPatternNnz  = -1;

    void prepare(int n, const CsrMatrix& G, bool useKlu) {
        if (static_cast<int>(iterV.size()) != n) {
            iterV.resize(n);
            prevIterV.resize(n);
            olderIterV.resize(n);
            searchDir.resize(n);
            gv.resize(n);
            trialV.resize(n);
            backupState.resize(n);
            backupHistoricV.resize(n);
        }
        const int nnz = static_cast<int>(G.values.size());
        if (cachedGPtr != &G || cachedPatternSize != n || cachedPatternNnz != nnz) {
            if (!useKlu) {
                L.initializeFromPattern(G);
                U.initializeFromPattern(G);
                P.resize(n);
            }
            cachedGPtr        = &G;
            cachedPatternSize = n;
            cachedPatternNnz  = nnz;
        }
    }

};
} // namespace

void Netlist::addComponent(std::shared_ptr<Component> component) {

    // 1. Fail-fast safety validation on structural pointers
    if (!component) {
        throw std::invalid_argument("Netlist::addComponent - Cannot add a null component pointer.");
    }

    // 2. Scan NetNode entities for topological and numerical sanity bounds checks
    for (NetNode node : component->getNodes()) {
        if (node.id < 0) {
            throw std::runtime_error("Netlist::addComponent - Negative NetNode ID '" +
                                     std::to_string(node.id) + "' detected in component: " +
                                     component->getName());
        }
    }

    // 3. Ingest the pointer cleanly; sizing calculations are deferred to topology analysis
    components.push_back(std::move(component));
}

void Netlist::printComponentInputOutputNodes() const {
    std::cout << "\n====================================================================================\n";
    std::cout << "                     COMPONENTS NODE INPUT / OUTPUT TERMINAL MAP                    \n";
    std::cout << "====================================================================================\n";
    std::cout << std::left << std::setw(15) << "Device"
              << std::setw(18) << "Type"
              << std::setw(22) << "Input Terminal"
              << std::setw(22) << "Output Terminal"
              << "Extra Control Pins\n";
    std::cout << "------------------------------------------------------------------------------------\n";

    this->inspectComponents([](const Component& comp, MnaIndex extraIdx) {
        (void)extraIdx;
        const auto& nodes = comp.getNodes();

        std::cout << std::left << std::setw(15) << comp.getName();

        std::string typeStr = "";
        std::string inStr = "N/A";
        std::string outStr = "N/A";
        std::string extraStr = "";

        switch (comp.getType()) {
            case ComponentType::RESISTOR:
            case ComponentType::CAPACITOR:
            case ComponentType::INDUCTOR:
            case ComponentType::DIODE:
            case ComponentType::VOLTAGE_SOURCE:
            case ComponentType::CURRENT_SOURCE: {
                if (comp.getType() == ComponentType::RESISTOR)       typeStr = "Resistor";
                else if (comp.getType() == ComponentType::CAPACITOR) typeStr = "Capacitor";
                else if (comp.getType() == ComponentType::INDUCTOR)  typeStr = "Inductor";
                else if (comp.getType() == ComponentType::DIODE)     typeStr = "Diode (A->K)";
                else                                                 typeStr = "Source";

                if (nodes.size() >= 2) {
                    inStr  = std::to_string(nodes[0].id) + " [Positive/Anode]";
                    outStr = std::to_string(nodes[1].id) + " [Negative/Cathode]";
                }
                break;
            }
            case ComponentType::MOSFET:
            case ComponentType::FINFET:
            case ComponentType::RIBBONFET:
            case ComponentType::GAA_FET: {
                if (comp.getType() == ComponentType::FINFET)         typeStr = "FinFET (D-G-S)";
                else if (comp.getType() == ComponentType::RIBBONFET) typeStr = "RibbonFET (D-G-S)";
                else if (comp.getType() == ComponentType::GAA_FET)   typeStr = "GAA-FET (D-G-S)";
                else                                                 typeStr = "MOSFET (D-G-S)";

                if (nodes.size() >= 3) {
                    inStr    = std::to_string(nodes[1].id) + " [Gate]";
                    outStr   = std::to_string(nodes[0].id) + " [Drain]";
                    extraStr = "Source: " + std::to_string(nodes[2].id);
                }
                break;
            }
            case ComponentType::BJT: {
                typeStr = "BJT (C-B-E)";
                if (nodes.size() >= 3) {
                    inStr    = std::to_string(nodes[1].id) + " [Base]";
                    outStr   = std::to_string(nodes[0].id) + " [Collector]";
                    extraStr = "Emitter: " + std::to_string(nodes[2].id);
                }
                break;
            }
            case ComponentType::DIGITAL_IC: {
                typeStr = "Logic Gate";
                if (nodes.size() >= 2) {
                    // Matches BehaviorLogicGateComponent layout: [InA, (InB...), Out]
                    outStr = std::to_string(nodes.back().id) + " [Out Pin]";

                    std::string inputs = "";
                    for (size_t i = 0; i + 1 < nodes.size(); ++i) {
                        inputs += std::to_string(nodes[i].id);
                        if (i + 2 < nodes.size()) inputs += ", ";
                    }
                    inStr = inputs.empty() ? "None" : inputs + " [In Pin(s)]";
                }
                break;
            }
            default: {
                typeStr = "Primitive Component";
                if (!nodes.empty()) inStr = std::to_string(nodes[0].id);
                if (nodes.size() >= 2) outStr = std::to_string(nodes[1].id);
                break;
            }
        }

        std::cout << std::left << std::setw(18) << typeStr
                  << std::setw(22) << inStr
                  << std::setw(22) << outStr
                  << extraStr << "\n";
    });

    std::cout << "====================================================================================\n\n";
}

void Netlist::printComponentNodes() const {
    std::cout << "\n==================================================\n";
    std::cout << "          NETLIST COMPONENT NODE MAPPING          \n";
    std::cout << "==================================================\n";
    std::cout << std::left << std::setw(20) << "Component Name" << "Connected Nodes (ID: Label)\n";
    std::cout << "--------------------------------------------------\n";

    // Traverse all instantiated primitives safely using type-safe MnaIndex & NetNode
    this->inspectComponents([this](const Component& comp, MnaIndex extraIdx) {
        (void)extraIdx;

        std::cout << std::left << std::setw(20) << comp.getName();

        const auto& associatedNodes = comp.getNodes();
        if (associatedNodes.empty()) {
            std::cout << "[No nodes connected]";
        } else {
            for (size_t i = 0; i < associatedNodes.size(); ++i) {
                NetNode node = associatedNodes[i];
                std::string nodeLabel = this->getNodeName(node);
                std::cout << node.id << ":" << nodeLabel;
                if (i + 1 < associatedNodes.size()) {
                    std::cout << ", ";
                }
            }
        }
        std::cout << "\n";
    });

    std::cout << "==================================================\n\n";
}

void Netlist::analyzeTopology() {
    // 1. Scan active network components to discover the true maximum 1-based NetNode ID
    int maxNodeId = 0;
    for (const auto& comp : components) {
        if (!comp) continue;
        for (NetNode node : comp->getNodes()) {
            if (!node.isGround() && node.id > maxNodeId) {
                maxNodeId = node.id;
            }
        }
    }

    // External voltage row count equals maxNodeId (1-based NetNode 1..maxNodeId -> 0-based MnaIndex 0..maxNodeId-1)
    numNodes = maxNodeId;

    // 2. Initialize the dynamic extra row counter directly at the next available 0-based MnaIndex boundary
    int globalExtraRowCounter = numNodes;

    numExtraRows = 0;
    for (auto& comp : components) {
        if (!comp) continue;

        // Reset component internal tracking records with an invalid MnaIndex (-1)
        comp->setAssignedExtraIdx(MnaIndex{});

        int req = comp->getExtraRowRequirement();
        if (req > 0) {
            comp->allocateRows(globalExtraRowCounter);
            numExtraRows += req;
        }
    }

    // 3. Total MNA matrix system dimension equals external nodes + allocated extra branch/internal rows
    totalSize = globalExtraRowCounter;

    // 4. Auto-resolve logic levels & live supply rail node generically for any BehaviorLogicGateComponent
    double explicitRailV = -1.0;
    NetNode explicitRailNode{};
    double highestDcSourceV = -1.0;
    NetNode highestDcNode{};
    double highestAnySourceV = -1.0;
    NetNode highestAnyNode{};

    for (const auto& comp : components) {
        if (comp && comp->getType() == ComponentType::VOLTAGE_SOURCE) {
            if (const auto* vSrc = dynamic_cast<const VoltageSource*>(comp.get())) {
                const SourceType sType = vSrc->getSourceType();
                double peakV = std::max(vSrc->getValue(), vSrc->evaluateVoltageAtTime(0.0, true));

                // Inspect peak waveform amplitude for time-varying sources (e.g., PWL power-up ramps & PULSE)
                if (sType == SourceType::PULSE) {
                    peakV = std::max({peakV, vSrc->getPulseV1(), vSrc->getPulseV2()});
                } else if (sType == SourceType::PWL) {
                    for (const auto& pt : vSrc->getPwlPoints()) {
                        peakV = std::max(peakV, pt.second);
                    }
                } else if (sType == SourceType::SIN) {
                    const auto& s = vSrc->getSinParameters();
                    peakV = std::max(peakV, s.vo + std::abs(s.va));
                } else if (sType == SourceType::EXP) {
                    const auto& e = vSrc->getExpParameters();
                    peakV = std::max({peakV, e.v1, e.v2});
                }

                if (peakV <= 0.0) continue;

                std::string upperName = vSrc->getName();
                std::transform(upperName.begin(), upperName.end(), upperName.begin(),
                               [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

                const bool isExplicitRail =
                    (upperName.find("VDD") != std::string::npos ||
                     upperName.find("VCC") != std::string::npos ||
                     upperName.find("VSUP") != std::string::npos);

                NetNode posNode = (!vSrc->getNodes().empty()) ? vSrc->getNodes()[0] : NetNode{};

                if (isExplicitRail) {
                    if (peakV >= explicitRailV) {
                        explicitRailV = peakV;
                        explicitRailNode = posNode;
                    }
                } else if (sType == SourceType::DC || sType == SourceType::AC) {
                    if (peakV >= highestDcSourceV) {
                        highestDcSourceV = peakV;
                        highestDcNode = posNode;
                    }
                } else {
                    if (peakV >= highestAnySourceV) {
                        highestAnySourceV = peakV;
                        highestAnyNode = posNode;
                    }
                }
            }
        }
    }

    // Priority: 1) Explicit rail (VDD/VCC/VSUP), 2) Highest DC/AC source, 3) Highest transient t=0 bias, 4) Safe fallback
    double resolvedSupplyV = 5.0;
    NetNode resolvedSupplyNode{};
    if (explicitRailV > 0.0) {
        resolvedSupplyV = explicitRailV;
        resolvedSupplyNode = explicitRailNode;
    } else if (highestDcSourceV > 0.0) {
        resolvedSupplyV = highestDcSourceV;
        resolvedSupplyNode = highestDcNode;
    } else if (highestAnySourceV > 0.0) {
        resolvedSupplyV = highestAnySourceV;
        resolvedSupplyNode = highestAnyNode;
    }

    for (auto& comp : components) {
        if (auto* gate = dynamic_cast<BehaviorLogicGateComponent*>(comp.get())) {
            if (gate->hasAutoLevels()) {
                gate->resolveAutoLevels(resolvedSupplyV, resolvedSupplyNode);
            } else if (!resolvedSupplyNode.isGround()) {
                // Clamp dynamically to live VDD during power-up ramps even when VHIGH is explicit
                gate->setSupplyNode(resolvedSupplyNode);
            }
        }
    }
}


void Netlist::buildSparsityPattern() {
    // 1. Establish precise topological dimensions and allocate internal component indices
    analyzeTopology();

    std::vector<std::pair<MnaIndex, MnaIndex>> typedPattern;
    typedPattern.reserve(totalSize * 6);

    // 2. Map standard main structural diagonals firmly to guarantee matrix regular stability
    for (int i = 0; i < totalSize; ++i) {
        MnaIndex diag{ i };
        typedPattern.push_back({diag, diag});
    }

    // 3. Accumulate structural component coordinate footprints using type-safe MnaIndex
    for (auto& comp : components) {
        if (!comp) continue;

        MnaIndex assignedIdx = comp->getAssignedExtraIdx();
        comp->getSparsityPattern(typedPattern, assignedIdx);
    }

    // 3b. Reserve EM S11 -> Y_EM(omega) back-annotation port non-zero slots
    if (emBackAnnotation.enabled) {
        MnaIndex idxP = MnaIndex::fromNetNode(emBackAnnotation.portPos);
        MnaIndex idxN = MnaIndex::fromNetNode(emBackAnnotation.portNeg);
        if (idxP.isValid()) typedPattern.push_back({idxP, idxP});
        if (idxN.isValid()) typedPattern.push_back({idxN, idxN});
        if (idxP.isValid() && idxN.isValid()) {
            typedPattern.push_back({idxP, idxN});
            typedPattern.push_back({idxN, idxP});
        }
    }

    // 4. Unwrap validated MnaIndex pairs into raw 0-based integers at the CsrMatrix boundary
    std::vector<std::pair<int, int>> rawPattern;
    rawPattern.reserve(typedPattern.size());
    for (const auto& entry : typedPattern) {
        if (entry.first.isValid() && entry.second.isValid()) {
            rawPattern.push_back({entry.first.idx, entry.second.idx});
        }
    }

    // 5. Seal footprint matrix models and allocate memory buffers to identical structural horizons
    G.initialize(totalSize, rawPattern);
    B.assign(totalSize, 0.0);
    stateV.assign(totalSize, 0.0);
    historicV.assign(totalSize, 0.0);
    midpointV.assign(totalSize, 0.0);

    // 6. Adaptive Solver Selection: Activate cached BTF + AMD KLU for large VLSI circuits
    if (totalSize >= KluSolver::KLU_ACTIVATION_THRESHOLD) {
        useKluBackend = true;
        kluCache = KluSolver::analyzeSymbolic(G);
    } else {
        useKluBackend = false;
        kluCache = KluSymbolicContext{};
    }

    // 7. Partition OSDI FinFETs vs other components for zero-allocation OpenMP stamping
    cachedOsdiFets.clear();
    cachedOtherComps.clear();
    cachedOsdiFets.reserve(components.size());
    cachedOtherComps.reserve(components.size());
    for (const auto& comp : components) {
        if (!comp) continue;
        if (auto* fet = dynamic_cast<BsimCmgFet*>(comp.get())) {
            if (fet->isUsingOsdi()) {
                cachedOsdiFets.push_back(fet);
                continue;
            }
        }
        cachedOtherComps.push_back(comp.get());
    }
}


void Netlist::inspectComponents(std::function<void(const Component&, MnaIndex extraIdx)> callback) const {
    for (const auto& comp : components) {
        if (comp) {
            callback(*comp, comp->getAssignedExtraIdx());
        }
    }
}
bool Netlist::runNewtonRaphson(MnaMatrixContext& ctx, int maxIter, double relTol, double absTol) {
    lastNrIterations = 0;
    lastResidualNorm = 0.0;

    thread_local NrWorkspace ws;
    ws.prepare(totalSize, G, useKluBackend);

    auto& iterV      = ws.iterV;
    auto& prevIterV  = ws.prevIterV;
    auto& olderIterV = ws.olderIterV;
    auto& searchDir  = ws.searchDir;
    auto& gv         = ws.gv;
    auto& trialV     = ws.trialV;
    auto& L          = ws.L;
    auto& U          = ws.U;
    auto& P          = ws.P;

    std::copy(stateV.begin(), stateV.end(), iterV.begin());
    std::copy(stateV.begin(), stateV.end(), prevIterV.begin());
    std::fill(olderIterV.begin(), olderIterV.end(), 0.0);
    std::fill(searchDir.begin(), searchDir.end(), 0.0);

    constexpr double K_BOLTZMANN = 1.380649e-23;
    constexpr double Q_ELECTRON  = 1.602176634e-19;
    constexpr double VT_PER_KELVIN = K_BOLTZMANN / Q_ELECTRON;

    // Evaluates Jacobian G(v), RHS B(v), and exact KCL residual norm ||F(v)||_2 ONLY when needed
    auto stampSystem = [&](const std::vector<double>& vEval, bool computeNorm, bool isTrial = false) -> double {
        G.zero();
        std::fill(B.begin(), B.end(), 0.0);

        if (useKluBackend) {
            ctx.isTrialEvaluation = isTrial;
        }
        ctx.currentIterV = const_cast<std::vector<double>*>(&vEval);
        ctx.historicStepV = (ctx.orderStep == 0) ? &prevIterV : &historicV;

        const double baseTempC = ctx.ambientTempCelsius;
        const double baseVt    = ctx.thermalVoltage;
        const bool hasPerTierTemps = !tierTemperatureCelsius.empty();

        const int numOsdiFets = static_cast<int>(cachedOsdiFets.size());
        if (useKluBackend && !hasPerTierTemps && numOsdiFets >= 512) {
            ctx.assignedExtraIdx = MnaIndex{};
            BsimCmgFet** fetPtrs = cachedOsdiFets.data();
            #pragma omp parallel for schedule(static) num_threads(4)
            for (int f = 0; f < numOsdiFets; ++f) {
                fetPtrs[f]->evaluateOsdiForParallelStamp(ctx);
            }
            for (int f = 0; f < numOsdiFets; ++f) {
                fetPtrs[f]->scatterCachedOsdiStamp(ctx);
            }
            for (Component* comp : cachedOtherComps) {
                ctx.assignedExtraIdx = comp->getAssignedExtraIdx();
                comp->stamp(ctx);
            }
        } else {
            for (auto& comp : components) {
                if (comp) {
                    if (hasPerTierTemps) {
                        int tier = getComponentTier(comp->getName());
                        double tierTempC = getTierTemperatureCelsius(tier);
                        ctx.ambientTempCelsius = tierTempC;
                        ctx.thermalVoltage = VT_PER_KELVIN * (tierTempC + 273.15);
                    }
                    ctx.assignedExtraIdx = comp->getAssignedExtraIdx();
                    comp->stamp(ctx);
                }
            }
        }

        if (hasPerTierTemps) {
            ctx.ambientTempCelsius = baseTempC;
            ctx.thermalVoltage     = baseVt;
        }

        // Apply GMIN across ALL MNA equations (including internal BSIM-CMG OSDI nodes)
        for (int i = 0; i < totalSize; ++i) {
            G.addValue(i, i, 1e-12);
        }

        if (useKluBackend) {
            ctx.isTrialEvaluation = false;
        }

        if (!computeNorm) {
            return 0.0;
        }

        gv = G.multiply(vEval);
        double normSq = 0.0;
        for (int i = 0; i < totalSize; ++i) {
            double r = gv[i] - B[i];
            normSq += r * r;
        }
        return std::sqrt(normSq);
    };

    const double maxAllowedNodeStep = 0.5;
    const double oscCap = 0.025;
    const int clampLimit = numNodes;

    for (int iter = 0; iter < maxIter; ++iter) {
        // 1 & 2. Assemble Jacobian G(iterV) and RHS B(iterV); skip residual norm on KLU path
        double baseResNorm = stampSystem(iterV, !useKluBackend, false);

        // 3 & 4. Adaptive Linear Solve: Cached BTF+AMD KLU vs Direct CSR LU
        std::vector<double> solvedV;
        if (useKluBackend) {
            if (!KluSolver::factorizeNumeric(G, kluCache)) {
                return false; // Matrix structural singularity hit
            }
            solvedV = KluSolver::solveNumeric(kluCache, B);
        } else {
            P.assign(totalSize, 0);
            if (!CircuitMath::luFactorize(G, L, U, P)) {
                return false; // Matrix structural singularity hit
            }
            solvedV = CircuitMath::luSolve(L, U, P, B);
        }

        if (solvedV.size() != static_cast<size_t>(totalSize)) {
            return false;
        }

        // 5a. Compute SPICE-clamped Newton search direction dV without heap allocations
        std::swap(olderIterV, prevIterV);
        std::copy(iterV.begin(), iterV.end(), prevIterV.begin());

        double maxRawDelta = 0.0;
        double maxNodeSearchDelta = 0.0;

        for (int i = 0; i < totalSize; ++i) {
            double rawDelta = solvedV[i] - prevIterV[i];
            double absRaw = std::abs(rawDelta);
            if (absRaw > maxRawDelta) {
                maxRawDelta = absRaw;
            }

            double limitedDelta = rawDelta;
            if (i < clampLimit) {
                if (absRaw > maxAllowedNodeStep) {
                    limitedDelta = (rawDelta > 0.0) ? maxAllowedNodeStep : -maxAllowedNodeStep;
                }
                if (iter >= 2) {
                    double lastStep = prevIterV[i] - olderIterV[i];
                    if (lastStep * limitedDelta < -1e-12) {
                        limitedDelta *= 0.4;
                        if (std::abs(limitedDelta) > oscCap) {
                            limitedDelta = (limitedDelta > 0.0) ? oscCap : -oscCap;
                        }
                    }
                }
                if (i < numNodes) {
                    double absLim = std::abs(limitedDelta);
                    if (absLim > maxNodeSearchDelta) {
                        maxNodeSearchDelta = absLim;
                    }
                }
            }
            searchDir[i] = limitedDelta;
        }

        // 5b. Step Damping:
        // - Small circuits (< 300): Keep exact original Global Armijo Backtracking Line Search untouched
        // - Large KLU+OSDI meshes (>= 300): Use proportional node-voltage damping
        double alpha = 1.0;
        if (useKluBackend) {
            if (maxNodeSearchDelta > maxAllowedNodeStep) {
                alpha = maxAllowedNodeStep / maxNodeSearchDelta;
            }
        } else {
            constexpr double c1Armijo = 1e-4;
            constexpr double alphaMin = 1.0 / 1024.0; // Exact 11 trial steps for small circuits

            if (baseResNorm > 1e-12) {
                bool armijoAccepted = false;
                while (alpha >= alphaMin) {
                    for (int i = 0; i < totalSize; ++i) {
                        trialV[i] = prevIterV[i] + alpha * searchDir[i];
                    }
                    double trialResNorm = stampSystem(trialV, true, true);
                    if (std::isfinite(trialResNorm) && trialResNorm <= (1.0 - c1Armijo * alpha) * baseResNorm) {
                        armijoAccepted = true;
                        break; // Armijo sufficient decrease satisfied
                    }
                    alpha *= 0.5;
                }
                if (!armijoAccepted) {
                    alpha = (maxRawDelta < 1e-2) ? 1.0 : 0.5;
                }
            }
        }

        // Commit accepted step and check KCL + voltage delta convergence
        bool converged = useKluBackend ? (alpha >= 0.5) : true;
        double maxStepResidual = 0.0;
        for (int i = 0; i < totalSize; ++i) {
            double appliedDelta = alpha * searchDir[i];
            iterV[i] = prevIterV[i] + appliedDelta;
            double absApplied = std::abs(appliedDelta);
            if (absApplied > maxStepResidual) {
                maxStepResidual = absApplied;
            }

            if (converged) {
                double currentAbsTol = (i < numNodes) ? absTol : 1e-3;
                double allowedTolerance = currentAbsTol + relTol * std::max(std::abs(iterV[i]), std::abs(prevIterV[i]));
                if (useKluBackend) {
                    if (absApplied > allowedTolerance) {
                        converged = false;
                    }
                } else {
                    if (absApplied > allowedTolerance || std::abs(searchDir[i]) > allowedTolerance * 5.0) {
                        converged = false;
                    }
                }
            }
        }

        lastNrIterations = iter + 1;
        lastResidualNorm = maxStepResidual;

        if (converged) {
            std::copy(iterV.begin(), iterV.end(), stateV.begin()); // Zero-allocation commit
            ctx.currentIterV = &stateV;
            ctx.historicStepV = &historicV;
            return true;
        }
    }

    ctx.currentIterV = &stateV;
    ctx.historicStepV = &historicV;
    return false; // Loop exceeded max iterations without converging
}


// mathematically correct and robust 
double Netlist::estimateLocalTruncationError(double dt, double gamma, double relTol, double absTol) {
    (void)dt;

    // Explicit TR-BDF2 third-order error factor formulation components
    const double factor   = 1.0 / (3.0 * (2.0 - gamma));
    const double termMid  = 1.0 / gamma;
    const double termHist = (1.0 - gamma) / gamma;

    double maxNormalizedError = 0.0;

    // Evaluate TR-BDF2 Local Truncation Error strictly on differential node voltages
    // (rows >= numNodes are algebraic branch currents like I_Vdd/I_Vin, not integrated states)
    for (int i = 0; i < numNodes; ++i) {
        MnaIndex row{ i };
        if (!row.isValid()) continue;

        double vState = getSafeExtraValue(stateV, row);
        double vMid   = getSafeExtraValue(midpointV, row);
        double vHist  = getSafeExtraValue(historicV, row);

        // TR-BDF2 Local Truncation Error polynomial formulation
        double rawError = factor * std::abs(vState - (vMid * termMid) + (vHist * termHist));
        if (rawError <= 0.0) continue;

        double maxVal = std::max({std::abs(vState), std::abs(vMid), std::abs(vHist)});

        double tol = absTol + relTol * maxVal;

        if (tol < 1e-12) {
            tol = 1e-12;
        }

        double normalizedError = rawError / tol;
        if (normalizedError > maxNormalizedError) {
            maxNormalizedError = normalizedError;
        }
    }

    // Returns the maximum local distortion scale; if <= 1.0, the time step is accepted
    return maxNormalizedError;
}

// good and robust and no structural bugs
void Netlist::simulate(const NetlistSimulationOptions& options) {
    if (!options.useInitialConditions || totalSize <= 0 || static_cast<int>(stateV.size()) != totalSize) {
        buildSparsityPattern();
    }

    double t = options.startTime;
    double dt = options.initialDt;
    const double gamma = 2.0 - std::sqrt(2.0);

    // Reuse pre-allocated workspace buffers to avoid heap thrashing during step rejections
    thread_local NrWorkspace simWs;
    simWs.prepare(totalSize, G, useKluBackend);
    auto& backupState     = simWs.backupState;
    auto& backupHistoricV = simWs.backupHistoricV;

    // Build integration context with type-safe MnaIndex{} and active SPICE .TEMP registers
    MnaMatrixContext ctx{
        G,
        B,
        &stateV,
        &historicV,
        &midpointV,
        t,
        dt,
        0,
        MnaIndex{},
        ambientTempCelsius,
        getThermalVoltage()
    };

    if (!options.useInitialConditions) {
        // ====================================================================
        // STEP 1: INITIAL STABLE DC OPERATING POINT
        // ====================================================================
        std::cout << "[SOLVER] Executing Initial Static Operating Point (DC Analysis)..." << std::endl;
        ctx.orderStep = 0;
        ctx.time = t;
        ctx.dt = 0.0;
        ctx.historicStepV = &stateV;
        ctx.midpointStepV = &stateV;
        ctx.currentIterV = &stateV;

        if (!runNewtonRaphson(ctx, 100, options.relTol, options.absTol)) {
            throw std::runtime_error("Critical Solver Error: DC Operating Point calculation diverged.");
        }

        historicV = stateV;
        midpointV = stateV;

        // Initialize dynamic companion states (q_hist_n / i_hist_n / OSDI states) at t=0
        for (auto& comp : components) {
            if (!comp) continue;
            ctx.assignedExtraIdx = comp->getAssignedExtraIdx();
            comp->updateHistory(ctx);
        }

        std::cout << "[SOLVER] DC Operating Point converged. Launching transient time loop..." << std::endl;
    }
    // ====================================================================
    // STEP 2: TIME DOMAIN SIMULATION STEPPING LOOP
    // ====================================================================
    // Cap maxDt to at least 20 samples per period for active SIN/SFFM/AM carriers
    double effectiveMaxDt = options.maxDt;
    for (const auto& comp : components) {
        if (const auto* vSrc = dynamic_cast<const VoltageSource*>(comp.get())) {
            const SourceType sType = vSrc->getSourceType();
            double carrierFreq = 0.0;
            if (sType == SourceType::SIN)       carrierFreq = vSrc->getSinParameters().freq;
            else if (sType == SourceType::SFFM) carrierFreq = vSrc->getSffmParameters().fc;
            else if (sType == SourceType::AM)   carrierFreq = vSrc->getAmParameters().fc;

            if (carrierFreq > 0.0) {
                effectiveMaxDt = std::min(effectiveMaxDt, 1.0 / (20.0 * carrierFreq));
            }
        }
    }
    effectiveMaxDt = std::max(effectiveMaxDt, options.minDt);
    dt = std::min(dt, effectiveMaxDt);

    constexpr double TIME_SLACK = 1e-15;
    std::copy(historicV.begin(), historicV.end(), backupHistoricV.begin()); // Fix 3: Protect historicV against partial-step drift

    while (t < (options.stopTime - TIME_SLACK)) {
        // Fix 1a: Ignore stale breakpoints at or behind (t + TIME_SLACK) to prevent 0-width loops
        double nextTarget = options.stopTime;
        for (const auto& comp : components) {
            if (comp) {
                double bp = comp->getNextBreakpoint(t + TIME_SLACK);
                if (bp > t + TIME_SLACK) {
                    nextTarget = std::min(nextTarget, bp);
                }
            }
        }

        // Fix 2: Remember pre-breakpoint dt so landing on a corner doesn't choke future steps
        double preBreakpointDt = dt;
        bool clippedToBreakpoint = false;

        if (t + dt >= nextTarget - TIME_SLACK) {
            double distToTarget = nextTarget - t;
            if (distToTarget > TIME_SLACK) {
                dt = std::min(options.stopTime - t, distToTarget);
                clippedToBreakpoint = true;
            }
        }

        std::copy(stateV.begin(), stateV.end(), backupState.begin());
        std::copy(historicV.begin(), historicV.end(), backupHistoricV.begin());

        // Freeze charge/flux/OSDI state layers across dynamic primitives before stepping
        for (auto& comp : components) {
            if (comp) comp->saveCheckpoint();
        }

        auto rejectAndShrinkStep = [&](const char* failureReason) -> bool {
            double effectiveFloor = options.minDt;
            if (dt <= effectiveFloor * (1.0 + 1e-9)) {
                throw std::runtime_error(failureReason);
            }
            dt = std::max(dt * 0.5, effectiveFloor);
            std::copy(backupState.begin(), backupState.end(), stateV.begin());
            std::copy(backupHistoricV.begin(), backupHistoricV.end(), historicV.begin());
            std::copy(backupHistoricV.begin(), backupHistoricV.end(), midpointV.begin());
            for (auto& comp : components) {
                if (comp) comp->restoreCheckpoint();
            }
            return true;
        };
        // --------------------------------------------------------------------
        // PHASE 1: TRAPEZOIDAL COMPANION SUBSTEP (t -> t + gamma*dt)
        // --------------------------------------------------------------------
        ctx.time = t + gamma * dt;
        ctx.dt = dt;
        ctx.orderStep = 1;
        ctx.historicStepV = &historicV;
        ctx.midpointStepV = nullptr;
        ctx.currentIterV = &stateV;

        if (!runNewtonRaphson(ctx, options.maxIterations, options.relTol, options.absTol)) {
            rejectAndShrinkStep("Fatal Error: Phase 1 Newton-Raphson failed at minimum timestep limit.");
            continue;
        }
        midpointV = stateV;

        // Capture midpoint history updates (q_hist_nc / i_hist_nc / OSDI midpoint state)
        for (auto& comp : components) {
            if (!comp) continue;
            ctx.assignedExtraIdx = comp->getAssignedExtraIdx();
            comp->updateHistory(ctx);
        }

        // --------------------------------------------------------------------
        // PHASE 2: BDF2 COMPANION BOUNDARY STEP (t + gamma*dt -> t + dt)
        // --------------------------------------------------------------------
        const double extrapRatio = (1.0 - gamma) / gamma;
        for (size_t i = 0; i < stateV.size(); ++i) {
            stateV[i] = midpointV[i] + extrapRatio * (midpointV[i] - historicV[i]);
        }

        ctx.time = t + dt;
        ctx.dt = dt;
        ctx.orderStep = 2;
        ctx.midpointStepV = &midpointV;
        ctx.historicStepV = &historicV;

        if (!runNewtonRaphson(ctx, options.maxIterations, options.relTol, options.absTol)) {
            rejectAndShrinkStep("Fatal Error: Phase 2 Newton-Raphson failed at minimum timestep limit.");
            continue;
        }

        // --------------------------------------------------------------------
        // LOCAL TRUNCATION ERROR CONTROL CHECK
        // --------------------------------------------------------------------
        double error = estimateLocalTruncationError(dt, gamma, options.relTol, options.absTol);
        double targetError = 1.0;

        if (error > targetError) {
            rejectAndShrinkStep(("Fatal Error: Timestep truncation violation hit hard floor limit: " + std::to_string(dt)).c_str());
            continue;
        }

        // Commit permanent history state variables
        for (auto& comp : components) {
            if (!comp) continue;
            ctx.assignedExtraIdx = comp->getAssignedExtraIdx();
            comp->updateHistory(ctx);
        }

        std::copy(stateV.begin(), stateV.end(), historicV.begin());
        t += dt;

        std::cout << "[STEP] Time: " << t << " s | Step Width (dt): " << dt << " s | Normalized LTE: " << error << std::endl;

        // Fix 2 (continued): Restore pre-breakpoint dt scale after hitting a corner cleanly
        double baseNextDt = clippedToBreakpoint ? std::max(dt, 0.5 * preBreakpointDt) : dt;

        // Smoothly adjust next timestep using an LTE-driven scaling window
        if (error > 0.0) {
            double safeFactor = 0.9 * std::pow(targetError / error, 1.0 / 3.0);
            safeFactor = std::max(0.3, std::min(2.0, safeFactor));
            dt = std::min(effectiveMaxDt, std::max(options.minDt, baseNextDt * safeFactor));
        } else {
            dt = std::min(effectiveMaxDt, std::max(options.minDt, baseNextDt * 2.0));
        }
    }

    std::cout << "[SOLVER] Transient simulation successfully completed." << std::endl;
}
