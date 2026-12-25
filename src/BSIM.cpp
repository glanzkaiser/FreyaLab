// BSIM.cpp
#include "freyalab/BSIM.h"
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstring>
#include <iostream>

#if defined(_WIN32)
    #define NOMINMAX
    #include <windows.h>
#else
    #include <dlfcn.h>
#endif

namespace {
    constexpr double EPS_OX_SIO2    = 3.9 * 8.854187817e-12; // F/m
    constexpr double V_THERMAL_300K = 0.025851991;           // kT/q at 300 K (V)
    constexpr double GMIN_FLOOR     = 1e-12;                 // Minimum conductance (S)
    constexpr double TR_GAMMA       = 2.0 - 1.4142135623730951; // TR-BDF2 gamma = 2 - sqrt(2)

    inline void safeSoftplus(double x, double& sp, double& dsp_dx) {
        if (x > 40.0) {
            sp = x;
            dsp_dx = 1.0;
        } else if (x < -40.0) {
            sp = std::exp(x);
            dsp_dx = sp;
        } else {
            double ex = std::exp(x);
            sp = std::log1p(ex);
            dsp_dx = ex / (1.0 + ex);
        }
    }

    std::string toUpperStr(const std::string& s) {
        std::string out = s;
        std::transform(out.begin(), out.end(), out.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        return out;
    }

    // Helper to construct OSDI v0.4 simulation parameters ($simparam: gmin & temp in Kelvin)
    struct DefaultOsdiSimParas {
        std::array<char, 5> gminName{'g', 'm', 'i', 'n', '\0'};
        std::array<char, 5> tempName{'t', 'e', 'm', 'p', '\0'};
        std::array<char*, 3> names{gminName.data(), tempName.data(), nullptr};
        std::array<double, 2> vals{GMIN_FLOOR, 300.15};
        std::array<char*, 1> emptyStr{nullptr};
        OsdiSimParas paras{};

        explicit DefaultOsdiSimParas(double tempCelsius = 27.0) {
            vals[1]         = tempCelsius + 273.15; // OpenVAF $temperature expects Kelvin
            paras.names     = names.data();
            paras.vals      = vals.data();
            paras.names_str = emptyStr.data();
            paras.vals_str  = emptyStr.data();
        }
    };


    // Binds OSDI v0.4 resistive & reactive Jacobian double* pointers inside instBuf
    void bindOsdiJacobianSlots(const OsdiDescriptor* desc,
                               uint8_t* instBuf,
                               std::vector<double>& resistSlots,
                               std::vector<double>& reactSlots) {
        const uint32_t nJac = desc->num_jacobian_entries;
        resistSlots.assign(nJac, 0.0);
        reactSlots.assign(nJac, 0.0);

        auto** resistPtrArray = reinterpret_cast<double**>(instBuf + desc->jacobian_ptr_resist_offset);
        for (uint32_t e = 0; e < nJac; ++e) {
            const OsdiJacobianEntry& entry = *(desc->jacobian_entries + e);
            *(resistPtrArray + e) = &resistSlots[e];
            if (entry.flags & JACOBIAN_ENTRY_REACT) {
                auto** reactSlotPtr = reinterpret_cast<double**>(instBuf + entry.react_ptr_off);
                *reactSlotPtr = &reactSlots[e];
            }
        }
    }

    // Rebinds existing pre-sized Jacobian slot buffers without reallocating
    inline void rebindOsdiJacobianSlotsFast(const OsdiDescriptor* desc,
                                            uint8_t* instBuf,
                                            std::vector<double>& resistSlots,
                                            std::vector<double>& reactSlots) {
        const uint32_t nJac = desc->num_jacobian_entries;
        auto** resistPtrArray = reinterpret_cast<double**>(instBuf + desc->jacobian_ptr_resist_offset);
        for (uint32_t e = 0; e < nJac; ++e) {
            const OsdiJacobianEntry& entry = *(desc->jacobian_entries + e);
            resistPtrArray[e] = &resistSlots[e];
            if (entry.flags & JACOBIAN_ENTRY_REACT) {
                auto** reactSlotPtr = reinterpret_cast<double**>(instBuf + entry.react_ptr_off);
                *reactSlotPtr = &reactSlots[e];
            }
        }
    }

    // Zero-allocation reusable workspace for BsimCmgFet::stamp & updateHistory
    struct BsimEvalScratch {
        std::vector<double> prevSolve;
        std::vector<double> currentState;
        std::vector<double> resistRhs;
        std::vector<double> qCurr;
        std::vector<uint8_t> trialInstBuf;
        std::vector<MnaIndex> nodeMnaMap;

        void ensureNodes(uint32_t totalNodes) {
            if (prevSolve.size() < totalNodes) {
                prevSolve.resize(totalNodes);
                resistRhs.resize(totalNodes);
                qCurr.resize(totalNodes);
                nodeMnaMap.resize(totalNodes);
            }
        }

        void ensureStates(uint32_t numStates) {
            if (currentState.size() < numStates) {
                currentState.resize(numStates);
            }
        }
    };
}

// ============================================================================
// BsimCmgOsdiLoader Implementation
// ============================================================================

BsimCmgOsdiLoader::~BsimCmgOsdiLoader() {
    unload();
}

BsimCmgOsdiLoader& BsimCmgOsdiLoader::getGlobalInstance() {
    static BsimCmgOsdiLoader instance;
    if (!instance.attemptedLoad) {
        instance.attemptedLoad = true;
        if (!instance.load("models/bsimcmg.osdi") &&
            !instance.load("bsimcmg.osdi") &&
            !instance.load("/usr/include/freyalab/models/bsimcmg.osdi") &&
            !instance.load("/usr/local/share/freyalab/models/bsimcmg.osdi")) {
            std::cout << "[FreyaLab BSIM] 'bsimcmg.osdi' not found. "
                      << "Using built-in Phase-1 BSIM-CMG analytical physics engine.\n";
        }
    }
    return instance;
}


bool BsimCmgOsdiLoader::load(const std::string& osdiPath) {
    unload();

#if defined(_WIN32)
    HMODULE mod = LoadLibraryA(osdiPath.c_str());
    if (!mod) return false;
    libHandle = static_cast<void*>(mod);

    auto* numDescPtr = reinterpret_cast<const uint32_t*>(GetProcAddress(mod, "OSDI_NUM_DESCRIPTORS"));
    auto* descArray  = reinterpret_cast<const OsdiDescriptor*>(GetProcAddress(mod, "OSDI_DESCRIPTORS"));
#else
    void* mod = dlopen(osdiPath.c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!mod) return false;
    libHandle = mod;

    auto* numDescPtr = reinterpret_cast<const uint32_t*>(dlsym(mod, "OSDI_NUM_DESCRIPTORS"));
    auto* descArray  = reinterpret_cast<const OsdiDescriptor*>(dlsym(mod, "OSDI_DESCRIPTORS"));
#endif

    if (!numDescPtr || !descArray || *numDescPtr == 0) {
        unload();
        return false;
    }

    // Locate the bsimcmg descriptor inside the OSDI descriptor table
    for (uint32_t i = 0; i < *numDescPtr; ++i) {
        const OsdiDescriptor* cand = descArray + i;
        std::string modName = cand->name ? toUpperStr(cand->name) : "";
        if (modName.find("BSIMCMG") != std::string::npos || *numDescPtr == 1) {
            descriptor = cand;
            break;
        }
    }

    if (!descriptor) {
        unload();
        return false;
    }

    std::cout << "[FreyaLab BSIM] Loaded OSDI compiled model '" << descriptor->name
              << "' from '" << osdiPath << "' (" << descriptor->num_params << " parameters).\n";
    return true;
}

void BsimCmgOsdiLoader::unload() {
    if (libHandle) {
#if defined(_WIN32)
        FreeLibrary(static_cast<HMODULE>(libHandle));
#else
        dlclose(libHandle);
#endif
        libHandle = nullptr;
    }
    descriptor = nullptr;
}

// ============================================================================
// BsimCmgFet Constructor & OSDI Setup (OSDI v0.4)
// ============================================================================

BsimCmgFet::BsimCmgFet(const std::string& name,
                       const std::vector<NetNode>& nodes,
                       ComponentType subType,
                       const BsimCmgParameters& modelParams)
    : Component(name, subType, nodes), params(modelParams) {
    if (subType == ComponentType::GAA_FET || subType == ComponentType::RIBBONFET) {
        params.geomod = MultiGateGeometry::GAA_NANOSHEET;
    }

    const int safeNfin = std::max(1, params.NFIN);
    const double safeEot = std::max(params.EOT, 1e-10);
    cox = EPS_OX_SIO2 / safeEot;

    if (params.geomod == MultiGateGeometry::GAA_NANOSHEET) {
        weff = static_cast<double>(safeNfin) * 2.0 * (params.WSHEET + params.TFIN);
    } else {
        weff = static_cast<double>(safeNfin) * (2.0 * params.HFIN + params.TFIN);
    }

    // Attempt binding to compiled BSIM-CMG 112.1.0 OSDI library
    BsimCmgOsdiLoader& loader = BsimCmgOsdiLoader::getGlobalInstance();
    if (loader.isLoaded()) {
        osdiDesc = loader.getDescriptor();
        setupOsdiBuffers();
    }
}

void BsimCmgFet::setOsdiParamByName(const std::string& paramName, double val) {
    if (!osdiDesc) return;
    std::string target = toUpperStr(paramName);

    for (uint32_t i = 0; i < osdiDesc->num_params; ++i) {
        const OsdiParamOpvar& p = *(osdiDesc->param_opvar + i);
        uint32_t kind = p.flags & PARA_KIND_MASK;
        if (kind != PARA_KIND_MODEL && kind != PARA_KIND_INST) {
            continue;
        }

        bool matched = false;
        for (uint32_t a = 0; a < p.num_alias + 1; ++a) {
            const char* aliasPtr = *(p.name + a);
            if (aliasPtr && toUpperStr(aliasPtr) == target) {
                matched = true;
                break;
            }
        }
        if (!matched) continue;

        uint32_t baseType = p.flags & PARA_TY_MASK;
        auto writeTypedVal = [&](void* ptr) {
            if (!ptr) return;
            if (baseType == PARA_TY_REAL) {
                *reinterpret_cast<double*>(ptr) = val;
            } else if (baseType == PARA_TY_INT) {
                *reinterpret_cast<int32_t*>(ptr) = static_cast<int32_t>(std::llround(val));
            }
        };

        if (kind == PARA_KIND_MODEL) {
            writeTypedVal(osdiDesc->access(nullptr, modelData.data(), i, ACCESS_FLAG_SET));
        } else if (kind == PARA_KIND_INST) {
            writeTypedVal(osdiDesc->access(instanceData.data(), modelData.data(), i, ACCESS_FLAG_SET | ACCESS_FLAG_INSTANCE));
        }

    }
}

void BsimCmgFet::setupOsdiBuffers() {
    if (!osdiDesc) return;

    modelData.assign(osdiDesc->model_size, 0);
    instanceData.assign(osdiDesc->instance_size, 0);

    // 1. Apply default & geometry parameters before setup_model / setup_instance
    // BSIM-CMG 112.1.0 uses DEVTYPE (1 = NMOS, 0 = PMOS); legacy BSIM uses TYPE (1 = NMOS, -1 = PMOS)
    setOsdiParamByName("DEVTYPE", params.isNChannel ? 1.0 : 0.0);
    setOsdiParamByName("TYPE",    params.isNChannel ? 1.0 : -1.0);
    setOsdiParamByName("GEOMOD",  static_cast<double>(static_cast<int>(params.geomod)));
    setOsdiParamByName("L",       params.L);
    setOsdiParamByName("TFIN",    params.TFIN);
    setOsdiParamByName("TSHEET",  params.TFIN);   // BSIM-CMG GEOMOD=2 nanosheet thickness parameter
    setOsdiParamByName("HFIN",    params.HFIN);
    setOsdiParamByName("WSHEET",  params.WSHEET);
    setOsdiParamByName("NFIN",    static_cast<double>(params.NFIN));
    setOsdiParamByName("EOT",     params.EOT);
    setOsdiParamByName("NFACTOR", params.NFACTOR);
    setOsdiParamByName("ETA0",    params.ETA0);
    setOsdiParamByName("U0",      params.U0);
    setOsdiParamByName("VSAT",    params.VSAT);
    setOsdiParamByName("PCLM",    params.PCLM);

    // BSIM-CMG 112.1.0 controls threshold voltage via gate workfunction PHIG (in eV), not VTH0.
    // Convert VTH0 -> PHIG when PHIG is not explicitly specified in the .MODEL card:
    // Silicon conduction band edge ~ 4.05 eV (NMOS), valence band edge ~ 5.21 eV (PMOS).
    if (!params.rawOverrides.count("PHIG")) {
        double vthTarget = std::abs(params.VTH0);
        double mappedPhig = params.isNChannel
            ? (4.05 + vthTarget)   // e.g., VTH0 = +0.28 V -> PHIG = 4.33 eV
            : (5.21 - vthTarget);  // e.g., VTH0 = -0.28 V -> PHIG = 4.93 eV
        setOsdiParamByName("PHIG", mappedPhig);
    }

    // Default intrinsic channel contacts (eliminates floating internal series nodes unless overridden)
    setOsdiParamByName("RDSW",     0.0);
    setOsdiParamByName("RSW",      0.0);
    setOsdiParamByName("RDW",      0.0);
    setOsdiParamByName("M",        1.0);
    setOsdiParamByName("$MFACTOR", 1.0);

    for (const auto& kv : params.rawOverrides) {
        setOsdiParamByName(kv.first, kv.second);
        if (kv.first == "TFIN" && !params.rawOverrides.count("TSHEET")) {
            setOsdiParamByName("TSHEET", kv.second);
        }
    }

    // Ensure polarity and geometry mode remain consistent with resolved model type
    setOsdiParamByName("DEVTYPE", params.isNChannel ? 1.0 : 0.0);
    setOsdiParamByName("TYPE",    params.isNChannel ? 1.0 : -1.0);
    if (!params.rawOverrides.count("GEOMOD")) {
        setOsdiParamByName("GEOMOD", static_cast<double>(static_cast<int>(params.geomod)));
    }

    double tempKelvin = params.ambientTempCelsius + 273.15;

    DefaultOsdiSimParas simEnv(params.ambientTempCelsius);

    // 2. Initialize OSDI v0.4 Model
    OsdiInitInfo modelInit{};
    osdiDesc->setup_model(nullptr, modelData.data(), &simEnv.paras, &modelInit);
    if (modelInit.flags & EVAL_RET_FLAG_FATAL) {
        osdiReady = false;
        return;
    }

    // 3. Configure external terminal mapping (D, G, S, [B])
    uint32_t numTerms = osdiDesc->num_terminals;
    uint32_t connectedTerms = std::min<uint32_t>(numTerms, std::max<uint32_t>(static_cast<uint32_t>(nodes.size()), 4u));
    auto* nodeMappingPtr = reinterpret_cast<uint32_t*>(instanceData.data() + osdiDesc->node_mapping_offset);
    for (uint32_t t = 0; t < numTerms; ++t) {
        *(nodeMappingPtr + t) = (t < nodes.size() || t == 3) ? t : UINT32_MAX;
    }

    // 4. Initialize OSDI v0.4 Instance & Temperature Setup (300.15 K)
    OsdiInitInfo instInit{};
    osdiDesc->setup_instance(nullptr, instanceData.data(), modelData.data(),
                             tempKelvin, connectedTerms, &simEnv.paras, &instInit);
    if (instInit.flags & EVAL_RET_FLAG_FATAL) {
        osdiReady = false;
        return;
    }

    // Map internal node indices (redirecting collapsed nodes to their parent external terminals)
    uint32_t totalOsdiNodes = osdiDesc->num_nodes;
    for (uint32_t n = numTerms; n < totalOsdiNodes; ++n) {
        *(nodeMappingPtr + n) = resolveCollapsedOsdiNode(n);
    }

    auto* stateIdxPtr = reinterpret_cast<uint32_t*>(instanceData.data() + osdiDesc->state_idx_off);
    for (uint32_t s = 0; s < osdiDesc->num_states; ++s) {
        *(stateIdxPtr + s) = s;
    }

    stateHistN.assign(osdiDesc->num_states, 0.0);
    stateHistNc.assign(osdiDesc->num_states, 0.0);
    stateCheckpoint.assign(osdiDesc->num_states, 0.0);

    qHistN.assign(osdiDesc->num_nodes, 0.0);
    qHistNc.assign(osdiDesc->num_nodes, 0.0);
    iCapHistN.assign(osdiDesc->num_nodes, 0.0);
    qHistNCheckpoint.assign(osdiDesc->num_nodes, 0.0);
    iCapHistNCheckpoint.assign(osdiDesc->num_nodes, 0.0);

    bindOsdiJacobianSlots(osdiDesc, instanceData.data(), resistJac, reactJac);

    // Pre-allocate fast-path caches once at setup (zero inner-loop heap allocations)
    cachedNodeMap.resize(osdiDesc->num_nodes);
    for (uint32_t n = 0; n < osdiDesc->num_nodes; ++n) {
        cachedNodeMap[n] = resolveMnaRowIndex(n, assignedExtraRowIdx);
    }
    cachedMapExtraIdx = assignedExtraRowIdx;
    lastEvalSolveV.assign(osdiDesc->num_nodes, 0.0);
    lastEvalNextState.assign(osdiDesc->num_states, 0.0);
    lastEvalQCurr.assign(osdiDesc->num_nodes, 0.0);
    lastEvalTime      = -1.0;
    lastEvalOrderStep = -1;
    hasValidEvalCache = false;

    osdiReady = true;
}


int BsimCmgFet::getExtraRowRequirement() const {
    if (!osdiReady || !osdiDesc) return 0;
    const auto* collapsed = reinterpret_cast<const bool*>(instanceData.data() + osdiDesc->collapsed_offset);
    int activeExtraNodes = 0;
    for (uint32_t n = osdiDesc->num_terminals; n < osdiDesc->num_nodes; ++n) {
        if (!*(collapsed + n)) {
            ++activeExtraNodes;
        }
    }
    return activeExtraNodes;
}


void BsimCmgFet::allocateRows(int& globalExtraRowCounter) {
    int req = getExtraRowRequirement();
    if (req > 0) {
        assignedExtraRowIdx = MnaIndex::fromExtraRow(globalExtraRowCounter);
        globalExtraRowCounter += req;
    }
    if (osdiReady && osdiDesc) {
        const uint32_t totalNodes = osdiDesc->num_nodes;
        cachedNodeMap.resize(totalNodes);
        for (uint32_t n = 0; n < totalNodes; ++n) {
            cachedNodeMap[n] = resolveMnaRowIndex(n, assignedExtraRowIdx);
        }
        cachedMapExtraIdx = assignedExtraRowIdx;
    }
}


uint32_t BsimCmgFet::resolveCollapsedOsdiNode(uint32_t osdiNodeIdx) const {
    if (!osdiDesc) return osdiNodeIdx;
    const uint32_t numTerms = osdiDesc->num_terminals;
    if (osdiNodeIdx < numTerms || osdiNodeIdx >= osdiDesc->num_nodes) {
        return osdiNodeIdx;
    }

    const auto* collapsed = reinterpret_cast<const bool*>(instanceData.data() + osdiDesc->collapsed_offset);
    if (!*(collapsed + osdiNodeIdx)) {
        return osdiNodeIdx; // Uncollapsed internal node keeps its dedicated extra MNA row
    }

    const char* rawName = (osdiDesc->nodes && osdiDesc->nodes[osdiNodeIdx].name)
                              ? osdiDesc->nodes[osdiNodeIdx].name
                              : "";
    const char c0 = static_cast<char>(std::toupper(static_cast<unsigned char>(rawName[0])));
    if (c0 == '\0') return UINT32_MAX;
    const char c1 = static_cast<char>(std::toupper(static_cast<unsigned char>(rawName[1])));
    const bool len1 = (c1 == '\0');
    const bool len2 = (!len1 && rawName[2] == '\0');

    if ((c0 == 'D' && len1) || (c0 == 'D' && c1 == 'I' && len2)) return 0; // Drain
    if ((c0 == 'G' && len1) || (c0 == 'G' && (c1 == 'E' || c1 == 'I') && len2)) return 1; // Gate
    if ((c0 == 'S' && len1) || (c0 == 'S' && c1 == 'I' && len2)) return 2; // Source
    if (((c0 == 'B' || c0 == 'E') && len1) || ((c0 == 'B' || c0 == 'E') && c1 == 'I' && len2)) return 3; // Bulk

    return UINT32_MAX; // Thermal ('T') or noise nodes collapse to Ground (0 V)

}

MnaIndex BsimCmgFet::resolveMnaRowIndex(uint32_t osdiNodeIdx, MnaIndex extraIdx) const {
    if (!osdiDesc) return MnaIndex{};
    uint32_t numTerms = osdiDesc->num_terminals;

    // Redirect collapsed internal nodes (di->0, gi/ge->1, si->2, bi/ei->3, t->GND)
    uint32_t targetNode = resolveCollapsedOsdiNode(osdiNodeIdx);
    if (targetNode == UINT32_MAX) {
        return MnaIndex{}; // Ground (0 V)
    }

    // External terminals: 0=Drain, 1=Gate, 2=Source, 3=Body (defaults to Source if 3-pin netlist)
    if (targetNode < numTerms) {
        NetNode netNode{0};
        if (targetNode < nodes.size()) {
            netNode = nodes.at(targetNode);
        } else if (targetNode == 3 && nodes.size() >= 3) {
            netNode = nodes.at(2); // Tie Bulk to Source when 3-pin netlist card is used
        }
        return MnaIndex::fromNetNode(netNode);
    }

    // Compact offset: count only uncollapsed internal nodes before targetNode
    MnaIndex baseExtra = extraIdx.isValid() ? extraIdx : assignedExtraRowIdx;
    if (!baseExtra.isValid()) return MnaIndex{};

    const auto* collapsed = reinterpret_cast<const bool*>(instanceData.data() + osdiDesc->collapsed_offset);
    int compactOffset = 0;
    for (uint32_t n = numTerms; n < targetNode; ++n) {
        if (!*(collapsed + n)) {
            ++compactOffset;
        }
    }
    return MnaIndex::fromExtraRow(baseExtra.idx + compactOffset);
}


// ============================================================================
// Nonlinear DC / Transient Stamping (OSDI v0.4 + Built-in Phase-1 Fallback)
// ============================================================================

void BsimCmgFet::evaluateOsdiForParallelStamp(const MnaMatrixContext& ctx) {
    if (nodes.size() < 3 || !osdiReady || !osdiDesc) return;

    const uint32_t totalNodes = osdiDesc->num_nodes;

    // Always prioritize this component's own assignedExtraRowIdx over ctx.assignedExtraIdx
    MnaIndex activeExtra = assignedExtraRowIdx.isValid() ? assignedExtraRowIdx : ctx.assignedExtraIdx;
    if (cachedNodeMap.size() != totalNodes ||
        cachedMapExtraIdx.isValid() != activeExtra.isValid() ||
        cachedMapExtraIdx.idx != activeExtra.idx) {
        cachedNodeMap.resize(totalNodes);
        for (uint32_t n = 0; n < totalNodes; ++n) {
            cachedNodeMap[n] = resolveMnaRowIndex(n, activeExtra);
        }
        cachedMapExtraIdx = activeExtra;
    }

    auto& prevSolve = lastEvalSolveV;
    std::fill(prevSolve.begin(), prevSolve.end(), 0.0);
    if (ctx.currentIterV) {
        for (uint32_t n = 0; n < totalNodes; ++n) {
            prevSolve[n] = getSafeExtraValue(ctx.currentIterV, cachedNodeMap[n]);
        }
    }

    const std::vector<double>& prevState = (ctx.orderStep == 2) ? stateHistNc : stateHistN;
    auto& currentState = lastEvalNextState;
    std::copy(prevState.begin(), prevState.end(), currentState.begin());

    double alpha = 0.0;
    uint32_t simFlags = CALC_RESIST_RESIDUAL | CALC_RESIST_JACOBIAN;
    if (ctx.orderStep == 0) {
        simFlags |= ANALYSIS_DC;
    } else {
        simFlags |= ANALYSIS_TRAN | CALC_REACT_RESIDUAL | CALC_REACT_JACOBIAN;
        if (ctx.orderStep == 1) {
            alpha = 2.0 / std::max(TR_GAMMA * ctx.dt, 1e-18);
        } else {
            double dt2 = std::max((1.0 - TR_GAMMA) * ctx.dt, 1e-18);
            alpha = (2.0 - TR_GAMMA) / dt2;
        }
    }

    double baseAmbC = (std::abs(params.ambientTempCelsius - 27.0) > 1e-6)
                      ? params.ambientTempCelsius
                      : ctx.ambientTempCelsius;
    DefaultOsdiSimParas simEnv(getEffectiveTempC(baseAmbC));

    OsdiSimInfo simInfo{};
    simInfo.paras      = simEnv.paras;
    simInfo.abstime    = ctx.time;
    simInfo.prev_solve = prevSolve.data();
    simInfo.prev_state = const_cast<double*>(prevState.data());
    simInfo.next_state = currentState.data();
    simInfo.flags      = simFlags;

    std::fill(resistJac.begin(), resistJac.end(), 0.0);
    std::fill(reactJac.begin(), reactJac.end(), 0.0);

    // Always use the properly initialized instanceData buffer (never memcpy raw OSDI structs)
    uint8_t* activeInstPtr = instanceData.data();

    // Reset Verilog-A $bound_step / @(timer) / @(cross) step-limit slot prior to eval()
    double* boundStepPtr = nullptr;
    if (osdiDesc->bound_step_offset + sizeof(double) <= osdiDesc->instance_size) {
        boundStepPtr = reinterpret_cast<double*>(activeInstPtr + osdiDesc->bound_step_offset);
        *boundStepPtr = std::numeric_limits<double>::infinity();
    }

    uint32_t retFlags = osdiDesc->eval(nullptr, activeInstPtr, modelData.data(), &simInfo);
    if (retFlags & EVAL_RET_FLAG_FATAL) {
        hasValidEvalCache = false;
        return;
    }

    if (!ctx.isTrialEvaluation && boundStepPtr) {
        double reqStep = *boundStepPtr;
        if (std::isfinite(reqStep) && reqStep > 0.0) {
            lastOsdiBoundStep = reqStep;
        } else {
            lastOsdiBoundStep = std::numeric_limits<double>::infinity();
        }
    }

    osdiDesc->load_jacobian_resist(activeInstPtr, modelData.data());
    if (ctx.orderStep > 0) {
        osdiDesc->load_jacobian_react(activeInstPtr, modelData.data(), alpha);
    }

    std::fill(lastEvalQCurr.begin(), lastEvalQCurr.end(), 0.0);
    if (ctx.orderStep > 0) {
        osdiDesc->load_residual_react(activeInstPtr, modelData.data(), lastEvalQCurr.data());
    }

    if (!ctx.isTrialEvaluation) {
        lastEvalTime      = ctx.time;
        lastEvalOrderStep = ctx.orderStep;
        hasValidEvalCache = true;
    }
}

void BsimCmgFet::scatterCachedOsdiStamp(MnaMatrixContext& ctx) {
    if (!osdiReady || !osdiDesc) {
        stampPhase1(ctx);
        return;
    }
    if (!hasValidEvalCache && !ctx.isTrialEvaluation) {
        stampPhase1(ctx);
        return;
    }

    const uint32_t totalNodes = osdiDesc->num_nodes;
    const uint32_t nJac       = osdiDesc->num_jacobian_entries;
    const auto& nodeMap       = cachedNodeMap;
    const auto& prevSolve     = lastEvalSolveV;

    thread_local BsimEvalScratch scratch;
    scratch.ensureNodes(totalNodes);
    auto& resistRhs = scratch.resistRhs;
    std::fill(resistRhs.begin(), resistRhs.begin() + totalNodes, 0.0);

    uint8_t* activeInstPtr = instanceData.data();
    osdiDesc->load_residual_resist(activeInstPtr, modelData.data(), resistRhs.data());

    for (uint32_t e = 0; e < nJac; ++e) {
        const OsdiJacobianEntry& entry = *(osdiDesc->jacobian_entries + e);
        MnaIndex row = nodeMap[entry.nodes.node_1];
        MnaIndex col = nodeMap[entry.nodes.node_2];
        if (row.isValid() && col.isValid()) {
            double gVal = resistJac[e] + ((ctx.orderStep > 0) ? reactJac[e] : 0.0);
            if (gVal != 0.0) {
                ctx.G.addValue(row.idx, col.idx, gVal);
            }
        }
    }

    // Add GMIN_FLOOR between Drain and Source so off-state FinFETs never leave floating output nodes
    MnaIndex dIdx = nodeMap[0];
    MnaIndex sIdx = nodeMap[2];
    if (dIdx.isValid()) ctx.G.addValue(dIdx.idx, dIdx.idx, GMIN_FLOOR);
    if (sIdx.isValid()) ctx.G.addValue(sIdx.idx, sIdx.idx, GMIN_FLOOR);
    if (dIdx.isValid() && sIdx.isValid()) {
        ctx.G.addValue(dIdx.idx, sIdx.idx, -GMIN_FLOOR);
        ctx.G.addValue(sIdx.idx, dIdx.idx, -GMIN_FLOOR);
    }

    double alpha = 0.0;
    if (ctx.orderStep == 1) {
        alpha = 2.0 / std::max(TR_GAMMA * ctx.dt, 1e-18);
    } else if (ctx.orderStep == 2) {
        double dt2 = std::max((1.0 - TR_GAMMA) * ctx.dt, 1e-18);
        alpha = (2.0 - TR_GAMMA) / dt2;
    }

    // Step 1 (TR Midpoint): I_cap = alpha * (Q^(k) - Q_n) - I_{cap, n}
    // Step 2 (BDF2):        I_cap = alpha * (Q^(k) - w_nc * Q_{n+gamma} + w_n * Q_n)
    constexpr double W_NC = 1.0 / (TR_GAMMA * (2.0 - TR_GAMMA));
    constexpr double W_N  = ((1.0 - TR_GAMMA) * (1.0 - TR_GAMMA)) / (TR_GAMMA * (2.0 - TR_GAMMA));

    for (uint32_t n = 0; n < totalNodes; ++n) {
        MnaIndex row = nodeMap[n];
        if (!row.isValid()) continue;

        double iCap = 0.0;
        if (ctx.orderStep == 1) {
            const double qn = (n < qHistN.size()) ? qHistN[n] : 0.0;
            const double in = (n < iCapHistN.size()) ? iCapHistN[n] : 0.0;
            iCap = alpha * (lastEvalQCurr[n] - qn) - in;
        } else if (ctx.orderStep == 2) {
            const double qnc = (n < qHistNc.size()) ? qHistNc[n] : 0.0;
            const double qn  = (n < qHistN.size()) ? qHistN[n] : 0.0;
            iCap = alpha * (lastEvalQCurr[n] - W_NC * qnc + W_N * qn);
        }

        const double fNode = resistRhs[n] + iCap;
        addSafeRhs(ctx.B, row, -fNode);
    }

    // Add J * V_k linearization term to RHS (must match valid columns stamped into ctx.G)
    for (uint32_t e = 0; e < nJac; ++e) {
        const OsdiJacobianEntry& entry = *(osdiDesc->jacobian_entries + e);
        MnaIndex row = nodeMap[entry.nodes.node_1];
        MnaIndex col = nodeMap[entry.nodes.node_2];
        if (row.isValid() && col.isValid() && entry.nodes.node_2 < totalNodes) {
            double gVal = resistJac[e] + ((ctx.orderStep > 0) ? reactJac[e] : 0.0);
            addSafeRhs(ctx.B, row, gVal * prevSolve[entry.nodes.node_2]);
        }
    }
}

void BsimCmgFet::stamp(MnaMatrixContext& ctx) {
    if (nodes.size() < 3) return;

    if (!osdiReady || !osdiDesc) {
        stampPhase1(ctx);
        return;
    }

    evaluateOsdiForParallelStamp(ctx);
    scatterCachedOsdiStamp(ctx);
}

void BsimCmgFet::updateHistory(const MnaMatrixContext& ctx) {
    if (!ctx.currentIterV) return;

    if (!osdiReady || !osdiDesc) {
        if (nodes.size() >= 4 && (params.CJD > 0.0 || params.CJS > 0.0 || params.CJSW > 0.0)) {
            const double pol = params.isNChannel ? 1.0 : -1.0;
            double vB = getSafeVoltage(ctx.currentIterV, nodes.at(3));
            double vbd = pol * (vB - getSafeVoltage(ctx.currentIterV, nodes.at(0)));
            double vbs = pol * (vB - getSafeVoltage(ctx.currentIterV, nodes.at(2)));

            double cDum = 0.0, qBdB = 0.0, qBdS = 0.0, qBsB = 0.0, qBsS = 0.0;
            evaluateSpiceDepletionCap(vbd, params.CJD,  params.PB, params.MJ,   params.FC, cDum, qBdB);
            evaluateSpiceDepletionCap(vbd, params.CJSW, params.PB, params.MJSW, params.FC, cDum, qBdS);
            evaluateSpiceDepletionCap(vbs, params.CJS,  params.PB, params.MJ,   params.FC, cDum, qBsB);
            evaluateSpiceDepletionCap(vbs, params.CJSW, params.PB, params.MJSW, params.FC, cDum, qBsS);
            double qBdTot = qBdB + qBdS;
            double qBsTot = qBsB + qBsS;

            if (ctx.orderStep == 0 || ctx.dt <= 1e-18) {
                juncQbdN = juncQbdNc = qBdTot;
                juncQbsN = juncQbsNc = qBsTot;
                juncIbdN = juncIbsN = 0.0;
            } else if (ctx.orderStep == 1) {
                juncQbdNc = qBdTot;
                juncQbsNc = qBsTot;
            } else if (ctx.orderStep == 2) {
                const double dt2   = std::max((1.0 - TR_GAMMA) * ctx.dt, 1e-18);
                const double alpha = (2.0 - TR_GAMMA) / dt2;
                constexpr double W_NC = 1.0 / (TR_GAMMA * (2.0 - TR_GAMMA));
                constexpr double W_N  = ((1.0 - TR_GAMMA) * (1.0 - TR_GAMMA)) / (TR_GAMMA * (2.0 - TR_GAMMA));
                juncIbdN = alpha * (qBdTot - W_NC * juncQbdNc + W_N * juncQbdN);
                juncIbsN = alpha * (qBsTot - W_NC * juncQbsNc + W_N * juncQbsN);
                juncQbdN = qBdTot;
                juncQbsN = qBsTot;
            }
        }
        return;
    }

    const uint32_t totalNodes = osdiDesc->num_nodes;
    const uint32_t numStates  = osdiDesc->num_states;

    MnaIndex activeExtra = assignedExtraRowIdx.isValid() ? assignedExtraRowIdx : ctx.assignedExtraIdx;
    if (cachedNodeMap.size() != totalNodes ||
        cachedMapExtraIdx.isValid() != activeExtra.isValid() ||
        cachedMapExtraIdx.idx != activeExtra.idx) {
        cachedNodeMap.resize(totalNodes);
        for (uint32_t n = 0; n < totalNodes; ++n) {
            cachedNodeMap[n] = resolveMnaRowIndex(n, activeExtra);
        }
        cachedMapExtraIdx = activeExtra;
    }

    thread_local BsimEvalScratch histScratch;
    histScratch.ensureNodes(totalNodes);
    histScratch.ensureStates(numStates);

    auto& convergedV = histScratch.prevSolve;
    for (uint32_t n = 0; n < totalNodes; ++n) {
        convergedV[n] = getSafeExtraValue(ctx.currentIterV, cachedNodeMap[n]);
    }

    // Fast-path: reuse converged nextState & Q(V_converged) already computed in final NR stamp()
    bool cacheHit = hasValidEvalCache &&
                    (ctx.orderStep > 0) &&
                    (ctx.orderStep == lastEvalOrderStep) &&
                    (std::abs(ctx.time - lastEvalTime) <= 1e-21);

    if (cacheHit) {
        for (uint32_t n = 0; n < totalNodes; ++n) {
            if (std::abs(convergedV[n] - lastEvalSolveV[n]) > 1e-13) {
                cacheHit = false;
                break;
            }
        }
    }

    auto& nextState  = histScratch.currentState;
    auto& qConverged = histScratch.qCurr;

    if (cacheHit) {
        std::copy(lastEvalNextState.begin(), lastEvalNextState.end(), nextState.begin());
        std::copy(lastEvalQCurr.begin(), lastEvalQCurr.end(), qConverged.begin());
    } else {
        std::fill(nextState.begin(), nextState.begin() + numStates, 0.0);

        double baseAmbC   = (std::abs(params.ambientTempCelsius - 27.0) > 1e-6)
                                ? params.ambientTempCelsius
                                : ctx.ambientTempCelsius;
        DefaultOsdiSimParas simEnv(getEffectiveTempC(baseAmbC));

        OsdiSimInfo simInfo{};
        simInfo.paras      = simEnv.paras;
        simInfo.abstime    = ctx.time;
        simInfo.prev_solve = convergedV.data();
        simInfo.prev_state = (ctx.orderStep == 2) ? stateHistNc.data() : stateHistN.data();
        simInfo.next_state = nextState.data();
        simInfo.flags      = ((ctx.orderStep == 0) ? ANALYSIS_DC : ANALYSIS_TRAN) | CALC_RESIST_RESIDUAL | CALC_REACT_RESIDUAL;

        osdiDesc->eval(nullptr, instanceData.data(), modelData.data(), &simInfo);

        // Evaluasi muatan Q(V_converged) untuk disimpan ke riwayat langkah berikutnya
        std::fill(qConverged.begin(), qConverged.begin() + totalNodes, 0.0);
        if (osdiDesc->load_residual_react) {
            osdiDesc->load_residual_react(instanceData.data(), modelData.data(), qConverged.data());
        }
    }

    if (ctx.orderStep == 0) {
        // DC Operating Point: Q_0 = Q(V_dc), I_{cap, 0} = 0
        std::copy(qConverged.begin(), qConverged.begin() + totalNodes, qHistN.begin());
        std::copy(qConverged.begin(), qConverged.begin() + totalNodes, qHistNc.begin());
        std::fill(iCapHistN.begin(), iCapHistN.end(), 0.0);
        std::copy(nextState.begin(), nextState.begin() + numStates, stateHistN.begin());
        std::copy(nextState.begin(), nextState.begin() + numStates, stateHistNc.begin());
    } else if (ctx.orderStep == 1) {
        // Akhir sub-langkah 1 (TR Midpoint): simpan Q_{n+gamma} dan state_{n+gamma}
        std::copy(qConverged.begin(), qConverged.begin() + totalNodes, qHistNc.begin());
        std::copy(nextState.begin(), nextState.begin() + numStates, stateHistNc.begin());
    } else {
        // Akhir sub-langkah 2 (BDF2 pada t_{n+1}): hitung I_{cap, n+1} sebelum menimpa qHistN
        const double dt2   = std::max((1.0 - TR_GAMMA) * ctx.dt, 1e-18);
        const double alpha = (2.0 - TR_GAMMA) / dt2;
        constexpr double W_NC = 1.0 / (TR_GAMMA * (2.0 - TR_GAMMA));
        constexpr double W_N  = ((1.0 - TR_GAMMA) * (1.0 - TR_GAMMA)) / (TR_GAMMA * (2.0 - TR_GAMMA));

        if (iCapHistN.size() < totalNodes) iCapHistN.resize(totalNodes, 0.0);
        for (uint32_t n = 0; n < totalNodes; ++n) {
            const double qnc = (n < qHistNc.size()) ? qHistNc[n] : 0.0;
            const double qn  = (n < qHistN.size()) ? qHistN[n] : 0.0;
            iCapHistN[n]     = alpha * (qConverged[n] - W_NC * qnc + W_N * qn);
        }

        std::copy(qConverged.begin(), qConverged.begin() + totalNodes, qHistN.begin());
        std::copy(nextState.begin(), nextState.begin() + numStates, stateHistN.begin());
    }
}

// ============================================================================
// Small-Signal Multi-Frequency AC Stamping (OSDI v0.4 + Fallback)
// ============================================================================

void BsimCmgFet::stampAC(CsrMatrixComplex& A_c, std::vector<std::complex<double>>& B_c,
                         double omega, const std::vector<double>& dcState,
                         double ambientTempCelsius) {
    (void)B_c;
    if (nodes.size() < 3) return;

    double baseAmbC   = (std::abs(params.ambientTempCelsius - 27.0) > 1e-6)
                            ? params.ambientTempCelsius
                            : ambientTempCelsius;
    double localTempC = getEffectiveTempC(baseAmbC);

    if (!osdiReady || !osdiDesc) {
        stampACPhase1(A_c, omega, dcState, ambientTempCelsius);
        return;
    }

    const uint32_t totalNodes = osdiDesc->num_nodes;

    std::vector<double> dcSolve(totalNodes, 0.0);
    for (uint32_t n = 0; n < totalNodes; ++n) {
        MnaIndex mnaIdx = resolveMnaRowIndex(n, assignedExtraRowIdx);
        dcSolve.at(n) = getSafeExtraValue(dcState, mnaIdx);
    }

    std::vector<double> dummyState(osdiDesc->num_states, 0.0);
    DefaultOsdiSimParas simEnv(localTempC);

    OsdiSimInfo simInfo{};
    simInfo.paras      = simEnv.paras;
    simInfo.abstime    = 0.0;
    simInfo.prev_solve = dcSolve.data();
    simInfo.prev_state = dummyState.data();
    simInfo.next_state = dummyState.data();
    simInfo.flags      = ANALYSIS_AC | CALC_RESIST_JACOBIAN | CALC_REACT_JACOBIAN;

    // Reuse member buffers (this->resistJac / this->reactJac) already bound to instanceData
    // Avoids leaving dangling Jacobian pointers inside instanceData after stampAC returns
    std::fill(resistJac.begin(), resistJac.end(), 0.0);
    std::fill(reactJac.begin(), reactJac.end(), 0.0);

    uint32_t retFlags = osdiDesc->eval(nullptr, instanceData.data(), modelData.data(), &simInfo);

    if (retFlags & EVAL_RET_FLAG_FATAL) {
        stampACPhase1(A_c, omega, dcState, ambientTempCelsius);
        return;
    }

    osdiDesc->load_jacobian_resist(instanceData.data(), modelData.data());
    osdiDesc->load_jacobian_react(instanceData.data(), modelData.data(), 1.0);

    for (uint32_t e = 0; e < osdiDesc->num_jacobian_entries; ++e) {
        const OsdiJacobianEntry& entry = *(osdiDesc->jacobian_entries + e);
        MnaIndex row = resolveMnaRowIndex(entry.nodes.node_1, assignedExtraRowIdx);
        MnaIndex col = resolveMnaRowIndex(entry.nodes.node_2, assignedExtraRowIdx);
        if (row.isValid() && col.isValid()) {
            std::complex<double> yVal(resistJac.at(e), omega * reactJac.at(e));
            if (yVal.real() != 0.0 || yVal.imag() != 0.0) {
                A_c.addValue(row.idx, col.idx, yVal);
            }
        }
    }

    // Add GMIN_FLOOR between Drain and Source to prevent singular AC matrices on off-state FinFETs
    MnaIndex dIdx = resolveMnaRowIndex(0, assignedExtraRowIdx);
    MnaIndex sIdx = resolveMnaRowIndex(2, assignedExtraRowIdx);
    const std::complex<double> yGmin(GMIN_FLOOR, 0.0);
    if (dIdx.isValid()) A_c.addValue(dIdx.idx, dIdx.idx, yGmin);
    if (sIdx.isValid()) A_c.addValue(sIdx.idx, sIdx.idx, yGmin);
    if (dIdx.isValid() && sIdx.isValid()) {
        A_c.addValue(dIdx.idx, sIdx.idx, -yGmin);
        A_c.addValue(sIdx.idx, dIdx.idx, -yGmin);
    }
}


// ============================================================================
// Sparsity Pattern, Telemetry & Checkpointing
// ============================================================================

void BsimCmgFet::getSparsityPattern(std::vector<std::pair<MnaIndex, MnaIndex>>& patterns,
                                    MnaIndex extraIdx) const {
    if (nodes.size() < 3) return;

    if (osdiReady && osdiDesc) {

        for (uint32_t e = 0; e < osdiDesc->num_jacobian_entries; ++e) {
            const OsdiJacobianEntry& entry = *(osdiDesc->jacobian_entries + e);
            MnaIndex row = resolveMnaRowIndex(entry.nodes.node_1, extraIdx);
            MnaIndex col = resolveMnaRowIndex(entry.nodes.node_2, extraIdx);
            if (row.isValid() && col.isValid()) {
                patterns.push_back({row, col});
            }
        }
        return;
    }

    // Fallback 3x3 terminal sparsity stencil using type-safe MnaIndex
    for (size_t i : {0, 1, 2}) {
        MnaIndex mi = MnaIndex::fromNetNode(nodes.at(i));
        if (!mi.isValid()) continue;

        for (size_t j : {0, 1, 2}) {
            MnaIndex mj = MnaIndex::fromNetNode(nodes.at(j));
            if (mj.isValid()) {
                patterns.push_back({mi, mj});
            }
        }
    }

    if (nodes.size() >= 4 && (params.CJD > 0.0 || params.CJS > 0.0 || params.CJSW > 0.0)) {
        MnaIndex mD = MnaIndex::fromNetNode(nodes.at(0));
        MnaIndex mS = MnaIndex::fromNetNode(nodes.at(2));
        MnaIndex mB = MnaIndex::fromNetNode(nodes.at(3));
        if (mB.isValid()) {
            patterns.push_back({mB, mB});
            if (mD.isValid()) { patterns.push_back({mB, mD}); patterns.push_back({mD, mB}); }
            if (mS.isValid()) { patterns.push_back({mB, mS}); patterns.push_back({mS, mB}); }
        }
    }
}


double BsimCmgFet::calculateVoltageDrop(const std::vector<double>& state) const {
    if (nodes.size() < 3) return 0.0;
    return getSafeVoltage(state, nodes.at(0)) - getSafeVoltage(state, nodes.at(2));
}

double BsimCmgFet::calculateCurrent(const SimulationContext& simCtx, MnaIndex extraIdx) const {
    if (simCtx.state.empty() || nodes.size() < 3) return 0.0;

    MnaIndex resolvedExtra = extraIdx.isValid() ? extraIdx : assignedExtraRowIdx;
    bool hasInternalRows   = (getExtraRowRequirement() == 0) || resolvedExtra.isValid();
    bool canUseOsdi        = (osdiReady && osdiDesc);

    if (canUseOsdi) {
        const uint32_t totalNodes = osdiDesc->num_nodes;
        const uint32_t numTerms   = osdiDesc->num_terminals;
        std::vector<double> solveV(totalNodes, 0.0);

        for (uint32_t n = 0; n < numTerms; ++n) {
            MnaIndex mnaIdx = resolveMnaRowIndex(n, resolvedExtra);
            solveV.at(n) = getSafeExtraValue(simCtx.state, mnaIdx);
        }

        if (hasInternalRows) {
            for (uint32_t n = numTerms; n < totalNodes; ++n) {
                MnaIndex mnaIdx = resolveMnaRowIndex(n, resolvedExtra);
                solveV.at(n) = getSafeExtraValue(simCtx.state, mnaIdx);
            }
        } else {
            // Standalone evaluation (Curve Tracer / RL Sizer): seed internal nodes near external terminals
            for (uint32_t n = numTerms; n < totalNodes; ++n) {
                const char* nName = (osdiDesc->nodes && osdiDesc->nodes[n].name) ? osdiDesc->nodes[n].name : "";
                std::string upName = toUpperStr(nName);
                if (upName.find("D") != std::string::npos)      solveV.at(n) = solveV.at(0);
                else if (upName.find("G") != std::string::npos) solveV.at(n) = solveV.at(1);
                else if (upName.find("S") != std::string::npos) solveV.at(n) = solveV.at(2);
                else                                            solveV.at(n) = (numTerms > 3) ? solveV.at(3) : solveV.at(2);
            }
        }

        // Local mutable copies ensure const-correctness and thread safety
        std::vector<uint8_t> instCopy = instanceData;
        std::vector<uint8_t> modCopy  = modelData;
        std::vector<double> currState(osdiDesc->num_states, 0.0);
        std::vector<double> nextState(osdiDesc->num_states, 0.0);

        double baseAmbC   = (std::abs(params.ambientTempCelsius - 27.0) > 1e-6)
                        ? params.ambientTempCelsius
                        : simCtx.ambientTempCelsius;
        double localTempC = getEffectiveTempC(baseAmbC);
        DefaultOsdiSimParas simEnv(localTempC);

        // Settle internal BSIM-CMG nodes when evaluated standalone without external MNA rows
        const int settleIters = hasInternalRows ? 1 : 12;
        const auto* collapsed = reinterpret_cast<const bool*>(instCopy.data() + osdiDesc->collapsed_offset);

        std::vector<double> resistJac, reactJac;
        bindOsdiJacobianSlots(osdiDesc, instCopy.data(), resistJac, reactJac);

        for (int it = 0; it < settleIters; ++it) {
            OsdiSimInfo simInfo{};
            simInfo.paras      = simEnv.paras;
            simInfo.abstime    = 0.0;
            simInfo.prev_solve = solveV.data();
            simInfo.prev_state = currState.data();
            simInfo.next_state = nextState.data();
            simInfo.flags      = ANALYSIS_DC | CALC_RESIST_RESIDUAL | (hasInternalRows ? 0u : CALC_RESIST_JACOBIAN);

            if (osdiDesc->eval(nullptr, instCopy.data(), modCopy.data(), &simInfo) & EVAL_RET_FLAG_FATAL) {
                canUseOsdi = false;
                break;
            }
            currState = nextState;

            if (!hasInternalRows && totalNodes > numTerms) {
                uint32_t nInt = totalNodes - numTerms;
                std::vector<double> resistRhs(totalNodes, 0.0);
                osdiDesc->load_residual_resist(instCopy.data(), modCopy.data(), resistRhs.data());
                osdiDesc->load_jacobian_resist(instCopy.data(), modCopy.data());

                // Build dense mini-Jacobian for internal nodes (typically 2-4 nodes: di, si, gi)
                std::vector<std::vector<double>> J(nInt, std::vector<double>(nInt, 0.0));
                std::vector<double> rhs(nInt, 0.0);
                for (uint32_t k = 0; k < nInt; ++k) {
                    uint32_t nodeIdx = numTerms + k;
                    if (*(collapsed + nodeIdx)) {
                        J[k][k] = 1.0;
                        rhs[k] = 0.0;
                    } else {
                        J[k][k] = GMIN_FLOOR;
                        rhs[k] = -resistRhs[nodeIdx];
                    }
                }
                for (uint32_t e = 0; e < osdiDesc->num_jacobian_entries; ++e) {
                    const OsdiJacobianEntry& entry = *(osdiDesc->jacobian_entries + e);
                    if (entry.nodes.node_1 >= numTerms && entry.nodes.node_2 >= numTerms) {
                        uint32_t r = entry.nodes.node_1 - numTerms;
                        uint32_t c = entry.nodes.node_2 - numTerms;
                        if (!*(collapsed + entry.nodes.node_1)) {
                            J[r][c] += resistJac[e];
                        }
                    }
                }

                // Gaussian elimination on small internal system J * dV = rhs
                for (uint32_t p = 0; p < nInt; ++p) {
                    double piv = J[p][p];
                    if (std::abs(piv) < 1e-24) continue;
                    for (uint32_t r = p + 1; r < nInt; ++r) {
                        double f = J[r][p] / piv;
                        for (uint32_t c = p; c < nInt; ++c) J[r][c] -= f * J[p][c];
                        rhs[r] -= f * rhs[p];
                    }
                }
                std::vector<double> dV(nInt, 0.0);
                double maxDelta = 0.0;
                for (int r = static_cast<int>(nInt) - 1; r >= 0; --r) {
                    double sum = rhs[r];
                    for (uint32_t c = r + 1; c < nInt; ++c) sum -= J[r][c] * dV[c];
                    dV[r] = (std::abs(J[r][r]) > 1e-24) ? (sum / J[r][r]) : 0.0;
                    dV[r] = std::clamp(dV[r], -0.25, 0.25);
                    solveV[numTerms + r] += dV[r];
                    maxDelta = std::max(maxDelta, std::abs(dV[r]));
                }
                if (maxDelta < 1e-9) break;
            }
        }

        if (canUseOsdi) {
            std::vector<double> resistRhs(totalNodes, 0.0);
            osdiDesc->load_residual_resist(instCopy.data(), modCopy.data(), resistRhs.data());
            double drainCurrent = 0.0;
            for (uint32_t n = 0; n < totalNodes; ++n) {
                if (resolveCollapsedOsdiNode(n) == 0) {
                    drainCurrent += resistRhs.at(n);
                }
            }
            return drainCurrent;
        }

    }

    // Built-in Phase-1 fallback current evaluation via NetNode getSafeVoltage helper
    double vD = getSafeVoltage(simCtx.state, nodes.at(0));
    double vG = getSafeVoltage(simCtx.state, nodes.at(1));
    double vS = getSafeVoltage(simCtx.state, nodes.at(2));

    const double pol = params.isNChannel ? 1.0 : -1.0;
    vD *= pol;
    vG *= pol;
    vS *= pol;

    bool reversedCurrent = !params.isNChannel;
    double vds = vD - vS;
    if (vds < 0.0) {
        std::swap(vD, vS);
        vds = -vds;
        reversedCurrent = !reversedCurrent;
    }

    double ids = 0.0, gm = 0.0, gds = GMIN_FLOOR;
    evaluatePhase1Physics(vG - vS, vds, ids, gm, gds, simCtx.ambientTempCelsius);
    return reversedCurrent ? -ids : ids;

}

double BsimCmgFet::getNextBreakpoint(double t) const {
    if (!osdiReady || !std::isfinite(lastOsdiBoundStep) || lastOsdiBoundStep <= 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    return t + lastOsdiBoundStep;
}

void BsimCmgFet::resetState() {
    std::fill(stateHistN.begin(), stateHistN.end(), 0.0);
    std::fill(stateHistNc.begin(), stateHistNc.end(), 0.0);
    std::fill(qHistN.begin(), qHistN.end(), 0.0);
    std::fill(qHistNc.begin(), qHistNc.end(), 0.0);
    std::fill(iCapHistN.begin(), iCapHistN.end(), 0.0);
    juncQbdN = juncQbdNc = juncIbdN = 0.0;
    juncQbsN = juncQbsNc = juncIbsN = 0.0;
    ckJuncQbdN = ckJuncQbsN = ckJuncIbdN = ckJuncIbsN = 0.0;
    lastEvalTime      = -1.0;
    lastEvalOrderStep = -1;
    hasValidEvalCache = false;
    lastOsdiBoundStep = std::numeric_limits<double>::infinity();
}


void BsimCmgFet::saveCheckpoint() {
    std::copy(stateHistN.begin(), stateHistN.end(), stateCheckpoint.begin());
    std::copy(qHistN.begin(), qHistN.end(), qHistNCheckpoint.begin());
    std::copy(iCapHistN.begin(), iCapHistN.end(), iCapHistNCheckpoint.begin());
    ckJuncQbdN = juncQbdN; ckJuncQbsN = juncQbsN;
    ckJuncIbdN = juncIbdN; ckJuncIbsN = juncIbsN;
}

void BsimCmgFet::restoreCheckpoint() {
    std::copy(stateCheckpoint.begin(), stateCheckpoint.end(), stateHistN.begin());
    std::copy(qHistNCheckpoint.begin(), qHistNCheckpoint.end(), qHistN.begin());
    std::copy(iCapHistNCheckpoint.begin(), iCapHistNCheckpoint.end(), iCapHistN.begin());
    juncQbdN = ckJuncQbdN; juncQbsN = ckJuncQbsN;
    juncIbdN = ckJuncIbdN; juncIbsN = ckJuncIbsN;
    hasValidEvalCache = false;
}


void BsimCmgFet::setValue(double newVth0) {
    params.VTH0 = newVth0;
    params.rawOverrides["VTH0"] = newVth0;
    if (osdiReady) {
        setupOsdiBuffers();
    }
}


void BsimCmgFet::setAmbientTemperature(double tempC) {
    params.ambientTempCelsius = tempC;
    if (params.rawOverrides.find("TEMP") == params.rawOverrides.end()) {
        params.rawOverrides["TEMP"] = tempC;
    }
    if (osdiReady) {
        setupOsdiBuffers();
    }
}

// ============================================================================
// Built-In Phase-1 Analytical Fallback Kernel
// ============================================================================

void BsimCmgFet::evaluatePhase1Physics(double vgs, double vds,
                                       double& ids, double& gm, double& gds,
                                       double globalAmbTempC) const {
    // 1. Temperature scaling (.TEMP) for thermal voltage, mobility, saturation velocity & Vth0
    constexpr double T0       = 300.15;      // Nominal 27°C in Kelvin
    constexpr double TCV      = -1.2e-3;     // FinFET threshold temperature coefficient (-1.2 mV/K)
    constexpr double BEX      = -1.5;        // Phonon mobility temperature exponent
    constexpr double VSAT_EXP = -0.5;        // Saturation velocity temperature exponent

    const double baseAmbC  = (std::abs(params.ambientTempCelsius - 27.0) > 1e-6)
                                 ? params.ambientTempCelsius
                                 : globalAmbTempC;
    const double T         = getEffectiveTempC(baseAmbC) + 273.15;
    const double tempRatio = std::max(T / T0, 0.1);
    const double vtTemp    = V_THERMAL_300K * tempRatio;
    const double u0Temp    = params.U0 * std::pow(tempRatio, BEX);
    const double vsatTemp  = params.VSAT * std::pow(tempRatio, VSAT_EXP);
    const double baseVth0  = params.isNChannel ? params.VTH0 : std::abs(params.VTH0);
    const double vth0Temp  = baseVth0 + TCV * (T - T0);

    const double Leff = std::max(params.L, 1e-9);
    const double nVt  = std::max(params.NFACTOR, 1.0) * vtTemp;

    const double vth = vth0Temp - params.DVT0 - params.ETA0 * vds;
    const double dvth_dvds = -params.ETA0;

    const double denom_vg = 2.0 * nVt;
    double sp_vg = 0.0, dsp_vg = 0.0;
    safeSoftplus((vgs - vth) / denom_vg, sp_vg, dsp_vg);

    const double vgsteff = denom_vg * sp_vg;
    const double dvgsteff_dvgs = dsp_vg;
    const double dvgsteff_dvds = -dsp_vg * dvth_dvds;

    const double esatL = (2.0 * vsatTemp * Leff) / std::max(u0Temp, 1e-6);
    const double sum_vdsat = esatL + vgsteff;
    const double vdsat = (esatL * vgsteff) / sum_vdsat;
    const double dvdsat_dvgsteff = (esatL * esatL) / (sum_vdsat * sum_vdsat);

    const double delta = std::max(params.DELTA, 1e-4);
    const double diff = vdsat - vds - delta;
    const double rad = std::sqrt(diff * diff + 4.0 * delta * vdsat);
    const double vdseff = vdsat - 0.5 * (diff + rad);

    const double dvdseff_dvdsat = 1.0 - 0.5 * (1.0 + (diff + 2.0 * delta) / rad);
    const double dvdseff_dvds   = 0.5 * (1.0 + diff / rad);

    const double dvdseff_total_dvgs = dvdseff_dvdsat * (dvdsat_dvgsteff * dvgsteff_dvgs);
    const double dvdseff_total_dvds = dvdseff_dvdsat * (dvdsat_dvgsteff * dvgsteff_dvds) + dvdseff_dvds;

    const double beta_eff = u0Temp * cox * (weff / Leff);
    const double clm_factor = 1.0 + params.PCLM * (vds - vdseff);
    const double vel_denom = 1.0 + (vdseff / esatL);

    const double num_core = (vgsteff - 0.5 * vdseff) * vdseff;
    const double ids_core = beta_eff * (num_core / vel_denom);
    ids = ids_core * clm_factor;

    const double dids_core_dvgsteff = beta_eff * (vdseff / vel_denom);
    const double dnum_dvdseff = vgsteff - vdseff;
    const double dvel_dvdseff = 1.0 / esatL;
    const double dids_core_dvdseff = beta_eff * (
        (dnum_dvdseff * vel_denom - num_core * dvel_dvdseff) / (vel_denom * vel_denom)
    );

    const double dclm_dvgs = -params.PCLM * dvdseff_total_dvgs;
    const double dclm_dvds =  params.PCLM * (1.0 - dvdseff_total_dvds);

    gm = (dids_core_dvgsteff * dvgsteff_dvgs + dids_core_dvdseff * dvdseff_total_dvgs) * clm_factor
       + ids_core * dclm_dvgs;
    gds = (dids_core_dvgsteff * dvgsteff_dvds + dids_core_dvdseff * dvdseff_total_dvds) * clm_factor
        + ids_core * dclm_dvds;

    if (gm < 0.0) gm = 0.0;
    if (gds < GMIN_FLOOR) gds = GMIN_FLOOR;
}


void BsimCmgFet::stampPhase1(MnaMatrixContext& ctx) {
    if (nodes.size() < 3) return;

    NetNode nD = nodes.at(0);
    NetNode nG = nodes.at(1);
    NetNode nS = nodes.at(2);

    double vD = ctx.currentIterV ? getSafeVoltage(ctx.currentIterV, nD) : 0.0;
    double vG = ctx.currentIterV ? getSafeVoltage(ctx.currentIterV, nG) : 0.0;
    double vS = ctx.currentIterV ? getSafeVoltage(ctx.currentIterV, nS) : 0.0;

    const double pol = params.isNChannel ? 1.0 : -1.0;
    vD *= pol;
    vG *= pol;
    vS *= pol;

    double vds = vD - vS;
    if (vds < 0.0) {
        std::swap(nD, nS);
        std::swap(vD, vS);
        vds = -vds;
    }
    const double vgs = vG - vS;

    double ids = 0.0, gm = 0.0, gds = GMIN_FLOOR;
    evaluatePhase1Physics(vgs, vds, ids, gm, gds, ctx.ambientTempCelsius);

    const double ieq = pol * (ids - gm * vgs - gds * vds);

        const MnaIndex mD = MnaIndex::fromNetNode(nD);
    const MnaIndex mG = MnaIndex::fromNetNode(nG);
    const MnaIndex mS = MnaIndex::fromNetNode(nS);

    if (mD.isValid()) {
        ctx.G.addValue(mD.idx, mD.idx,  gds);
        if (mG.isValid()) ctx.G.addValue(mD.idx, mG.idx,  gm);
        if (mS.isValid()) ctx.G.addValue(mD.idx, mS.idx, -(gm + gds));
        addSafeRhs(ctx.B, mD, -ieq);
    }
    if (mS.isValid()) {
        ctx.G.addValue(mS.idx, mS.idx,  (gm + gds));
        if (mD.isValid()) ctx.G.addValue(mS.idx, mD.idx, -gds);
        if (mG.isValid()) ctx.G.addValue(mS.idx, mG.idx, -gm);
        addSafeRhs(ctx.B, mS, ieq);
    }

    // Nonlinear Bulk Junction Depletion Capacitances (CJD, CJS, CJSW)
    if (ctx.dt > 1e-18 && ctx.orderStep > 0 && nodes.size() >= 4 &&
        (params.CJD > 0.0 || params.CJS > 0.0 || params.CJSW > 0.0)) {
        const NetNode pDNode = nodes.at(0);
        const NetNode pSNode = nodes.at(2);
        const NetNode pBNode = nodes.at(3);
        const MnaIndex pD = MnaIndex::fromNetNode(pDNode);
        const MnaIndex pS = MnaIndex::fromNetNode(pSNode);
        const MnaIndex pB = MnaIndex::fromNetNode(pBNode);

        auto stampBsimJunc = [&](NetNode nT, MnaIndex pT, double cBot0, double cSw0,
                                 double qN, double qNc, double iN) {
            if ((cBot0 <= 0.0 && cSw0 <= 0.0) || (!pT.isValid() && !pB.isValid())) return;
            double vT = ctx.currentIterV ? getSafeVoltage(ctx.currentIterV, nT) : 0.0;
            double vB = ctx.currentIterV ? getSafeVoltage(ctx.currentIterV, pBNode) : 0.0;
            double vJ = pol * (vB - vT);

            double cB = 0.0, qB = 0.0, cS = 0.0, qS = 0.0;
            evaluateSpiceDepletionCap(vJ, cBot0, params.PB, params.MJ,   params.FC, cB, qB);
            evaluateSpiceDepletionCap(vJ, cSw0,  params.PB, params.MJSW, params.FC, cS, qS);

            double cTot = cB + cS;
            double qTot = qB + qS;
            double alpha = 0.0, iCap = 0.0;
            if (ctx.orderStep == 1) {
                alpha = 2.0 / (TR_GAMMA * ctx.dt);
                iCap  = alpha * (qTot - qN) - iN;
            } else {
                constexpr double c1   = (2.0 - TR_GAMMA) / (1.0 - TR_GAMMA);
                constexpr double w_nc = 1.0 / (TR_GAMMA * (2.0 - TR_GAMMA));
                constexpr double w_n  = ((1.0 - TR_GAMMA) * (1.0 - TR_GAMMA)) / (TR_GAMMA * (2.0 - TR_GAMMA));
                alpha = c1 / ctx.dt;
                iCap  = alpha * (qTot - w_nc * qNc + w_n * qN);
            }
            double geq = alpha * cTot;
            double jIeq = pol * iCap - geq * (vB - vT);
            if (pB.isValid()) ctx.G.addValue(pB.idx, pB.idx,  geq);
            if (pT.isValid()) ctx.G.addValue(pT.idx, pT.idx,  geq);
            if (pB.isValid() && pT.isValid()) {
                ctx.G.addValue(pB.idx, pT.idx, -geq);
                ctx.G.addValue(pT.idx, pB.idx, -geq);
            }
            addSafeRhs(ctx.B, pB, -jIeq);
            addSafeRhs(ctx.B, pT,  jIeq);
        };

        stampBsimJunc(pDNode, pD, params.CJD, params.CJSW, juncQbdN, juncQbdNc, juncIbdN);
        stampBsimJunc(pSNode, pS, params.CJS, params.CJSW, juncQbsN, juncQbsNc, juncIbsN);
    }
}

void BsimCmgFet::stampACPhase1(CsrMatrixComplex& A_c, double omega, const std::vector<double>& dcState,
                               double ambientTempCelsius) {
    if (nodes.size() < 3) return;

    NetNode nD = nodes.at(0);
    NetNode nG = nodes.at(1);
    NetNode nS = nodes.at(2);

    double vD = getSafeVoltage(dcState, nD);
    double vG = getSafeVoltage(dcState, nG);
    double vS = getSafeVoltage(dcState, nS);

    const double pol = params.isNChannel ? 1.0 : -1.0;
    vD *= pol;
    vG *= pol;
    vS *= pol;

    bool swapped = false;
    double vds = vD - vS;
    if (vds < 0.0) {
        std::swap(vD, vS);
        vds = -vds;
        swapped = true;
    }

    double ids = 0.0, gm = 0.0, gds = GMIN_FLOOR;
    evaluatePhase1Physics(vG - vS, vds, ids, gm, gds, ambientTempCelsius);    

    const double nfinScale = static_cast<double>(std::max(1, params.NFIN));
    const std::complex<double> y_gs(0.0, omega * params.CGS0 * nfinScale);
    const std::complex<double> y_gd(0.0, omega * params.CGD0 * nfinScale);

    const MnaIndex mD = MnaIndex::fromNetNode(swapped ? nS : nD);
    const MnaIndex mG = MnaIndex::fromNetNode(nG);
    const MnaIndex mS = MnaIndex::fromNetNode(swapped ? nD : nS);

    if (mD.isValid()) {
        A_c.addValue(mD.idx, mD.idx, std::complex<double>(gds, 0.0) + y_gd);
        if (mG.isValid()) A_c.addValue(mD.idx, mG.idx, std::complex<double>(gm, 0.0) - y_gd);
        if (mS.isValid()) A_c.addValue(mD.idx, mS.idx, std::complex<double>(-(gm + gds), 0.0));
    }
    if (mG.isValid()) {
        A_c.addValue(mG.idx, mG.idx, y_gs + y_gd);
        if (mD.isValid()) A_c.addValue(mG.idx, mD.idx, -y_gd);
        if (mS.isValid()) A_c.addValue(mG.idx, mS.idx, -y_gs);
    }
    if (mS.isValid()) {
        A_c.addValue(mS.idx, mS.idx, std::complex<double>(gm + gds, 0.0) + y_gs);
        if (mD.isValid()) A_c.addValue(mS.idx, mD.idx, std::complex<double>(-gds, 0.0));
        if (mG.isValid()) A_c.addValue(mS.idx, mG.idx, std::complex<double>(-gm, 0.0) - y_gs);
    }

    if (nodes.size() >= 4 && (params.CJD > 0.0 || params.CJS > 0.0 || params.CJSW > 0.0)) {
        const MnaIndex pD = MnaIndex::fromNetNode(nodes.at(0));
        const MnaIndex pS = MnaIndex::fromNetNode(nodes.at(2));
        const MnaIndex pB = MnaIndex::fromNetNode(nodes.at(3));
        double vB_raw = getSafeVoltage(dcState, nodes.at(3));
        double vbd = pol * (vB_raw - getSafeVoltage(dcState, nodes.at(0)));
        double vbs = pol * (vB_raw - getSafeVoltage(dcState, nodes.at(2)));

        double cBdB = 0.0, cBdS = 0.0, cBsB = 0.0, cBsS = 0.0, qDum = 0.0;
        evaluateSpiceDepletionCap(vbd, params.CJD,  params.PB, params.MJ,   params.FC, cBdB, qDum);
        evaluateSpiceDepletionCap(vbd, params.CJSW, params.PB, params.MJSW, params.FC, cBdS, qDum);
        evaluateSpiceDepletionCap(vbs, params.CJS,  params.PB, params.MJ,   params.FC, cBsB, qDum);
        evaluateSpiceDepletionCap(vbs, params.CJSW, params.PB, params.MJSW, params.FC, cBsS, qDum);

        std::complex<double> y_bd(0.0, omega * (cBdB + cBdS));
        std::complex<double> y_bs(0.0, omega * (cBsB + cBsS));
        if (pB.isValid()) A_c.addValue(pB.idx, pB.idx, y_bd + y_bs);
        if (pD.isValid()) A_c.addValue(pD.idx, pD.idx, y_bd);
        if (pS.isValid()) A_c.addValue(pS.idx, pS.idx, y_bs);
        if (pB.isValid() && pD.isValid()) { A_c.addValue(pB.idx, pD.idx, -y_bd); A_c.addValue(pD.idx, pB.idx, -y_bd); }
        if (pB.isValid() && pS.isValid()) { A_c.addValue(pB.idx, pS.idx, -y_bs); A_c.addValue(pS.idx, pB.idx, -y_bs); }
    }
}

