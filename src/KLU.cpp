// KLU.cpp
#include "freyalab/KLU.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stack>
#include <utility>
#include <cstdint>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

struct BlockThreadScratch {
    int epoch = 1;
    std::vector<double> workX;
    std::vector<std::complex<double>> workX_c;
    std::vector<int> visitedEpoch;
    std::vector<int> touchedEpoch;
    std::vector<int> touchedCols;
    std::vector<int> xi;
    std::vector<int> dfsStack;
    std::vector<int> dfsChildIdx;
    std::vector<int> rowToStep;

    // Flat CSC-like scratch pools for input block A (eliminates nested std::vector heap scatter)
    std::vector<int> colHead;
    std::vector<int> colCount;
    std::vector<int> colRowIdx;
    std::vector<double> colVal;
    std::vector<std::complex<double>> colVal_c;

    // Flat contiguous pools for L and U columns
    std::vector<int> lColStart;
    std::vector<int> lColLen;
    std::vector<int> lRowPool;
    std::vector<double> lValPool;
    std::vector<std::complex<double>> lValPool_c;

    std::vector<int> uColStart;
    std::vector<int> uColLen;
    std::vector<int> uRowPool;
    std::vector<double> uValPool;
    std::vector<std::complex<double>> uValPool_c;

    // Flat counting-sort buffers for O(nnz) CSR transpose
    std::vector<int> rowCountsL;
    std::vector<int> rowCountsU;
    std::vector<int> rowCursorL;
    std::vector<int> rowCursorU;

    void ensureCapacity(int maxBlockSize) {
        if (static_cast<int>(workX.size()) < maxBlockSize) {
            workX.assign(maxBlockSize, 0.0);
            workX_c.assign(maxBlockSize, std::complex<double>(0.0, 0.0));
            visitedEpoch.assign(maxBlockSize, 0);
            touchedEpoch.assign(maxBlockSize, 0);
            touchedCols.reserve(maxBlockSize);
            xi.assign(maxBlockSize, 0);
            dfsStack.assign(maxBlockSize, 0);
            dfsChildIdx.assign(maxBlockSize, 0);
            rowToStep.assign(maxBlockSize, -1);

            colHead.assign(maxBlockSize + 1, 0);
            colCount.assign(maxBlockSize, 0);

            lColStart.assign(maxBlockSize, 0);
            lColLen.assign(maxBlockSize, 0);
            uColStart.assign(maxBlockSize, 0);
            uColLen.assign(maxBlockSize, 0);

            rowCountsL.assign(maxBlockSize, 0);
            rowCountsU.assign(maxBlockSize, 0);
            rowCursorL.assign(maxBlockSize, 0);
            rowCursorU.assign(maxBlockSize, 0);

            size_t initPool = static_cast<size_t>(maxBlockSize) * 32;
            lRowPool.reserve(initPool);
            lValPool.reserve(initPool);
            lValPool_c.reserve(initPool);
            uRowPool.reserve(initPool);
            uValPool.reserve(initPool);
            uValPool_c.reserve(initPool);
            epoch = 1;
        }
    }
};
// ============================================================================
// 1. MAXIMUM TRANSVERSAL MATCHING (AUGMENTING PATHS) FOR ZERO-FREE DIAGONAL
// ============================================================================
bool findAugmentingPath(int row,
                        const CsrMatrix& A,
                        std::vector<int>& colMatch,
                        std::vector<int>& visitedCol,
                        int epoch) {
    int start = A.rowPointers[row];
    int end   = A.rowPointers[row + 1];

    // First pass: look for an unmatched column immediately (cheap greedy match)
    for (int idx = start; idx < end; ++idx) {
        int col = A.colIndices[idx];
        if (colMatch[col] == -1) {
            colMatch[col] = row;
            return true;
        }
    }

    // Second pass: DFS alternating path
    for (int idx = start; idx < end; ++idx) {
        int col = A.colIndices[idx];
        if (visitedCol[col] == epoch) continue;
        visitedCol[col] = epoch;

        int prevRow = colMatch[col];
        if (prevRow != -1 && findAugmentingPath(prevRow, A, colMatch, visitedCol, epoch)) {
            colMatch[col] = row;
            return true;
        }
    }
    return false;
}

std::vector<int> computeMaxTransversalRowPerm(const CsrMatrix& A) {
    int n = A.numRows;
    std::vector<int> colMatch(n, -1);   // col -> matched original row
    std::vector<int> visitedCol(n, 0);
    int epoch = 1;

    for (int r = 0; r < n; ++r) {
        findAugmentingPath(r, A, colMatch, visitedCol, epoch++);
    }

    // Build rowPerm[newRow] = origRow so that newRow == col has a nonzero diagonal
    std::vector<int> rowPerm(n, -1);
    std::vector<bool> rowUsed(n, false);
    for (int c = 0; c < n; ++c) {
        if (colMatch[c] != -1) {
            rowPerm[c] = colMatch[c];
            rowUsed[colMatch[c]] = true;
        }
    }

    // Fill any structurally singular fallback rows sequentially
    int nextUnused = 0;
    for (int c = 0; c < n; ++c) {
        if (rowPerm[c] == -1) {
            while (nextUnused < n && rowUsed[nextUnused]) ++nextUnused;
            if (nextUnused < n) {
                rowPerm[c] = nextUnused;
                rowUsed[nextUnused] = true;
            } else {
                rowPerm[c] = c;
            }
        }
    }
    return rowPerm;
}

// ============================================================================
// 2. TARJAN STRONGLY CONNECTED COMPONENTS (BTF DECOMPOSITION)
// ============================================================================
void tarjanDfs(int u,
               const std::vector<std::vector<int>>& adj,
               int& timer,
               std::vector<int>& disc,
               std::vector<int>& low,
               std::vector<bool>& onStack,
               std::stack<int>& st,
               std::vector<std::vector<int>>& sccs) {
    disc[u] = low[u] = timer++;
    st.push(u);
    onStack[u] = true;

    for (int v : adj[u]) {
        if (disc[v] == -1) {
            tarjanDfs(v, adj, timer, disc, low, onStack, st, sccs);
            low[u] = std::min(low[u], low[v]);
        } else if (onStack[v]) {
            low[u] = std::min(low[u], disc[v]);
        }
    }

    if (low[u] == disc[u]) {
        std::vector<int> component;
        while (true) {
            int w = st.top();
            st.pop();
            onStack[w] = false;
            component.push_back(w);
            if (w == u) break;
        }
        sccs.push_back(std::move(component));
    }
}

// ============================================================================
// 3. APPROXIMATE MINIMUM DEGREE (AMD) FILL-REDUCING ORDERING PER BLOCK
// ============================================================================
std::vector<int> computeBlockAmdOrdering(int blockSize, const std::vector<std::vector<int>>& localAdj) {
    std::vector<int> order;
    order.reserve(blockSize);
    if (blockSize <= 2) {
        for (int i = 0; i < blockSize; ++i) order.push_back(i);
        return order;
    }

    // 1. Build flat CSR symmetrized graph once
    std::vector<int> degCount(blockSize, 0);
    for (int u = 0; u < blockSize; ++u) {
        for (int v : localAdj[u]) {
            if (v != u && v >= 0 && v < blockSize) {
                ++degCount[u];
                ++degCount[v];
            }
        }
    }

    std::vector<int> adjHead(blockSize + 1, 0);
    for (int u = 0; u < blockSize; ++u) {
        adjHead[u + 1] = adjHead[u] + degCount[u];
    }
    std::vector<int> adjList(adjHead[blockSize], 0);
    std::vector<int> cursor = adjHead;

    for (int u = 0; u < blockSize; ++u) {
        for (int v : localAdj[u]) {
            if (v != u && v >= 0 && v < blockSize) {
                adjList[cursor[u]++] = v;
                adjList[cursor[v]++] = u;
            }
        }
    }

    std::vector<int> adjLen(blockSize, 0);
    for (int u = 0; u < blockSize; ++u) {
        int start = adjHead[u];
        int end   = adjHead[u + 1];
        std::sort(adjList.begin() + start, adjList.begin() + end);
        auto it = std::unique(adjList.begin() + start, adjList.begin() + end);
        adjLen[u] = static_cast<int>(it - (adjList.begin() + start));
    }

    // 2. Quotient graph via pre-reserved flat pools (zero inner-loop heap allocations)
    const size_t poolReserve = std::max<size_t>(static_cast<size_t>(blockSize) * 32,
                                                static_cast<size_t>(adjHead[blockSize]) * 8);

    std::vector<int> elemHead(blockSize, -1);
    std::vector<int> elemLen(blockSize, 0);
    std::vector<int> elemPool;
    elemPool.reserve(poolReserve);

    std::vector<int> varElemHead(blockSize, -1);
    std::vector<int> linkElem;
    std::vector<int> linkNext;
    linkElem.reserve(poolReserve);
    linkNext.reserve(poolReserve);

    std::vector<uint8_t> isEliminated(blockSize, 0);
    std::vector<uint8_t> elemAbsorbed(blockSize, 0);
    std::vector<int> degree(blockSize, 0);
    std::vector<int> marker(blockSize, 0);
    int markTag = 1;

    // Intrusive doubly-linked bucket queue
    std::vector<int> bucketHead(blockSize, -1);
    std::vector<int> bucketNext(blockSize, -1);
    std::vector<int> bucketPrev(blockSize, -1);

    auto bucketInsert = [&](int u, int d) {
        bucketPrev[u] = -1;
        bucketNext[u] = bucketHead[d];
        if (bucketHead[d] != -1) bucketPrev[bucketHead[d]] = u;
        bucketHead[d] = u;
    };
    auto bucketRemove = [&](int u, int d) {
        int p = bucketPrev[u];
        int nx = bucketNext[u];
        if (p != -1) bucketNext[p] = nx;
        else bucketHead[d] = nx;
        if (nx != -1) bucketPrev[nx] = p;
    };

    int minDeg = blockSize;
    for (int u = 0; u < blockSize; ++u) {
        int d = std::min(blockSize - 1, adjLen[u]);
        degree[u] = d;
        bucketInsert(u, d);
        minDeg = std::min(minDeg, d);
    }

    std::vector<int> cliqueVars;
    cliqueVars.reserve(blockSize);

    for (int step = 0; step < blockSize; ++step) {
        while (minDeg < blockSize && bucketHead[minDeg] == -1) {
            ++minDeg;
        }
        int pivot = (minDeg < blockSize) ? bucketHead[minDeg] : -1;
        if (pivot == -1) {
            for (int u = 0; u < blockSize; ++u) {
                if (!isEliminated[u]) { pivot = u; break; }
            }
        }

        bucketRemove(pivot, degree[pivot]);
        isEliminated[pivot] = 1;
        order.push_back(pivot);

        ++markTag;
        cliqueVars.clear();

        int pStart = adjHead[pivot];
        int pEnd   = pStart + adjLen[pivot];
        for (int idx = pStart; idx < pEnd; ++idx) {
            int v = adjList[idx];
            if (!isEliminated[v] && marker[v] != markTag) {
                marker[v] = markTag;
                cliqueVars.push_back(v);
            }
        }

        for (int ptr = varElemHead[pivot]; ptr != -1; ptr = linkNext[ptr]) {
            int e = linkElem[ptr];
            if (elemAbsorbed[e]) continue;
            elemAbsorbed[e] = 1;
            int eStart = elemHead[e];
            int eEnd   = eStart + elemLen[e];
            for (int idx = eStart; idx < eEnd; ++idx) {
                int v = elemPool[idx];
                if (!isEliminated[v] && marker[v] != markTag) {
                    marker[v] = markTag;
                    cliqueVars.push_back(v);
                }
            }
        }
        adjLen[pivot] = 0;
        varElemHead[pivot] = -1;

        elemHead[pivot] = static_cast<int>(elemPool.size());
        elemLen[pivot]  = static_cast<int>(cliqueVars.size());
        elemPool.insert(elemPool.end(), cliqueVars.begin(), cliqueVars.end());

        for (int u : cliqueVars) {
            int linkIdx = static_cast<int>(linkElem.size());
            linkElem.push_back(pivot);
            linkNext.push_back(varElemHead[u]);
            varElemHead[u] = linkIdx;

            ++markTag;
            marker[u] = markTag;
            int approxDeg = 0;

            int uStart = adjHead[u];
            int uEnd   = uStart + adjLen[u];
            int writeIdx = uStart;
            for (int idx = uStart; idx < uEnd; ++idx) {
                int v = adjList[idx];
                if (!isEliminated[v]) {
                    adjList[writeIdx++] = v;
                    if (marker[v] != markTag) {
                        marker[v] = markTag;
                        ++approxDeg;
                    }
                }
            }
            adjLen[u] = writeIdx - uStart;

            int prevPtr = -1;
            int ptr = varElemHead[u];
            while (ptr != -1) {
                int e = linkElem[ptr];
                int nextPtr = linkNext[ptr];
                if (elemAbsorbed[e]) {
                    if (prevPtr == -1) varElemHead[u] = nextPtr;
                    else linkNext[prevPtr] = nextPtr;
                } else {
                    prevPtr = ptr;
                    int eStart = elemHead[e];
                    int eEnd   = eStart + elemLen[e];
                    for (int idx = eStart; idx < eEnd; ++idx) {
                        int v = elemPool[idx];
                        if (!isEliminated[v] && marker[v] != markTag) {
                            marker[v] = markTag;
                            ++approxDeg;
                        }
                    }
                }
                ptr = nextPtr;
            }

            int newDeg = std::min(blockSize - 1, approxDeg);
            if (newDeg != degree[u]) {
                bucketRemove(u, degree[u]);
                degree[u] = newDeg;
                bucketInsert(u, newDeg);
                if (newDeg < minDeg) minDeg = newDeg;
            }
        }
    }

    return order;
}

// Sparse topological DFS over previously factored L columns (column-oriented Gilbert-Peierls)
inline void blockReachIterative(int startStep,
                                const std::vector<int>& lColStart,
                                const std::vector<int>& lColLen,
                                const std::vector<int>& lRowPool,
                                const std::vector<int>& rowToStep,
                                std::vector<int>& visitedEpoch,
                                int epoch,
                                std::vector<int>& dfsStack,
                                std::vector<int>& dfsChildIdx,
                                std::vector<int>& xi,
                                int& top) {
    int sp = 0;
    visitedEpoch[startStep] = epoch;
    dfsStack[0] = startStep;
    dfsChildIdx[0] = 0;

    while (sp >= 0) {
        int j = dfsStack[sp];
        int len = lColLen[j];
        int base = lColStart[j];
        int& p = dfsChildIdx[sp];

        bool pushed = false;
        while (p < len) {
            int row = lRowPool[base + p];
            ++p;
            int nextStep = rowToStep[row];
            if (nextStep != -1 && visitedEpoch[nextStep] != epoch) {
                visitedEpoch[nextStep] = epoch;
                ++sp;
                dfsStack[sp] = nextStep;
                dfsChildIdx[sp] = 0;
                pushed = true;
                break;
            }
        }
        if (!pushed) {
            xi[--top] = j;
            --sp;
        }
    }
}

} // namespace

// ============================================================================
// KLU SYMBOLIC ANALYSIS (RUNS ONCE PER CIRCUIT TOPOLOGY)
// ============================================================================
KluSymbolicContext KluSolver::analyzeSymbolic(const CsrMatrix& pattern) {
    KluSymbolicContext sym;
    int n = pattern.numRows;
    sym.n = n;
    if (n <= 0) {
        sym.isAnalyzed = true;
        return sym;
    }

    // Step 1: Maximum Transversal Matching -> ensures nonzero diagonal
    std::vector<int> matchedRowPerm = computeMaxTransversalRowPerm(pattern);

    // Build directed graph on matched vertices: edge (u -> v) if A[matchedRowPerm[u], v] != 0
    std::vector<std::vector<int>> directedAdj(n);
    for (int u = 0; u < n; ++u) {
        int origRow = matchedRowPerm[u];
        int start = pattern.rowPointers[origRow];
        int end   = pattern.rowPointers[origRow + 1];
        for (int idx = start; idx < end; ++idx) {
            int v = pattern.colIndices[idx];
            if (v != u) {
                directedAdj[u].push_back(v);
            }
        }
    }

    // Step 2: Tarjan's SCC produces reverse topological order of BTF blocks
    // Reversing the SCC list puts A into upper block-triangular form!
    int timer = 0;
    std::vector<int> disc(n, -1), low(n, -1);
    std::vector<bool> onStack(n, false);
    std::stack<int> st;
    std::vector<std::vector<int>> sccs;
    for (int i = 0; i < n; ++i) {
        if (disc[i] == -1) {
            tarjanDfs(i, directedAdj, timer, disc, low, onStack, st, sccs);
        }
    }
    std::reverse(sccs.begin(), sccs.end());

    sym.rowPerm.resize(n);
    sym.invRowPerm.resize(n);
    sym.colPerm.resize(n);
    sym.invColPerm.resize(n);

    int cursor = 0;
    sym.maxBlockSize = 1;

    // Reusable buffers across all BTF blocks (avoids O(N) allocation per block)
    std::vector<int> globalToLocal(n, -1);
    std::vector<std::vector<int>> localAdj;

    for (const auto& scc : sccs) {
        int bSize = static_cast<int>(scc.size());
        sym.maxBlockSize = std::max(sym.maxBlockSize, bSize);

        // Map local block nodes to compute fill-reducing AMD ordering
        for (int i = 0; i < bSize; ++i) {
            globalToLocal[scc[i]] = i;
        }

        if (static_cast<int>(localAdj.size()) < bSize) {
            localAdj.resize(bSize);
        }
        for (int i = 0; i < bSize; ++i) {
            localAdj[i].clear();
            int u = scc[i];
            for (int v : directedAdj[u]) {
                int lv = globalToLocal[v];
                if (lv != -1) {
                    localAdj[i].push_back(lv);
                }
            }
        }

        // Reset only the entries touched by this block so globalToLocal stays all -1
        for (int i = 0; i < bSize; ++i) {
            globalToLocal[scc[i]] = -1;
        }

        // Step 3: AMD ordering inside this BTF diagonal block
        std::vector<int> amdOrder = computeBlockAmdOrdering(bSize, localAdj);

        KluBlockFactor blk;
        blk.startIdx = cursor;
        blk.size = bSize;
        blk.amdOrder = amdOrder;
        blk.amdInvOrder.resize(bSize);
        blk.localPivotRow.resize(bSize);
        blk.diagU.assign(bSize, 1.0);
        blk.diagU_c.assign(bSize, std::complex<double>(1.0, 0.0));

        for (int newLocal = 0; newLocal < bSize; ++newLocal) {
            int oldLocal = amdOrder[newLocal];
            blk.amdInvOrder[oldLocal] = newLocal;

            int matchedVert = scc[oldLocal];
            int origRow = matchedRowPerm[matchedVert];
            int origCol = matchedVert;

            sym.rowPerm[cursor] = origRow;
            sym.invRowPerm[origRow] = cursor;
            sym.colPerm[cursor] = origCol;
            sym.invColPerm[origCol] = cursor;
            ++cursor;
        }

        sym.blocks.push_back(std::move(blk));
    }

    // Step 4: Pre-build Off-Diagonal Upper BTF CSR structures (real & complex)
    std::vector<int> vertToBlock(n, 0);
    for (int bIdx = 0; bIdx < static_cast<int>(sym.blocks.size()); ++bIdx) {
        const auto& blk = sym.blocks[bIdx];
        for (int k = 0; k < blk.size; ++k) {
            vertToBlock[blk.startIdx + k] = bIdx;
        }
    }

    sym.offDiagUpper.numRows = n;
    sym.offDiagUpper.rowPointers.assign(n + 1, 0);
    sym.offDiagUpper.colIndices.clear();
    sym.offDiagUpper.values.clear();

    std::vector<int> upperCols;
    for (int btfRow = 0; btfRow < n; ++btfRow) {
        int origRow = sym.rowPerm[btfRow];
        int myBlock = vertToBlock[btfRow];

        upperCols.clear();

        int start = pattern.rowPointers[origRow];
        int end   = pattern.rowPointers[origRow + 1];
        for (int idx = start; idx < end; ++idx) {
            int btfCol = sym.invColPerm[pattern.colIndices[idx]];
            if (vertToBlock[btfCol] > myBlock) {
                upperCols.push_back(btfCol);
            }
        }
        std::sort(upperCols.begin(), upperCols.end());
        for (int c : upperCols) {
            sym.offDiagUpper.colIndices.push_back(c);
            sym.offDiagUpper.values.push_back(0.0);
        }
        sym.offDiagUpper.rowPointers[btfRow + 1] = static_cast<int>(sym.offDiagUpper.colIndices.size());
    }
    sym.offDiagUpper_c.initializeFromPattern(sym.offDiagUpper);

    // Pre-allocate zero-allocation real & complex numeric scratch buffers
    sym.workX.assign(sym.maxBlockSize, 0.0);
    sym.visitedEpoch.assign(sym.maxBlockSize, 0);
    sym.touchedEpoch.assign(sym.maxBlockSize, 0);
    sym.touchedCols.reserve(sym.maxBlockSize);
    sym.xi.assign(sym.maxBlockSize, 0);
    sym.btfRhs.assign(n, 0.0);
    sym.btfSol.assign(n, 0.0);

    sym.workX_c.assign(sym.maxBlockSize, std::complex<double>(0.0, 0.0));
    sym.btfRhs_c.assign(n, std::complex<double>(0.0, 0.0));
    sym.btfSol_c.assign(n, std::complex<double>(0.0, 0.0));

    sym.currentEpoch = 1;
    sym.isAnalyzed = true;

    return sym;
}

// ============================================================================
// KLU FAST REAL NUMERIC FACTORIZATION (OPENMP PARALLEL BTF BLOCKS)
// ============================================================================
bool KluSolver::factorizeNumeric(const CsrMatrix& A, KluSymbolicContext& sym) {
    if (!sym.isAnalyzed || sym.n != A.numRows) {
        sym = analyzeSymbolic(A);
    }
    int n = sym.n;
    if (n <= 0) return true;

    std::fill(sym.offDiagUpper.values.begin(), sym.offDiagUpper.values.end(), 0.0);
    const int numBlocks = static_cast<int>(sym.blocks.size());

    // Cache vertToBlock across NR iterations for the active symbolic context
    static const KluSymbolicContext* cachedSymPtr = nullptr;
    static int cachedN = -1;
    static int cachedNumBlocks = -1;
    static std::vector<int> vertToBlock;

    if (cachedSymPtr != &sym || cachedN != n || cachedNumBlocks != numBlocks || static_cast<int>(vertToBlock.size()) != n) {
        vertToBlock.resize(n);
        for (int bIdx = 0; bIdx < numBlocks; ++bIdx) {
            const auto& blk = sym.blocks[bIdx];
            std::fill(vertToBlock.begin() + blk.startIdx, vertToBlock.begin() + blk.startIdx + blk.size, bIdx);
        }
        cachedSymPtr = &sym;
        cachedN = n;
        cachedNumBlocks = numBlocks;
    }

    const int maxBlkSz = sym.maxBlockSize;

    // Static OpenMP scheduling only when blocks are large enough to amortize thread overhead
    #pragma omp parallel for schedule(static) if(numBlocks >= 64 && maxBlkSz >= 128 && n >= 4096)
    for (int bIdx = 0; bIdx < numBlocks; ++bIdx) {
        thread_local BlockThreadScratch scratch;
        scratch.ensureCapacity(maxBlkSz);

        auto& blk = sym.blocks[bIdx];
        int bStart = blk.startIdx;
        int bSize  = blk.size;

        // Fast O(1) path for 1x1 singleton BTF blocks
        if (bSize == 1) {
            int origRow = sym.rowPerm[bStart];
            int targetOrigCol = sym.colPerm[bStart];
            double diagVal = 0.0;

            int rStart = A.rowPointers[origRow];
            int rEnd   = A.rowPointers[origRow + 1];
            int offPtr = sym.offDiagUpper.rowPointers[bStart];
            int offEnd = sym.offDiagUpper.rowPointers[bStart + 1];

            for (int idx = rStart; idx < rEnd; ++idx) {
                int origCol = A.colIndices[idx];
                double val = A.values[idx];
                if (origCol == targetOrigCol) {
                    diagVal = val;
                } else {
                    int btfCol = sym.invColPerm[origCol];
                    if (vertToBlock[btfCol] > bIdx) {
                        auto it = std::lower_bound(sym.offDiagUpper.colIndices.begin() + offPtr,
                                                   sym.offDiagUpper.colIndices.begin() + offEnd,
                                                   btfCol);
                        if (it != sym.offDiagUpper.colIndices.begin() + offEnd && *it == btfCol) {
                            sym.offDiagUpper.values[it - sym.offDiagUpper.colIndices.begin()] = val;
                        }
                    }
                }
            }

            if (std::abs(diagVal) < 1e-14) {
                diagVal = (diagVal < 0.0) ? -1e-14 : 1e-14;
            }
            blk.diagU[0] = diagVal;
            blk.localPivotRow[0] = 0;
            continue;
        }

        // General multi-node BTF block sparse column-oriented left-looking LU with Partial Pivoting
        constexpr double PIVOT_TOL = 0.1;
        auto& rowToStep = scratch.rowToStep;

        // Pass 1: Count entries per local column in flat array
        std::fill(scratch.colCount.begin(), scratch.colCount.begin() + bSize, 0);
        std::fill(rowToStep.begin(), rowToStep.begin() + bSize, -1);

        for (int localRow = 0; localRow < bSize; ++localRow) {
            int btfRow = bStart + localRow;
            int origRow = sym.rowPerm[btfRow];
            int rStart = A.rowPointers[origRow];
            int rEnd   = A.rowPointers[origRow + 1];

            for (int idx = rStart; idx < rEnd; ++idx) {
                int btfCol = sym.invColPerm[A.colIndices[idx]];
                if (btfCol >= bStart && btfCol < bStart + bSize) {
                    scratch.colCount[btfCol - bStart]++;
                }
            }
        }

        scratch.colHead[0] = 0;
        for (int c = 0; c < bSize; ++c) {
            scratch.colHead[c + 1] = scratch.colHead[c] + scratch.colCount[c];
            scratch.colCount[c] = scratch.colHead[c];
        }
        int totalBlockNnz = scratch.colHead[bSize];
        if (static_cast<int>(scratch.colRowIdx.size()) < totalBlockNnz) {
            scratch.colRowIdx.resize(totalBlockNnz);
        }
        if (static_cast<int>(scratch.colVal.size()) < totalBlockNnz) {
            scratch.colVal.resize(totalBlockNnz);
        }

        // Pass 2: Scatter block entries into contiguous flat CSC arrays + update offDiagUpper
        for (int localRow = 0; localRow < bSize; ++localRow) {
            int btfRow = bStart + localRow;
            int origRow = sym.rowPerm[btfRow];

            int rStart   = A.rowPointers[origRow];
            int rEnd     = A.rowPointers[origRow + 1];
            int offStart = sym.offDiagUpper.rowPointers[btfRow];
            int offEnd   = sym.offDiagUpper.rowPointers[btfRow + 1];

            for (int idx = rStart; idx < rEnd; ++idx) {
                int btfCol = sym.invColPerm[A.colIndices[idx]];
                double val = A.values[idx];

                if (btfCol >= bStart && btfCol < bStart + bSize) {
                    int pos = scratch.colCount[btfCol - bStart]++;
                    scratch.colRowIdx[pos] = localRow;
                    scratch.colVal[pos] = val;
                } else if (vertToBlock[btfCol] > bIdx) {
                    auto it = std::lower_bound(sym.offDiagUpper.colIndices.begin() + offStart,
                                               sym.offDiagUpper.colIndices.begin() + offEnd,
                                               btfCol);
                    if (it != sym.offDiagUpper.colIndices.begin() + offEnd && *it == btfCol) {
                        sym.offDiagUpper.values[it - sym.offDiagUpper.colIndices.begin()] = val;
                    }
                }
            }
        }

        scratch.lRowPool.clear();
        scratch.lValPool.clear();
        scratch.uRowPool.clear();
        scratch.uValPool.clear();
        blk.localPivotRow.resize(bSize);

        for (int k = 0; k < bSize; ++k) {
            int epoch = ++scratch.epoch;
            if (epoch >= 1000000000) {
                std::fill(scratch.visitedEpoch.begin(), scratch.visitedEpoch.begin() + bSize, 0);
                std::fill(scratch.touchedEpoch.begin(), scratch.touchedEpoch.begin() + bSize, 0);
                scratch.epoch = 1;
                epoch = 1;
            }
            int top = bSize;
            scratch.touchedCols.clear();

            auto markAndAccumulate = [&](int row, double val) {
                if (scratch.touchedEpoch[row] != epoch) {
                    scratch.touchedEpoch[row] = epoch;
                    scratch.workX[row] = val;
                    scratch.touchedCols.push_back(row);
                } else {
                    scratch.workX[row] += val;
                }
            };

            int cStart = scratch.colHead[k];
            int cEnd   = scratch.colHead[k + 1];
            for (int idx = cStart; idx < cEnd; ++idx) {
                int r = scratch.colRowIdx[idx];
                markAndAccumulate(r, scratch.colVal[idx]);
                int step = rowToStep[r];
                if (step != -1 && scratch.visitedEpoch[step] != epoch) {
                    blockReachIterative(step, scratch.lColStart, scratch.lColLen, scratch.lRowPool,
                                        rowToStep, scratch.visitedEpoch, epoch,
                                        scratch.dfsStack, scratch.dfsChildIdx, scratch.xi, top);
                }
            }

            for (int idx = top; idx < bSize; ++idx) {
                int j = scratch.xi[idx];
                int pivRow = blk.localPivotRow[j];
                double xj = (scratch.touchedEpoch[pivRow] == epoch) ? scratch.workX[pivRow] : 0.0;

                if (std::abs(xj) > 1e-18) {
                    int lBase = scratch.lColStart[j];
                    int lEnd  = lBase + scratch.lColLen[j];
                    for (int p = lBase; p < lEnd; ++p) {
                        markAndAccumulate(scratch.lRowPool[p], -xj * scratch.lValPool[p]);
                    }
                }
            }

            int bestRow = -1;
            double maxAbs = 0.0;
            double diagCandAbs = 0.0;
            int diagCandRow = -1;

            for (int r : scratch.touchedCols) {
                if (rowToStep[r] == -1) {
                    double absVal = std::abs(scratch.workX[r]);
                    if (absVal > maxAbs) {
                        maxAbs = absVal;
                        bestRow = r;
                    }
                    if (r == k) {
                        diagCandAbs = absVal;
                        diagCandRow = r;
                    }
                }
            }

            if (diagCandRow != -1 && diagCandAbs >= PIVOT_TOL * maxAbs && diagCandAbs > 1e-14) {
                bestRow = diagCandRow;
            }
            if (bestRow == -1) {
                for (int r = 0; r < bSize; ++r) {
                    if (rowToStep[r] == -1) { bestRow = r; break; }
                }
            }

            rowToStep[bestRow] = k;
            blk.localPivotRow[k] = bestRow;

            double pivotVal = (scratch.touchedEpoch[bestRow] == epoch) ? scratch.workX[bestRow] : 0.0;
            if (std::abs(pivotVal) < 1e-14) {
                pivotVal = (pivotVal < 0.0) ? -1e-14 : 1e-14;
            }
            blk.diagU[k] = pivotVal;
            const double invPivot = 1.0 / pivotVal;

            int lStartPos = static_cast<int>(scratch.lRowPool.size());
            int uStartPos = static_cast<int>(scratch.uRowPool.size());

            for (int r : scratch.touchedCols) {
                double val = scratch.workX[r];
                if (r != bestRow && std::abs(val) > 1e-18) {
                    int step = rowToStep[r];
                    if (step != -1 && step < k) {
                        scratch.uRowPool.push_back(step);
                        scratch.uValPool.push_back(val);
                    } else if (step == -1) {
                        scratch.lRowPool.push_back(r);
                        scratch.lValPool.push_back(val * invPivot);
                    }
                }
                scratch.workX[r] = 0.0;
            }

            scratch.lColStart[k] = lStartPos;
            scratch.lColLen[k]   = static_cast<int>(scratch.lRowPool.size()) - lStartPos;
            scratch.uColStart[k] = uStartPos;
            scratch.uColLen[k]   = static_cast<int>(scratch.uRowPool.size()) - uStartPos;
        }

        // Direct O(nnz) Counting-Sort Transpose into blk.L and blk.U (CsrMatrix)
        std::fill(scratch.rowCountsL.begin(), scratch.rowCountsL.begin() + bSize, 0);
        std::fill(scratch.rowCountsU.begin(), scratch.rowCountsU.begin() + bSize, 0);

        const size_t totalBlockL = scratch.lRowPool.size();
        for (size_t p = 0; p < totalBlockL; ++p) {
            int pivStepRow = rowToStep[scratch.lRowPool[p]];
            scratch.lRowPool[p] = pivStepRow;
            scratch.rowCountsL[pivStepRow]++;
        }

        const size_t totalBlockU = scratch.uRowPool.size();
        for (size_t p = 0; p < totalBlockU; ++p) {
            scratch.rowCountsU[scratch.uRowPool[p]]++;
        }

        blk.L.numRows = bSize;
        blk.L.rowPointers.resize(bSize + 1);
        blk.L.rowPointers[0] = 0;

        blk.U.numRows = bSize;
        blk.U.rowPointers.resize(bSize + 1);
        blk.U.rowPointers[0] = 0;

        for (int i = 0; i < bSize; ++i) {
            blk.L.rowPointers[i + 1] = blk.L.rowPointers[i] + scratch.rowCountsL[i];
            blk.U.rowPointers[i + 1] = blk.U.rowPointers[i] + scratch.rowCountsU[i];
            scratch.rowCursorL[i] = blk.L.rowPointers[i];
            scratch.rowCursorU[i] = blk.U.rowPointers[i];
        }

        blk.L.colIndices.resize(totalBlockL);
        blk.L.values.resize(totalBlockL);
        blk.U.colIndices.resize(totalBlockU);
        blk.U.values.resize(totalBlockU);

        for (int col = 0; col < bSize; ++col) {
            int lEnd = scratch.lColStart[col] + scratch.lColLen[col];
            for (int p = scratch.lColStart[col]; p < lEnd; ++p) {
                int dst = scratch.rowCursorL[scratch.lRowPool[p]]++;
                blk.L.colIndices[dst] = col;
                blk.L.values[dst]     = scratch.lValPool[p];
            }

            int uEnd = scratch.uColStart[col] + scratch.uColLen[col];
            for (int p = scratch.uColStart[col]; p < uEnd; ++p) {
                int dst = scratch.rowCursorU[scratch.uRowPool[p]]++;
                blk.U.colIndices[dst] = col;
                blk.U.values[dst]     = scratch.uValPool[p];
            }
        }
    }

    return true;
}


// ============================================================================
// KLU REAL BLOCK SUBSTITUTION SOLVE
// ============================================================================
std::vector<double> KluSolver::solveNumeric(KluSymbolicContext& sym, const std::vector<double>& b) {
    int n = sym.n;
    std::vector<double> x(n, 0.0);
    if (n <= 0 || static_cast<int>(b.size()) < n) return x;

    for (int btfRow = 0; btfRow < n; ++btfRow) {
        sym.btfRhs[btfRow] = b[sym.rowPerm[btfRow]];
    }

    for (int bIdx = static_cast<int>(sym.blocks.size()) - 1; bIdx >= 0; --bIdx) {
        const auto& blk = sym.blocks[bIdx];
        int bStart = blk.startIdx;
        int bSize  = blk.size;

        for (int i = 0; i < bSize; ++i) {
            int btfRow = bStart + i;
            double sumUpper = 0.0;
            int uStart = sym.offDiagUpper.rowPointers[btfRow];
            int uEnd   = sym.offDiagUpper.rowPointers[btfRow + 1];
            for (int idx = uStart; idx < uEnd; ++idx) {
                sumUpper += sym.offDiagUpper.values[idx] * sym.btfSol[sym.offDiagUpper.colIndices[idx]];
            }
            sym.btfRhs[btfRow] -= sumUpper;
        }

        if (bSize == 1) {
            sym.btfSol[bStart] = sym.btfRhs[bStart] / blk.diagU[0];
            continue;
        }

        // Forward substitution inside block using intra-block row pivot permutation: L * y = P_blk * rhs_blk
        for (int i = 0; i < bSize; ++i) {
            double sum = 0.0;
            int lStart = blk.L.rowPointers[i];
            int lEnd   = blk.L.rowPointers[i + 1];
            for (int idx = lStart; idx < lEnd; ++idx) {
                sum += blk.L.values[idx] * sym.btfSol[bStart + blk.L.colIndices[idx]];
            }
            int pivRow = blk.localPivotRow[i];
            sym.btfSol[bStart + i] = sym.btfRhs[bStart + pivRow] - sum;
        }

        for (int i = bSize - 1; i >= 0; --i) {
            double sum = 0.0;
            int uStart = blk.U.rowPointers[i];
            int uEnd   = blk.U.rowPointers[i + 1];
            for (int idx = uStart; idx < uEnd; ++idx) {
                sum += blk.U.values[idx] * sym.btfSol[bStart + blk.U.colIndices[idx]];
            }
            sym.btfSol[bStart + i] = (sym.btfSol[bStart + i] - sum) / blk.diagU[i];
        }
    }

    for (int btfCol = 0; btfCol < n; ++btfCol) {
        x[sym.colPerm[btfCol]] = sym.btfSol[btfCol];
    }

    return x;
}

// ============================================================================
// KLU FAST COMPLEX NUMERIC FACTORIZATION (OPENMP PARALLEL BTF BLOCKS)
// ============================================================================

bool KluSolver::factorizeNumericComplex(const CsrMatrixComplex& A, KluSymbolicContext& sym) {
    const int n = sym.n;
    if (!sym.isAnalyzed || n != A.numRows || n <= 0) return false;

    // 1. Lazy initialization of complex workspaces if not yet allocated
    if (static_cast<int>(sym.offDiagUpper_c.values.size()) != static_cast<int>(sym.offDiagUpper.colIndices.size())) {
        sym.offDiagUpper_c.initializeFromPattern(sym.offDiagUpper);
        sym.workX_c.assign(sym.maxBlockSize, std::complex<double>(0.0, 0.0));
        sym.btfRhs_c.assign(n, std::complex<double>(0.0, 0.0));
        sym.btfSol_c.assign(n, std::complex<double>(0.0, 0.0));
    }

    std::fill(sym.offDiagUpper_c.values.begin(), sym.offDiagUpper_c.values.end(), std::complex<double>(0.0, 0.0));
    const int numBlocks = static_cast<int>(sym.blocks.size());

    // Cache global BTF index -> BTF block index mapping across frequency sweeps
    static const KluSymbolicContext* cachedSymPtrC = nullptr;
    static int cachedNC = -1;
    static int cachedNumBlocksC = -1;
    static std::vector<int> vertToBlock;

    if (cachedSymPtrC != &sym || cachedNC != n || cachedNumBlocksC != numBlocks || static_cast<int>(vertToBlock.size()) != n) {
        vertToBlock.resize(n);
        for (int bIdx = 0; bIdx < numBlocks; ++bIdx) {
            const auto& blk = sym.blocks[bIdx];
            std::fill(vertToBlock.begin() + blk.startIdx, vertToBlock.begin() + blk.startIdx + blk.size, bIdx);
        }
        cachedSymPtrC = &sym;
        cachedNC = n;
        cachedNumBlocksC = numBlocks;
    }

    const int maxBlkSz = sym.maxBlockSize;
    const int* __restrict__ aRp = A.rowPointers.data();
    const int* __restrict__ aCi = A.colIndices.data();
    const std::complex<double>* __restrict__ aVal = A.values.data();

    const int* __restrict__ offRp = sym.offDiagUpper_c.rowPointers.data();
    const int* __restrict__ offCi = sym.offDiagUpper_c.colIndices.data();
    std::complex<double>* __restrict__ offVal = sym.offDiagUpper_c.values.data();

    const int* __restrict__ rowPerm = sym.rowPerm.data();
    const int* __restrict__ colPerm = sym.colPerm.data();
    const int* __restrict__ invColPerm = sym.invColPerm.data();
    const int* __restrict__ v2b = vertToBlock.data();

    // 2. Column-oriented Gilbert-Peierls LU factorization per BTF block (zero inner-loop allocations)
    #pragma omp parallel for schedule(static) if(numBlocks >= 64 && maxBlkSz >= 128 && n >= 4096)
    for (int bIdx = 0; bIdx < numBlocks; ++bIdx) {
        thread_local BlockThreadScratch scratch;
        scratch.ensureCapacity(maxBlkSz);

        auto& blk = sym.blocks[bIdx];
        const int bStart = blk.startIdx;
        const int bSize  = blk.size;

        blk.diagU_c.resize(bSize);
        blk.localPivotRow.resize(bSize);

        // Fast O(1) path for 1x1 scalar BTF blocks
        if (bSize == 1) {
            const int origRow = rowPerm[bStart];
            const int targetOrigCol = colPerm[bStart];
            std::complex<double> diagVal(0.0, 0.0);

            const int rStart = aRp[origRow];
            const int rEnd   = aRp[origRow + 1];
            const int offPtr = offRp[bStart];
            const int offEnd = offRp[bStart + 1];

            for (int idx = rStart; idx < rEnd; ++idx) {
                const int origCol = aCi[idx];
                const std::complex<double> val = aVal[idx];
                if (origCol == targetOrigCol) {
                    diagVal = val;
                } else {
                    const int btfCol = invColPerm[origCol];
                    if (v2b[btfCol] > bIdx) {
                        const int* it = std::lower_bound(offCi + offPtr, offCi + offEnd, btfCol);
                        if (it != offCi + offEnd && *it == btfCol) {
                            offVal[it - offCi] = val;
                        }
                    }
                }
            }

            if (std::abs(diagVal) < 1e-14) {
                diagVal = (diagVal.real() < 0.0) ? std::complex<double>(-1e-14, 0.0)
                                                 : std::complex<double>(1e-14, 0.0);
            }
            blk.diagU_c[0] = diagVal;
            blk.localPivotRow[0] = 0;
            blk.L_c.numRows = 1;
            blk.L_c.rowPointers = {0, 0};
            blk.L_c.colIndices.clear();
            blk.L_c.values.clear();
            blk.U_c.numRows = 1;
            blk.U_c.rowPointers = {0, 0};
            blk.U_c.colIndices.clear();
            blk.U_c.values.clear();
            continue;
        }

        auto& rowToStep = scratch.rowToStep;

        // Pass 1: Count entries per local column in flat array
        std::fill(scratch.colCount.begin(), scratch.colCount.begin() + bSize, 0);
        std::fill(rowToStep.begin(), rowToStep.begin() + bSize, -1);

        for (int localRow = 0; localRow < bSize; ++localRow) {
            const int btfRow  = bStart + localRow;
            const int origRow = rowPerm[btfRow];
            const int rStart  = aRp[origRow];
            const int rEnd    = aRp[origRow + 1];

            for (int idx = rStart; idx < rEnd; ++idx) {
                const int btfCol = invColPerm[aCi[idx]];
                if (btfCol >= bStart && btfCol < bStart + bSize) {
                    scratch.colCount[btfCol - bStart]++;
                }
            }
        }

        scratch.colHead[0] = 0;
        for (int c = 0; c < bSize; ++c) {
            scratch.colHead[c + 1] = scratch.colHead[c] + scratch.colCount[c];
            scratch.colCount[c] = scratch.colHead[c];
            blk.localPivotRow[c] = c;
        }
        const int totalBlockNnz = scratch.colHead[bSize];
        if (static_cast<int>(scratch.colRowIdx.size()) < totalBlockNnz) {
            scratch.colRowIdx.resize(totalBlockNnz);
        }
        if (static_cast<int>(scratch.colVal_c.size()) < totalBlockNnz) {
            scratch.colVal_c.resize(totalBlockNnz);
        }

        // Pass 2: Extract local block columns and upper off-diagonal entries directly
        for (int localRow = 0; localRow < bSize; ++localRow) {
            const int btfRow  = bStart + localRow;
            const int origRow = rowPerm[btfRow];

            const int rStart   = aRp[origRow];
            const int rEnd     = aRp[origRow + 1];
            const int offStart = offRp[btfRow];
            const int offEnd   = offRp[btfRow + 1];

            for (int idx = rStart; idx < rEnd; ++idx) {
                const int btfCol = invColPerm[aCi[idx]];
                const std::complex<double> val = aVal[idx];

                if (btfCol >= bStart && btfCol < bStart + bSize) {
                    const int pos = scratch.colCount[btfCol - bStart]++;
                    scratch.colRowIdx[pos] = localRow;
                    scratch.colVal_c[pos]  = val;
                } else if (v2b[btfCol] > bIdx) {
                    const int* it = std::lower_bound(offCi + offStart, offCi + offEnd, btfCol);
                    if (it != offCi + offEnd && *it == btfCol) {
                        offVal[it - offCi] = val;
                    }
                }
            }
        }

        scratch.lRowPool.clear();
        scratch.lValPool_c.clear();
        scratch.uRowPool.clear();
        scratch.uValPool_c.clear();

        for (int k = 0; k < bSize; ++k) {
            int epoch = ++scratch.epoch;
            if (epoch >= 1000000000) {
                std::fill(scratch.visitedEpoch.begin(), scratch.visitedEpoch.begin() + bSize, 0);
                std::fill(scratch.touchedEpoch.begin(), scratch.touchedEpoch.begin() + bSize, 0);
                scratch.epoch = 1;
                epoch = 1;
            }
            int top = bSize;
            scratch.touchedCols.clear();

            auto markAndAccumulate = [&](int row, std::complex<double> val) {
                if (scratch.touchedEpoch[row] != epoch) {
                    scratch.touchedEpoch[row] = epoch;
                    scratch.workX_c[row] = val;
                    scratch.touchedCols.push_back(row);
                } else {
                    scratch.workX_c[row] += val;
                }
            };

            const int cStart = scratch.colHead[k];
            const int cEnd   = scratch.colHead[k + 1];
            for (int idx = cStart; idx < cEnd; ++idx) {
                const int r = scratch.colRowIdx[idx];
                markAndAccumulate(r, scratch.colVal_c[idx]);

                const int j = rowToStep[r];
                if (j != -1 && scratch.visitedEpoch[j] != epoch) {
                    blockReachIterative(j, scratch.lColStart, scratch.lColLen, scratch.lRowPool,
                                        rowToStep, scratch.visitedEpoch, epoch,
                                        scratch.dfsStack, scratch.dfsChildIdx, scratch.xi, top);
                }
            }

            const int uStartPos = static_cast<int>(scratch.uRowPool.size());

            // Triangular solve L * u_k = a_k following topological stack xi
            for (int idx = top; idx < bSize; ++idx) {
                const int j = scratch.xi[idx];
                const int pivOrigRow = blk.localPivotRow[j];
                const std::complex<double> u_jk = scratch.workX_c[pivOrigRow];

                if (std::abs(u_jk) > 1e-18) {
                    scratch.uRowPool.push_back(j);
                    scratch.uValPool_c.push_back(u_jk);

                    const int lBase = scratch.lColStart[j];
                    const int lEnd  = lBase + scratch.lColLen[j];
                    for (int p = lBase; p < lEnd; ++p) {
                        markAndAccumulate(scratch.lRowPool[p], -scratch.lValPool_c[p] * u_jk);
                    }
                }
            }

            scratch.uColStart[k] = uStartPos;
            scratch.uColLen[k]   = static_cast<int>(scratch.uRowPool.size()) - uStartPos;

            // Threshold partial pivoting (PIVOT_TOL = 0.1)
            constexpr double PIVOT_TOL = 0.1;
            int bestOrigRow = -1;
            double maxAbs = 0.0;
            double diagCandAbs = 0.0;
            int diagCandRow = -1;

            for (int r : scratch.touchedCols) {
                if (rowToStep[r] == -1) {
                    const double mag = std::abs(scratch.workX_c[r]);
                    if (mag > maxAbs) {
                        maxAbs = mag;
                        bestOrigRow = r;
                    }
                    if (r == k) {
                        diagCandAbs = mag;
                        diagCandRow = r;
                    }
                }
            }

            if (diagCandRow != -1 && diagCandAbs >= PIVOT_TOL * maxAbs && diagCandAbs > 1e-14) {
                bestOrigRow = diagCandRow;
            }
            if (bestOrigRow == -1) {
                for (int r = 0; r < bSize; ++r) {
                    if (rowToStep[r] == -1) {
                        bestOrigRow = r;
                        break;
                    }
                }
            }

            blk.localPivotRow[k] = bestOrigRow;
            rowToStep[bestOrigRow] = k;

            std::complex<double> diagVal = (scratch.touchedEpoch[bestOrigRow] == epoch)
                                               ? scratch.workX_c[bestOrigRow]
                                               : std::complex<double>(0.0, 0.0);

            if (std::abs(diagVal) < 1e-14) {
                diagVal = (diagVal.real() < 0.0) ? std::complex<double>(-1e-14, 0.0)
                                                 : std::complex<double>(1e-14, 0.0);
            }
            blk.diagU_c[k] = diagVal;
            const std::complex<double> invDiagVal = std::complex<double>(1.0, 0.0) / diagVal;

            const int lStartPos = static_cast<int>(scratch.lRowPool.size());

            for (int r : scratch.touchedCols) {
                if (rowToStep[r] == -1) {
                    const std::complex<double> l_rk = scratch.workX_c[r] * invDiagVal;
                    if (std::abs(l_rk) > 1e-18) {
                        scratch.lRowPool.push_back(r);
                        scratch.lValPool_c.push_back(l_rk);
                    }
                }
                scratch.workX_c[r] = std::complex<double>(0.0, 0.0);
            }

            scratch.lColStart[k] = lStartPos;
            scratch.lColLen[k]   = static_cast<int>(scratch.lRowPool.size()) - lStartPos;
        }

        // Direct O(nnz) Counting-Sort Transpose into row-major CsrMatrixComplex L_c and U_c
        std::fill(scratch.rowCountsL.begin(), scratch.rowCountsL.begin() + bSize, 0);
        std::fill(scratch.rowCountsU.begin(), scratch.rowCountsU.begin() + bSize, 0);

        const size_t totalBlockL = scratch.lRowPool.size();
        for (size_t p = 0; p < totalBlockL; ++p) {
            const int pivStepRow = rowToStep[scratch.lRowPool[p]];
            scratch.lRowPool[p] = pivStepRow;
            scratch.rowCountsL[pivStepRow]++;
        }

        const size_t totalBlockU = scratch.uRowPool.size();
        for (size_t p = 0; p < totalBlockU; ++p) {
            scratch.rowCountsU[scratch.uRowPool[p]]++;
        }

        blk.L_c.numRows = bSize;
        blk.L_c.rowPointers.resize(bSize + 1);
        blk.L_c.rowPointers[0] = 0;

        blk.U_c.numRows = bSize;
        blk.U_c.rowPointers.resize(bSize + 1);
        blk.U_c.rowPointers[0] = 0;

        for (int i = 0; i < bSize; ++i) {
            blk.L_c.rowPointers[i + 1] = blk.L_c.rowPointers[i] + scratch.rowCountsL[i];
            blk.U_c.rowPointers[i + 1] = blk.U_c.rowPointers[i] + scratch.rowCountsU[i];
            scratch.rowCursorL[i] = blk.L_c.rowPointers[i];
            scratch.rowCursorU[i] = blk.U_c.rowPointers[i];
        }

        blk.L_c.colIndices.resize(totalBlockL);
        blk.L_c.values.resize(totalBlockL);
        blk.U_c.colIndices.resize(totalBlockU);
        blk.U_c.values.resize(totalBlockU);

        for (int col = 0; col < bSize; ++col) {
            const int lEnd = scratch.lColStart[col] + scratch.lColLen[col];
            for (int p = scratch.lColStart[col]; p < lEnd; ++p) {
                const int dst = scratch.rowCursorL[scratch.lRowPool[p]]++;
                blk.L_c.colIndices[dst] = col;
                blk.L_c.values[dst]     = scratch.lValPool_c[p];
            }

            const int uEnd = scratch.uColStart[col] + scratch.uColLen[col];
            for (int p = scratch.uColStart[col]; p < uEnd; ++p) {
                const int dst = scratch.rowCursorU[scratch.uRowPool[p]]++;
                blk.U_c.colIndices[dst] = col;
		blk.U_c.values[dst]     = scratch.uValPool_c[p];
	    }
	}
    }

    return true;
}

// ============================================================================
// KLU COMPLEX BLOCK SUBSTITUTION SOLVE
// ============================================================================
std::vector<std::complex<double>> KluSolver::solveNumericComplex(KluSymbolicContext& sym,
                                                                   const std::vector<std::complex<double>>& b) {
    int n = sym.n;
    std::vector<std::complex<double>> x(n, std::complex<double>(0.0, 0.0));
    if (n <= 0 || static_cast<int>(b.size()) < n) return x;

    // 1. Permute RHS vector into BTF row order
    for (int btfRow = 0; btfRow < n; ++btfRow) {
        sym.btfRhs_c[btfRow] = b[sym.rowPerm[btfRow]];
    }

    // 2. Solve diagonal BTF blocks in reverse topological order (bottom to top)
    for (int bIdx = static_cast<int>(sym.blocks.size()) - 1; bIdx >= 0; --bIdx) {
        const auto& blk = sym.blocks[bIdx];
        int bStart = blk.startIdx;
        int bSize  = blk.size;

        // Subtract known contributions from already-solved upper blocks: rhs_i -= U_offdiag * x_upper
        for (int i = 0; i < bSize; ++i) {
            int btfRow = bStart + i;
            std::complex<double> sumUpper(0.0, 0.0);
            int uStart = sym.offDiagUpper_c.rowPointers[btfRow];
            int uEnd   = sym.offDiagUpper_c.rowPointers[btfRow + 1];
            for (int idx = uStart; idx < uEnd; ++idx) {
                sumUpper += sym.offDiagUpper_c.values[idx] * sym.btfSol_c[sym.offDiagUpper_c.colIndices[idx]];
            }
            sym.btfRhs_c[btfRow] -= sumUpper;
        }

        // Fast O(1) division for 1x1 singleton BTF blocks
        if (bSize == 1) {
            sym.btfSol_c[bStart] = sym.btfRhs_c[bStart] / blk.diagU_c[0];
            continue;
        }
        // Forward substitution inside block using intra-block row pivot permutation: L_c * y = P_blk * rhs_blk
        for (int i = 0; i < bSize; ++i) {
            std::complex<double> sum(0.0, 0.0);
            int lStart = blk.L_c.rowPointers[i];
            int lEnd   = blk.L_c.rowPointers[i + 1];
            for (int idx = lStart; idx < lEnd; ++idx) {
                sum += blk.L_c.values[idx] * sym.btfSol_c[bStart + blk.L_c.colIndices[idx]];
            }
            int pivRow = blk.localPivotRow[i];
            sym.btfSol_c[bStart + i] = sym.btfRhs_c[bStart + pivRow] - sum;
        }

        // Backward substitution inside block: U_c * x_blk = y
        for (int i = bSize - 1; i >= 0; --i) {
            std::complex<double> sum(0.0, 0.0);
            int uStart = blk.U_c.rowPointers[i];
            int uEnd   = blk.U_c.rowPointers[i + 1];
            for (int idx = uStart; idx < uEnd; ++idx) {
                sum += blk.U_c.values[idx] * sym.btfSol_c[bStart + blk.U_c.colIndices[idx]];
            }
            sym.btfSol_c[bStart + i] = (sym.btfSol_c[bStart + i] - sum) / blk.diagU_c[i];
        }
    }

    // 3. Unpermute complex solution back to original MNA column order
    for (int btfCol = 0; btfCol < n; ++btfCol) {
        x[sym.colPerm[btfCol]] = sym.btfSol_c[btfCol];
    }

    return x;
}
