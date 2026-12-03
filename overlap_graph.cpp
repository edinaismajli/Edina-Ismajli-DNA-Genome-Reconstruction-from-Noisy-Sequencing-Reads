#include "overlap_graph.h"

#include "dna_utils.h"
#include "kmer_index.h"
#include "overlap.h"
#include "stats.h"

#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <numeric>

namespace {

struct SeedHit {
    std::uint32_t target;
    std::uint8_t rel;
    std::int32_t offset;   // target-i (i orientuar) fillon në këtë pozicion të query-t
};

struct Candidate {
    std::uint32_t target;
    std::uint8_t rel;
    int offsetLo;
    int offsetHi;
    int hits;
};

struct ThreadBuffers {
    std::vector<Minimizer> minimizers;
    std::vector<SeedHit> hits;
    std::vector<Candidate> candidates;
    std::string oriented;
    std::vector<OverlapRecord> records;
    std::uint64_t seedHits = 0;
    std::uint64_t comparisons = 0;
    std::uint64_t cells = 0;
    std::uint64_t rejected = 0;
};

// Klasifikon rreshtimin q=a, t=b^rel sipas gjeometrisë: përmbajtje e saktë (njëri read
// rreshtohet i tëri) ose mbivendosje fundore (dovetail). Një dovetail ku njëri read del
// jashtë tjetrit me <= fuzz baza shënohet si "pothuajse përmbajtje" (fuzzy); assembler-i
// e heq read-in e brendshëm, dhe nëse nuk mund ta heqë, brinja fundore mbetet në graf.
bool makeRecord(std::uint32_t a, std::uint32_t b, std::uint8_t rel, int m, int n,
                const OverlapAlignment& aln, int fuzz, OverlapRecord& rec) {
    rec.a = a;
    rec.b = b;
    rec.rel = rel;
    rec.aStart = aln.qStart;
    rec.aEnd = aln.qEnd;
    rec.bStart = aln.tStart;
    rec.bEnd = aln.tEnd;
    rec.errors = aln.errors;
    rec.score = aln.score;
    rec.fuzzy = 0;
    const bool aCovered = aln.qStart == 0 && aln.qEnd == m;
    const bool bCovered = aln.tStart == 0 && aln.tEnd == n;
    int hangA = 0;   // sa del a jashtë b
    int hangB = 0;   // sa del b jashtë a
    if (aCovered && bCovered) {
        // Hapësira e njëjtë: përmbahet më i shkurtri (me gjatësi të barabartë: b).
        rec.kind = m < n ? OverlapKind::AInB : OverlapKind::BInA;
        return true;
    } else if (aCovered) {
        rec.kind = OverlapKind::AInB;
        return true;
    } else if (bCovered) {
        rec.kind = OverlapKind::BInA;
        return true;
    } else if (aln.tStart == 0 && aln.qEnd == m) {
        rec.kind = OverlapKind::DovetailAB;
        hangA = aln.qStart;
        hangB = n - aln.tEnd;
    } else if (aln.qStart == 0 && aln.tEnd == n) {
        rec.kind = OverlapKind::DovetailBA;
        hangA = m - aln.qEnd;
        hangB = aln.tStart;
    } else {
        return false;
    }
    if (hangA <= fuzz || hangB <= fuzz) {
        if (hangA < hangB)
            rec.fuzzy = 1;
        else if (hangB < hangA)
            rec.fuzzy = 2;
        else
            rec.fuzzy = m < n ? 1 : 2;
    }
    return true;
}

bool acceptAlignment(const OverlapAlignment& aln, const OverlapParams& params) {
    if (!aln.found) return false;
    const int length = aln.length();
    if (length < params.minOverlap) return false;
    return aln.errors <= static_cast<int>(std::floor(params.maxErrorRate * length + 1e-9));
}

void orient(const std::string& seq, std::uint8_t rel, std::string& out) {
    if (rel == 0) {
        out = seq;
    } else {
        out.resize(seq.size());
        const std::size_t n = seq.size();
        for (std::size_t i = 0; i < n; ++i) out[n - 1 - i] = complementBase(seq[i]);
    }
}

void processQueryIndexed(std::uint32_t i, const std::vector<const std::string*>& reads,
                         const MinimizerIndex& index, const OverlapParams& params, ThreadBuffers& buf) {
    const std::string& q = *reads[i];
    const int m = static_cast<int>(q.size());
    const int k = params.k;
    computeMinimizers(q, k, params.w, buf.minimizers);
    buf.hits.clear();
    const std::uint64_t firstKey = (static_cast<std::uint64_t>(i) + 1) << 32;
    for (const Minimizer& mz : buf.minimizers) {
        const std::uint64_t* begin = nullptr;
        const std::uint64_t* end = nullptr;
        if (index.find(mz.hash, &begin, &end) == 0) continue;
        // Hit-et janë të renditura sipas id; merren vetëm reads me id > i (çdo çift një herë).
        for (const std::uint64_t* it = std::lower_bound(begin, end, firstKey); it != end; ++it) {
            const MinimizerIndex::Hit hit = MinimizerIndex::unpack(*it);
            SeedHit seed;
            seed.target = hit.id;
            seed.rel = static_cast<std::uint8_t>(mz.strand ^ hit.strand);
            const int tpos = static_cast<int>(hit.pos);
            const int n = static_cast<int>(reads[hit.id]->size());
            seed.offset = seed.rel == 0 ? static_cast<int>(mz.pos) - tpos
                                        : static_cast<int>(mz.pos) - (n - tpos - k);
            buf.hits.push_back(seed);
        }
    }
    buf.seedHits += buf.hits.size();
    std::sort(buf.hits.begin(), buf.hits.end(), [](const SeedHit& x, const SeedHit& y) {
        if (x.target != y.target) return x.target < y.target;
        if (x.rel != y.rel) return x.rel < y.rel;
        return x.offset < y.offset;
    });

    // Grupim sipas (target, orientim) dhe dritare rrëshqitëse mbi diagonalet (offset).
    buf.candidates.clear();
    for (std::size_t start = 0; start < buf.hits.size();) {
        std::size_t stop = start;
        while (stop < buf.hits.size() && buf.hits[stop].target == buf.hits[start].target &&
               buf.hits[stop].rel == buf.hits[start].rel)
            ++stop;
        const int n = static_cast<int>(reads[buf.hits[start].target]->size());
        const int eps = 8 + static_cast<int>(std::ceil(params.maxErrorRate * std::max(m, n) / 2.0));
        int bestCount = 0;
        int bestLo = 0;
        int bestHi = 0;
        std::size_t left = start;
        for (std::size_t right = start; right < stop; ++right) {
            while (buf.hits[right].offset - buf.hits[left].offset > eps) ++left;
            const int count = static_cast<int>(right - left + 1);
            const int spread = buf.hits[right].offset - buf.hits[left].offset;
            if (count > bestCount || (count == bestCount && spread < bestHi - bestLo)) {
                bestCount = count;
                bestLo = buf.hits[left].offset;
                bestHi = buf.hits[right].offset;
            }
        }
        if (bestCount >= params.minSharedMinimizers) {
            Candidate c;
            c.target = buf.hits[start].target;
            c.rel = buf.hits[start].rel;
            c.offsetLo = bestLo;
            c.offsetHi = bestHi;
            c.hits = bestCount;
            buf.candidates.push_back(c);
        }
        start = stop;
    }

    // Verifikimi i çdo kandidati me DP në brez rreth diagonales së pritur.
    for (const Candidate& c : buf.candidates) {
        const std::string& target = *reads[c.target];
        const int n = static_cast<int>(target.size());
        const int center = (c.offsetLo + c.offsetHi) / 2;
        const int spread = c.offsetHi - c.offsetLo;
        const int expected = std::min(m, center + n) - std::max(0, center);
        const int band = spread / 2 + 8 + static_cast<int>(std::ceil(params.maxErrorRate * std::max(0, expected) / 4.0));
        if (expected + band < params.minOverlap) continue;
        orient(target, c.rel, buf.oriented);
        const int maxErrors = static_cast<int>(std::ceil(params.maxErrorRate * (expected + band))) + 2;
        const OverlapAlignment aln = overlapAlign(q, buf.oriented, -center - band, -center + band, maxErrors);
        ++buf.comparisons;
        buf.cells += aln.cells;
        OverlapRecord rec;
        if (acceptAlignment(aln, params) &&
            makeRecord(i, c.target, c.rel, m, n, aln, params.containmentFuzz, rec)) {
            buf.records.push_back(rec);
        } else {
            ++buf.rejected;
        }
    }
}

void processQueryNaive(std::uint32_t i, const std::vector<const std::string*>& reads,
                       const OverlapParams& params, ThreadBuffers& buf) {
    const std::string& q = *reads[i];
    const int m = static_cast<int>(q.size());
    for (std::uint32_t j = i + 1; j < reads.size(); ++j) {
        const int n = static_cast<int>(reads[j]->size());
        for (std::uint8_t rel = 0; rel < 2; ++rel) {
            orient(*reads[j], rel, buf.oriented);
            const OverlapAlignment aln = overlapAlign(q, buf.oriented, -m, n, -1);
            ++buf.comparisons;
            buf.cells += aln.cells;
            OverlapRecord rec;
            if (acceptAlignment(aln, params) && makeRecord(i, j, rel, m, n, aln, params.containmentFuzz, rec))
                buf.records.push_back(rec);
            else
                ++buf.rejected;
        }
    }
}

// Dy brinjët e drejtuara të një mbivendosjeje fundore (brinja dhe binjakja).
void recordEdges(const OverlapRecord& rec, std::uint32_t lenA, std::uint32_t lenB, std::uint32_t& from1,
                 GraphEdge& e1, std::uint32_t& from2, GraphEdge& e2) {
    const std::uint32_t nodeA = 2 * rec.a;
    const std::uint32_t nodeB = 2 * rec.b + rec.rel;
    e1 = GraphEdge();
    e2 = GraphEdge();
    e1.length = e2.length = rec.length();
    e1.errors = e2.errors = rec.errors;
    e1.score = e2.score = rec.score;
    if (rec.kind == OverlapKind::DovetailAB) {
        from1 = nodeA;
        e1.to = nodeB;
        e1.srcStart = rec.aStart;
        e1.dstEnd = rec.bEnd;
        from2 = nodeB ^ 1u;
        e2.to = nodeA ^ 1u;
        e2.srcStart = static_cast<std::int32_t>(lenB) - rec.bEnd;
        e2.dstEnd = static_cast<std::int32_t>(lenA) - rec.aStart;
    } else {   // DovetailBA
        from1 = nodeB;
        e1.to = nodeA;
        e1.srcStart = rec.bStart;
        e1.dstEnd = rec.aEnd;
        from2 = nodeA ^ 1u;
        e2.to = nodeB ^ 1u;
        e2.srcStart = static_cast<std::int32_t>(lenA) - rec.aEnd;
        e2.dstEnd = static_cast<std::int32_t>(lenB) - rec.bStart;
    }
}

bool isDovetail(const OverlapRecord& rec) {
    return rec.kind == OverlapKind::DovetailAB || rec.kind == OverlapKind::DovetailBA;
}

struct UnionFind {
    std::vector<std::uint32_t> parent;
    explicit UnionFind(std::size_t n) : parent(n) { std::iota(parent.begin(), parent.end(), 0u); }
    std::uint32_t find(std::uint32_t x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    }
    bool unite(std::uint32_t a, std::uint32_t b) {
        a = find(a);
        b = find(b);
        if (a == b) return false;
        parent[b] = a;
        return true;
    }
};

}  // namespace

void findOverlaps(const std::vector<const std::string*>& reads, const OverlapParams& params,
                  std::vector<OverlapRecord>& out, OverlapStats& stats) {
    out.clear();
    const int threads = resolveThreadCount(params.threads);
    const std::size_t n = reads.size();
    stats.allPairs = n < 2 ? 0 : static_cast<std::uint64_t>(n) * (n - 1);
    std::vector<ThreadBuffers> buffers(static_cast<std::size_t>(threads));

    MinimizerIndex index;
    if (!params.naive) {
        Timer indexTimer;
        index.build(reads, params.k, params.w, threads, params.maxOccurrences);
        stats.indexSeconds = indexTimer.seconds();
        stats.indexMinimizers = index.totalMinimizers();
        stats.indexDistinct = index.distinctMinimizers();
        stats.indexMaxOccurrences = index.maxOccurrences();
        stats.indexFilteredMinimizers = index.filteredMinimizers();
        stats.indexMemoryBytes = index.memoryBytes();
    }

    Timer overlapTimer;
    // Reads përpunohen në copa. Pas çdo cope rezultatet e thread-eve kopjohen në një vektor
    // me madhësi të saktë; në fund vektori i plotë rezervohet një herë dhe copat lirohen
    // njëra pas tjetrës. Kështu memoria maksimale është afërsisht mbivendosjet + një copë,
    // pavarësisht nga renditja e reads në skedar.
    const std::size_t chunk = std::size_t(1) << 16;
    std::vector<std::vector<OverlapRecord>> parts;
    for (std::size_t first = 0; first < n; first += chunk) {
        const std::size_t last = std::min(n, first + chunk);
        parallelFor(last - first, threads, [&](std::size_t offset, int thread) {
            ThreadBuffers& buf = buffers[static_cast<std::size_t>(thread)];
            const std::uint32_t i = static_cast<std::uint32_t>(first + offset);
            if (params.naive)
                processQueryNaive(i, reads, params, buf);
            else
                processQueryIndexed(i, reads, index, params, buf);
        });
        std::size_t produced = 0;
        for (const ThreadBuffers& buf : buffers) produced += buf.records.size();
        std::vector<OverlapRecord> part;
        part.reserve(produced);
        for (ThreadBuffers& buf : buffers) {
            part.insert(part.end(), buf.records.begin(), buf.records.end());
            buf.records.clear();
        }
        parts.push_back(std::move(part));
    }
    // Indeksi nuk nevojitet më.
    index = MinimizerIndex();
    for (ThreadBuffers& buf : buffers) {
        std::vector<OverlapRecord>().swap(buf.records);
        stats.seedHits += buf.seedHits;
        stats.candidatePairs += buf.comparisons;
        stats.dpCells += buf.cells;
        stats.rejected += buf.rejected;
    }
    std::size_t total = 0;
    for (const auto& part : parts) total += part.size();
    out.reserve(total);
    for (auto& part : parts) {
        out.insert(out.end(), part.begin(), part.end());
        std::vector<OverlapRecord>().swap(part);
    }
    // Renditje e qëndrueshme: rezultati nuk varet nga numri i thread-eve.
    std::sort(out.begin(), out.end(), [](const OverlapRecord& x, const OverlapRecord& y) {
        if (x.a != y.a) return x.a < y.a;
        if (x.b != y.b) return x.b < y.b;
        return x.rel < y.rel;
    });
    stats.accepted = out.size();
    for (const OverlapRecord& rec : out) {
        if (isDovetail(rec))
            ++stats.dovetails;
        else
            ++stats.containments;
    }
    stats.overlapSeconds = overlapTimer.seconds();
}

void OverlapGraph::build(const std::vector<std::uint32_t>& readLengths, const std::vector<OverlapRecord>& records,
                         const std::vector<bool>& active) {
    lengths_ = readLengths;
    alive_ = active;
    out_.assign(2 * readLengths.size(), std::vector<GraphEdge>());
    for (const OverlapRecord& rec : records) {
        if (!isDovetail(rec) || !active[rec.a] || !active[rec.b]) continue;
        std::uint32_t from1 = 0, from2 = 0;
        GraphEdge e1, e2;
        recordEdges(rec, lengths_[rec.a], lengths_[rec.b], from1, e1, from2, e2);
        out_[from1].push_back(e1);
        out_[from2].push_back(e2);
    }
    for (auto& list : out_)
        std::sort(list.begin(), list.end(), [](const GraphEdge& x, const GraphEdge& y) {
            if (x.srcStart != y.srcStart) return x.srcStart < y.srcStart;
            return x.to < y.to;
        });
    stats_ = GraphStats();
    refreshStats();
    stats_.initialEdges = stats_.edges;
}

std::size_t OverlapGraph::outDegree(std::uint32_t node) const {
    std::size_t degree = 0;
    for (const GraphEdge& e : out_[node])
        if (!e.removed) ++degree;
    return degree;
}

void OverlapGraph::removeEdgePair(std::uint32_t from, std::size_t edgeIndex) {
    GraphEdge& edge = out_[from][edgeIndex];
    if (edge.removed) return;
    edge.removed = true;
    const std::uint32_t twinFrom = edge.to ^ 1u;
    const std::uint32_t twinTo = from ^ 1u;
    for (GraphEdge& twin : out_[twinFrom]) {
        if (!twin.removed && twin.to == twinTo) {
            twin.removed = true;
            break;
        }
    }
}

void OverlapGraph::transitiveReduction(int fuzz) {
    const std::size_t nodes = out_.size();
    std::vector<std::uint32_t> markStamp(nodes, 0);
    std::vector<std::int32_t> markOffset(nodes, 0);
    std::vector<std::uint32_t> markIndex(nodes, 0);
    std::vector<std::pair<std::uint32_t, std::uint32_t>> reduce;
    for (std::uint32_t v = 0; v < nodes; ++v) {
        if (!alive_[v >> 1]) continue;
        const std::uint32_t stamp = v + 1;
        const std::vector<GraphEdge>& edges = out_[v];
        for (std::uint32_t idx = 0; idx < edges.size(); ++idx) {
            if (edges[idx].removed) continue;
            markStamp[edges[idx].to] = stamp;
            markOffset[edges[idx].to] = edges[idx].srcStart;
            markIndex[edges[idx].to] = idx;
        }
        for (const GraphEdge& first : edges) {
            if (first.removed) continue;
            for (const GraphEdge& second : out_[first.to]) {
                if (second.removed || second.to == v || markStamp[second.to] != stamp) continue;
                const int viaPath = first.srcStart + second.srcStart;
                if (std::abs(viaPath - markOffset[second.to]) <= fuzz) {
                    reduce.emplace_back(v, markIndex[second.to]);
                    markStamp[second.to] = 0;   // mos e shto dy herë
                }
            }
        }
    }
    std::size_t removed = 0;
    for (const auto& item : reduce) {
        if (out_[item.first][item.second].removed) continue;
        removeEdgePair(item.first, item.second);
        ++removed;
    }
    stats_.transitiveRemoved += removed;
    refreshStats();
}

std::size_t OverlapGraph::popBubbles() {
    std::size_t removedReads = 0;
    auto deactivate = [&](std::uint32_t read) {
        for (std::uint32_t side = 0; side < 2; ++side) {
            const std::uint32_t node = 2 * read + side;
            for (std::size_t idx = 0; idx < out_[node].size(); ++idx)
                if (!out_[node][idx].removed) removeEdgePair(node, idx);
        }
        alive_[read] = false;
        ++removedReads;
    };
    std::vector<std::uint32_t> successorsA;
    for (std::uint32_t v = 0; v < out_.size(); ++v) {
        if (!alive_[v >> 1] || outDegree(v) < 2) continue;
        bool changed = true;
        while (changed) {
            changed = false;
            std::vector<std::uint32_t> successors;
            for (const GraphEdge& e : out_[v])
                if (!e.removed) successors.push_back(e.to);
            for (std::size_t x = 0; x < successors.size() && !changed; ++x) {
                for (std::size_t y = x + 1; y < successors.size() && !changed; ++y) {
                    const std::uint32_t a = successors[x];
                    const std::uint32_t b = successors[y];
                    if ((a >> 1) == (b >> 1)) continue;
                    successorsA.clear();
                    for (const GraphEdge& e : out_[a])
                        if (!e.removed) successorsA.push_back(e.to);
                    bool converge = false;
                    for (const GraphEdge& e : out_[b]) {
                        if (e.removed) continue;
                        if (std::find(successorsA.begin(), successorsA.end(), e.to) != successorsA.end()) converge = true;
                    }
                    if (!converge) continue;
                    // Mbahet read-i më i gjatë; tjetri ka të njëjtën hapësirë në gjenom.
                    const std::uint32_t ra = a >> 1;
                    const std::uint32_t rb = b >> 1;
                    const bool dropA = lengths_[ra] < lengths_[rb] || (lengths_[ra] == lengths_[rb] && ra > rb);
                    deactivate(dropA ? ra : rb);
                    changed = true;
                }
            }
        }
    }
    stats_.bubbleReadsRemoved += removedReads;
    refreshStats();
    return removedReads;
}

void OverlapGraph::removeTips(int maxTipReads) {
    if (maxTipReads <= 0) return;
    std::size_t removedReads = 0;
    const std::size_t nodes = out_.size();
    for (std::uint32_t v = 0; v < nodes; ++v) {
        if (!alive_[v >> 1] || inDegree(v) != 0 || outDegree(v) != 1) continue;
        std::vector<std::uint32_t> path{v};
        std::uint32_t current = v;
        bool joinsBranch = false;
        while (static_cast<int>(path.size()) <= maxTipReads) {
            if (outDegree(current) != 1) break;
            std::uint32_t next = 0;
            for (const GraphEdge& e : out_[current])
                if (!e.removed) next = e.to;
            if (inDegree(next) >= 2) {
                joinsBranch = true;
                break;
            }
            if ((next >> 1) == (v >> 1)) break;
            path.push_back(next);
            current = next;
        }
        if (!joinsBranch || static_cast<int>(path.size()) > maxTipReads) continue;
        for (std::uint32_t node : path) {
            for (std::uint32_t side = 0; side < 2; ++side) {
                const std::uint32_t oriented = (node & ~1u) | side;
                for (std::size_t idx = 0; idx < out_[oriented].size(); ++idx)
                    if (!out_[oriented][idx].removed) removeEdgePair(oriented, idx);
            }
            alive_[node >> 1] = false;
            ++removedReads;
        }
    }
    stats_.tipReadsRemoved += removedReads;
    refreshStats();
}

void OverlapGraph::dropWeakEdges(double ratio) {
    if (ratio <= 0.0) return;
    std::vector<std::pair<std::uint32_t, std::uint32_t>> weak;
    for (std::uint32_t v = 0; v < out_.size(); ++v) {
        if (!alive_[v >> 1] || outDegree(v) < 2) continue;
        int longest = 0;
        for (const GraphEdge& e : out_[v])
            if (!e.removed) longest = std::max(longest, e.length);
        for (std::uint32_t idx = 0; idx < out_[v].size(); ++idx) {
            const GraphEdge& e = out_[v][idx];
            if (!e.removed && e.length < ratio * longest) weak.emplace_back(v, idx);
        }
    }
    std::size_t removed = 0;
    for (const auto& item : weak) {
        if (out_[item.first][item.second].removed) continue;
        removeEdgePair(item.first, item.second);
        ++removed;
    }
    stats_.weakRemoved += removed;
    refreshStats();
}

void OverlapGraph::countBranches() { refreshStats(); }

void OverlapGraph::refreshStats() {
    stats_.nodes = 0;
    stats_.edges = 0;
    stats_.branchNodes = 0;
    stats_.isolatedReads = 0;
    for (std::uint32_t v = 0; v < out_.size(); ++v) {
        if (!alive_[v >> 1]) continue;
        ++stats_.nodes;
        const std::size_t degree = outDegree(v);
        stats_.edges += degree;
        if (degree >= 2) ++stats_.branchNodes;
        if ((v & 1u) == 0 && degree == 0 && outDegree(v | 1u) == 0) ++stats_.isolatedReads;
    }
}

std::vector<std::vector<PathStep>> OverlapGraph::unitigPaths() const {
    std::vector<std::vector<PathStep>> paths;
    std::vector<bool> visited(lengths_.size(), false);
    auto uniqueOut = [&](std::uint32_t node, const GraphEdge** edge) -> bool {
        const GraphEdge* found = nullptr;
        for (const GraphEdge& e : out_[node]) {
            if (e.removed) continue;
            if (found != nullptr) return false;
            found = &e;
        }
        *edge = found;
        return found != nullptr;
    };
    for (std::uint32_t v = 0; v < out_.size(); ++v) {
        if (!alive_[v >> 1] || visited[v >> 1]) continue;
        // Kthehu mbrapa deri te fillimi i rrugës pa degëzime.
        std::uint32_t start = v;
        for (std::size_t steps = 0; steps < lengths_.size(); ++steps) {
            const GraphEdge* back = nullptr;
            if (!uniqueOut(start ^ 1u, &back)) break;          // in-degree != 1
            const std::uint32_t previous = back->to ^ 1u;
            const GraphEdge* forward = nullptr;
            if (!uniqueOut(previous, &forward)) break;         // paraardhësi degëzohet
            if ((previous >> 1) == (v >> 1) || visited[previous >> 1]) break;
            start = previous;
        }
        std::vector<PathStep> path;
        PathStep first;
        first.node = start;
        path.push_back(first);
        visited[start >> 1] = true;
        std::uint32_t current = start;
        for (;;) {
            const GraphEdge* edge = nullptr;
            if (!uniqueOut(current, &edge)) break;
            const std::uint32_t next = edge->to;
            if (visited[next >> 1] || inDegree(next) != 1) break;
            PathStep step;
            step.node = next;
            step.srcStart = edge->srcStart;
            step.dstEnd = edge->dstEnd;
            step.length = edge->length;
            step.errors = edge->errors;
            path.push_back(step);
            visited[next >> 1] = true;
            current = next;
        }
        paths.push_back(std::move(path));
    }
    return paths;
}

std::vector<std::vector<PathStep>> OverlapGraph::greedyPaths(const std::vector<std::uint32_t>& readLengths,
                                                             const std::vector<OverlapRecord>& records,
                                                             const std::vector<bool>& active) {
    const std::size_t readCount = readLengths.size();
    std::vector<std::uint32_t> order;
    for (std::uint32_t idx = 0; idx < records.size(); ++idx) {
        const OverlapRecord& rec = records[idx];
        if (isDovetail(rec) && active[rec.a] && active[rec.b]) order.push_back(idx);
    }
    std::stable_sort(order.begin(), order.end(), [&](std::uint32_t x, std::uint32_t y) {
        const OverlapRecord& a = records[x];
        const OverlapRecord& b = records[y];
        if (a.score != b.score) return a.score > b.score;
        return a.length() > b.length();
    });
    // Skajet: 2r = koka (fillimi i forward), 2r+1 = bishti (fundi i forward).
    const std::uint32_t none = 0xFFFFFFFFu;
    std::vector<std::uint32_t> linkEnd(2 * readCount, none);
    std::vector<std::uint32_t> linkRecord(2 * readCount, none);
    UnionFind components(readCount);
    for (std::uint32_t idx : order) {
        const OverlapRecord& rec = records[idx];
        std::uint32_t endA = 0;
        std::uint32_t endB = 0;
        if (rec.kind == OverlapKind::DovetailAB) {
            endA = 2 * rec.a + 1;                          // bishti i a
            endB = 2 * rec.b + (rec.rel == 0 ? 0u : 1u);   // fillimi i b^rel
        } else {
            endA = 2 * rec.a;                              // koka e a
            endB = 2 * rec.b + (rec.rel == 0 ? 1u : 0u);   // fundi i b^rel
        }
        if (linkEnd[endA] != none || linkEnd[endB] != none) continue;
        if (!components.unite(rec.a, rec.b)) continue;
        linkEnd[endA] = endB;
        linkEnd[endB] = endA;
        linkRecord[endA] = idx;
        linkRecord[endB] = idx;
    }

    std::vector<std::vector<PathStep>> paths;
    std::vector<bool> visited(readCount, false);
    for (std::uint32_t r = 0; r < readCount; ++r) {
        if (!active[r] || visited[r]) continue;
        const bool headFree = linkEnd[2 * r] == none;
        const bool tailFree = linkEnd[2 * r + 1] == none;
        if (!headFree && !tailFree) continue;   // jo skaj i rrugës (do arrihet nga një skaj)
        std::uint32_t read = r;
        std::uint32_t orientation = headFree ? 0u : 1u;
        std::vector<PathStep> path;
        PathStep step;
        step.node = 2 * read + orientation;
        path.push_back(step);
        visited[read] = true;
        for (;;) {
            const std::uint32_t exitEnd = 2 * read + (orientation == 0 ? 1u : 0u);
            const std::uint32_t entry = linkEnd[exitEnd];
            if (entry == none) break;
            const std::uint32_t nextRead = entry >> 1;
            if (visited[nextRead]) break;
            const std::uint32_t nextOrientation = (entry & 1u) == 0 ? 0u : 1u;
            const OverlapRecord& rec = records[linkRecord[exitEnd]];
            std::uint32_t from1 = 0, from2 = 0;
            GraphEdge e1, e2;
            recordEdges(rec, readLengths[rec.a], readLengths[rec.b], from1, e1, from2, e2);
            const std::uint32_t fromNode = 2 * read + orientation;
            const GraphEdge& edge = (from1 == fromNode) ? e1 : e2;
            PathStep next;
            next.node = 2 * nextRead + nextOrientation;
            next.srcStart = edge.srcStart;
            next.dstEnd = edge.dstEnd;
            next.length = edge.length;
            next.errors = edge.errors;
            path.push_back(next);
            visited[nextRead] = true;
            read = nextRead;
            orientation = nextOrientation;
        }
        paths.push_back(std::move(path));
    }
    return paths;
}

std::size_t OverlapGraph::memoryBytes() const {
    std::size_t bytes = out_.capacity() * sizeof(std::vector<GraphEdge>);
    for (const auto& list : out_) bytes += list.capacity() * sizeof(GraphEdge);
    return bytes;
}
