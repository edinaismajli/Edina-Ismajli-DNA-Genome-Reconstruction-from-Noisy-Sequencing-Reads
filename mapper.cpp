#include "mapper.h"

#include "dna_utils.h"
#include "overlap.h"

#include <algorithm>
#include <cstdlib>
#include <cmath>

namespace {

struct Seed {
    std::uint32_t target;
    std::uint8_t rel;
    std::int32_t offset;   // pozicioni në target ku fillon read-i i orientuar
};

struct Cluster {
    std::uint32_t target;
    std::uint8_t rel;
    int lo;
    int hi;
    int count;
};

struct Anchor {
    std::uint32_t target;
    std::uint8_t rel;
    std::int32_t q;   // pozicioni në query-n e orientuar
    std::int32_t t;   // pozicioni në target
};

void orientInto(const std::string& seq, bool reverse, std::string& out) {
    if (!reverse) {
        out = seq;
        return;
    }
    out.resize(seq.size());
    const std::size_t n = seq.size();
    for (std::size_t i = 0; i < n; ++i) out[n - 1 - i] = complementBase(seq[i]);
}

void countOps(const std::string& ops, int& matches, int& cost) {
    matches = 0;
    cost = 0;
    for (char op : ops) {
        if (op == 'M')
            ++matches;
        else
            ++cost;
    }
}

}  // namespace

void SequenceMapper::build(const std::vector<const std::string*>& targets, const MapperParams& params,
                           int threads) {
    targets_ = targets;
    params_ = params;
    index_.build(targets, params.k, params.w, threads, 0);
}

bool SequenceMapper::mapRead(const std::string& read, ReadHit& hit, std::uint64_t* cells) const {
    hit = ReadHit();
    const int m = static_cast<int>(read.size());
    const int k = params_.k;
    if (m < k || targets_.empty()) return false;
    static thread_local std::vector<Minimizer> minimizers;
    static thread_local std::vector<Seed> seeds;
    static thread_local std::vector<Cluster> clusters;
    static thread_local std::string oriented;
    computeMinimizers(read, k, params_.w, minimizers);
    seeds.clear();
    for (const Minimizer& mz : minimizers) {
        const std::uint64_t* begin = nullptr;
        const std::uint64_t* end = nullptr;
        if (index_.find(mz.hash, &begin, &end) == 0) continue;
        for (const std::uint64_t* it = begin; it != end; ++it) {
            const MinimizerIndex::Hit h = MinimizerIndex::unpack(*it);
            Seed seed;
            seed.target = h.id;
            seed.rel = static_cast<std::uint8_t>(mz.strand ^ h.strand);
            const int qpos = seed.rel == 0 ? static_cast<int>(mz.pos) : m - static_cast<int>(mz.pos) - k;
            seed.offset = static_cast<int>(h.pos) - qpos;
            seeds.push_back(seed);
        }
    }
    if (seeds.empty()) return false;
    std::sort(seeds.begin(), seeds.end(), [](const Seed& a, const Seed& b) {
        if (a.target != b.target) return a.target < b.target;
        if (a.rel != b.rel) return a.rel < b.rel;
        return a.offset < b.offset;
    });
    // Grupim me lidhje të vetme: diagonalet afër njëra-tjetrës = e njëjta vendosje.
    const int eps = 10 + static_cast<int>(std::ceil(params_.maxErrorRate * m));
    clusters.clear();
    for (std::size_t i = 0; i < seeds.size();) {
        std::size_t j = i + 1;
        while (j < seeds.size() && seeds[j].target == seeds[i].target && seeds[j].rel == seeds[i].rel &&
               seeds[j].offset - seeds[j - 1].offset <= eps)
            ++j;
        const int count = static_cast<int>(j - i);
        if (count >= params_.minAnchors) {
            Cluster c;
            c.target = seeds[i].target;
            c.rel = seeds[i].rel;
            c.lo = seeds[i].offset;
            c.hi = seeds[j - 1].offset;
            c.count = count;
            clusters.push_back(c);
        }
        i = j;
    }
    if (clusters.empty()) return false;
    std::sort(clusters.begin(), clusters.end(), [](const Cluster& a, const Cluster& b) {
        if (a.count != b.count) return a.count > b.count;
        if (a.target != b.target) return a.target < b.target;
        if (a.rel != b.rel) return a.rel < b.rel;
        return a.lo < b.lo;
    });
    if (static_cast<int>(clusters.size()) > params_.maxCandidates)
        clusters.resize(static_cast<std::size_t>(params_.maxCandidates));

    int bestScore = -1;
    int secondScore = -1;
    for (const Cluster& c : clusters) {
        const std::string& target = *targets_[c.target];
        const int n = static_cast<int>(target.size());
        orientInto(read, c.rel != 0, oriented);
        const int center = c.lo + (c.hi - c.lo) / 2;
        const int band = (c.hi - c.lo) / 2 + 12 + static_cast<int>(std::ceil(params_.maxErrorRate * m / 2.0));
        ScoredAlignment aln = alignScored(oriented.data(), m, target.data(), n, center - band, center + band,
                                          EndMode::Overlap);
        if (cells != nullptr) *cells += aln.cells;
        if (!aln.ok) continue;
        const int alignedQuery = aln.qEnd - aln.qStart;
        const int alignedLength = std::max(alignedQuery, aln.tEnd - aln.tStart);
        const int minimum = std::min(m, std::max(2 * k, 30));
        if (alignedQuery < minimum) continue;
        if (aln.errors > static_cast<int>(std::floor(params_.maxErrorRate * alignedLength)) + 1) continue;
        if (aln.score > bestScore) {
            secondScore = bestScore;
            bestScore = aln.score;
            hit.mapped = true;
            hit.target = c.target;
            hit.reverse = c.rel != 0;
            hit.qStart = aln.qStart;
            hit.qEnd = aln.qEnd;
            hit.tStart = aln.tStart;
            hit.tEnd = aln.tEnd;
            hit.score = aln.score;
            hit.errors = aln.errors;
            hit.ops.swap(aln.ops);
        } else if (aln.score > secondScore) {
            secondScore = aln.score;
        }
    }
    hit.secondScore = secondScore;
    return hit.mapped;
}

std::vector<AlignmentBlock> SequenceMapper::alignLong(const std::string& query, std::uint64_t* cells) const {
    std::vector<AlignmentBlock> blocks;
    const int m = static_cast<int>(query.size());
    const int k = params_.k;
    if (m < k || targets_.empty()) return blocks;
    std::vector<Minimizer> minimizers;
    computeMinimizers(query, k, params_.w, minimizers);
    std::vector<Anchor> anchors;
    for (const Minimizer& mz : minimizers) {
        const std::uint64_t* begin = nullptr;
        const std::uint64_t* end = nullptr;
        if (index_.find(mz.hash, &begin, &end) == 0) continue;
        for (const std::uint64_t* it = begin; it != end; ++it) {
            const MinimizerIndex::Hit h = MinimizerIndex::unpack(*it);
            Anchor a;
            a.target = h.id;
            a.rel = static_cast<std::uint8_t>(mz.strand ^ h.strand);
            a.q = a.rel == 0 ? static_cast<int>(mz.pos) : m - static_cast<int>(mz.pos) - k;
            a.t = static_cast<int>(h.pos);
            anchors.push_back(a);
        }
    }
    std::sort(anchors.begin(), anchors.end(), [](const Anchor& a, const Anchor& b) {
        if (a.target != b.target) return a.target < b.target;
        if (a.rel != b.rel) return a.rel < b.rel;
        if (a.t != b.t) return a.t < b.t;
        return a.q < b.q;
    });

    std::string oriented[2];
    bool orientedReady[2] = {false, false};
    std::vector<double> score;
    std::vector<int> predecessor;
    std::vector<char> used;
    std::vector<AlignmentBlock> candidates;

    for (std::size_t groupStart = 0; groupStart < anchors.size();) {
        std::size_t groupEnd = groupStart;
        while (groupEnd < anchors.size() && anchors[groupEnd].target == anchors[groupStart].target &&
               anchors[groupEnd].rel == anchors[groupStart].rel)
            ++groupEnd;
        const std::size_t count = groupEnd - groupStart;
        const Anchor* group = anchors.data() + groupStart;
        // Chaining me programim dinamik: f(i) = k + max_j { f(j) + min(dq, dt, k) - gap(|dq - dt|) }.
        score.assign(count, 0.0);
        predecessor.assign(count, -1);
        for (std::size_t i = 0; i < count; ++i) {
            score[i] = k;
            const std::size_t stop = i > static_cast<std::size_t>(params_.chainLookback)
                                         ? i - static_cast<std::size_t>(params_.chainLookback)
                                         : 0;
            for (std::size_t j = i; j-- > stop;) {
                const int dt = group[i].t - group[j].t;
                const int dq = group[i].q - group[j].q;
                if (dt > params_.maxGap) break;
                if (dt <= 0 || dq <= 0 || dq > params_.maxGap) continue;
                const int gap = std::abs(dq - dt);
                const double beta = gap == 0 ? 0.0 : 0.01 * k * gap + 0.5 * std::log2(static_cast<double>(gap));
                const double value = score[j] + std::min(std::min(dq, dt), k) - beta;
                if (value > score[i]) {
                    score[i] = value;
                    predecessor[i] = static_cast<int>(j);
                }
            }
        }
        std::vector<std::size_t> order(count);
        for (std::size_t i = 0; i < count; ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            if (score[a] != score[b]) return score[a] > score[b];
            return a < b;
        });
        used.assign(count, 0);
        for (std::size_t top : order) {
            if (used[top]) continue;
            std::vector<std::size_t> chain;
            int current = static_cast<int>(top);
            double base = 0.0;
            while (current >= 0 && !used[static_cast<std::size_t>(current)]) {
                chain.push_back(static_cast<std::size_t>(current));
                used[static_cast<std::size_t>(current)] = 1;
                current = predecessor[static_cast<std::size_t>(current)];
            }
            if (current >= 0) base = score[static_cast<std::size_t>(current)];
            const double chainScore = score[top] - base;
            if (static_cast<int>(chain.size()) < params_.minChainAnchors || chainScore < params_.minChainScore)
                continue;
            std::reverse(chain.begin(), chain.end());

            const std::uint8_t rel = group[0].rel;
            if (!orientedReady[rel]) {
                orientInto(query, rel != 0, oriented[rel]);
                orientedReady[rel] = true;
            }
            const std::string& q = oriented[rel];
            const std::string& t = *targets_[group[0].target];
            const int n = static_cast<int>(t.size());

            // Rreshtimi copë-copë: anchor-at janë përputhje të sakta k-mer-ash,
            // zbrazëtirat mes tyre rreshtohen globalisht me DP në brez me gap afin.
            std::string middle;
            int qi = group[chain[0]].q;
            int ti = group[chain[0]].t;
            const int q0 = qi;
            const int t0 = ti;
            int anchorsUsed = 0;
            for (std::size_t idx : chain) {
                const Anchor& a = group[idx];
                if (a.q >= qi && a.t >= ti) {
                    if (a.q > qi || a.t > ti) {
                        const Alignment gap = alignGlobalAffine(q.substr(static_cast<std::size_t>(qi), static_cast<std::size_t>(a.q - qi)),
                                                                t.substr(static_cast<std::size_t>(ti), static_cast<std::size_t>(a.t - ti)), 16);
                        if (cells != nullptr) *cells += gap.cells;
                        middle += gap.ops;
                    }
                    middle.append(static_cast<std::size_t>(k), 'M');
                    qi = a.q + k;
                    ti = a.t + k;
                    ++anchorsUsed;
                } else if (a.q - a.t == qi - ti && a.q + k > qi) {
                    const int extra = a.q + k - qi;
                    middle.append(static_cast<std::size_t>(extra), 'M');
                    qi += extra;
                    ti += extra;
                    ++anchorsUsed;
                }
            }

            // Zgjatja e skajeve me X-drop (majtas në sekuencat e kthyera mbrapsht).
            std::string leftOps;
            int leftQ = 0;
            int leftT = 0;
            if (q0 > 0 && t0 > 0) {
                const int qLen = std::min(q0, params_.maxFlank);
                const int tLen = std::min(t0, qLen + params_.flankBand);
                std::string rq(q.begin() + (q0 - qLen), q.begin() + q0);
                std::string rt(t.begin() + (t0 - tLen), t.begin() + t0);
                std::reverse(rq.begin(), rq.end());
                std::reverse(rt.begin(), rt.end());
                ScoredAlignment ext = alignScored(rq.data(), qLen, rt.data(), tLen, -params_.flankBand,
                                                  params_.flankBand, EndMode::Extension, 60, 3, 3);
                if (cells != nullptr) *cells += ext.cells;
                if (ext.ok && ext.score > 0) {
                    leftQ = ext.qEnd;
                    leftT = ext.tEnd;
                    leftOps.assign(ext.ops.rbegin(), ext.ops.rend());
                }
            }
            std::string rightOps;
            int rightQ = 0;
            int rightT = 0;
            if (qi < m && ti < n) {
                const int qLen = std::min(m - qi, params_.maxFlank);
                const int tLen = std::min(n - ti, qLen + params_.flankBand);
                ScoredAlignment ext = alignScored(q.data() + qi, qLen, t.data() + ti, tLen, -params_.flankBand,
                                                  params_.flankBand, EndMode::Extension, 60, 3, 3);
                if (cells != nullptr) *cells += ext.cells;
                if (ext.ok && ext.score > 0) {
                    rightQ = ext.qEnd;
                    rightT = ext.tEnd;
                    rightOps.swap(ext.ops);
                }
            }

            AlignmentBlock block;
            block.target = group[0].target;
            block.reverse = rel != 0;
            block.qStart = q0 - leftQ;
            block.tStart = t0 - leftT;
            block.qEnd = qi + rightQ;
            block.tEnd = ti + rightT;
            block.ops = leftOps + middle + rightOps;
            block.anchors = anchorsUsed;
            block.chainScore = chainScore;
            countOps(block.ops, block.matches, block.cost);
            candidates.push_back(std::move(block));
        }
        groupStart = groupEnd;
    }

    // Blloqet kryesore: më i miri i pari; hidhen ata që mbulojnë kryesisht të njëjtën
    // pjesë të query-t (kopje të përsëritjeve në vende të tjera të target-it).
    std::sort(candidates.begin(), candidates.end(), [](const AlignmentBlock& a, const AlignmentBlock& b) {
        if (a.matches != b.matches) return a.matches > b.matches;
        if (a.target != b.target) return a.target < b.target;
        return a.tStart < b.tStart;
    });
    std::vector<std::pair<int, int>> accepted;
    for (AlignmentBlock& block : candidates) {
        const int start = block.forwardStart(m);
        const int end = block.forwardEnd(m);
        int overlap = 0;
        for (const auto& range : accepted) overlap += std::max(0, std::min(end, range.second) - std::max(start, range.first));
        if (2 * overlap > end - start) continue;
        accepted.emplace_back(start, end);
        blocks.push_back(std::move(block));
    }
    std::sort(blocks.begin(), blocks.end(), [m](const AlignmentBlock& a, const AlignmentBlock& b) {
        return a.forwardStart(m) < b.forwardStart(m);
    });
    return blocks;
}
