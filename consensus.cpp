#include "consensus.h"

#include "dna_utils.h"
#include "stats.h"

#include <algorithm>
#include <cmath>

namespace {

struct PileCell {
    float w[5] = {0, 0, 0, 0, 0};          // peshat për A, C, G, T, fshirje
    std::uint16_t c[5] = {0, 0, 0, 0, 0};  // numri i reads për secilin alel
};

struct InsertionEvent {
    std::uint32_t contig;
    std::int32_t pos;    // inserimi bëhet para bazës pos të contig-ut
    std::string bases;
    float weight;
};

inline void bump(std::uint16_t& value) {
    if (value < 65535) ++value;
}

class Pileup {
public:
    explicit Pileup(const std::vector<std::string>& contigs) : cells_(contigs.size()) {
        for (std::size_t c = 0; c < contigs.size(); ++c) cells_[c].assign(contigs[c].size(), PileCell());
    }

    void add(const Read& read, const ReadHit& hit, bool useQualities) {
        const std::string& seq = read.seq;
        const int m = static_cast<int>(seq.size());
        oriented_ = hit.reverse ? reverseComplement(seq) : seq;
        const bool weighted = useQualities && read.qual.size() == seq.size();
        auto weightAt = [&](int index) -> float {
            if (!weighted) return 1.0f;
            index = std::max(0, std::min(m - 1, index));
            const int original = hit.reverse ? m - 1 - index : index;
            return baseWeight(static_cast<unsigned char>(read.qual[static_cast<std::size_t>(original)]));
        };
        std::vector<PileCell>& cells = cells_[hit.target];
        int i = hit.qStart;
        int j = hit.tStart;
        const std::string& ops = hit.ops;
        for (std::size_t o = 0; o < ops.size();) {
            const char op = ops[o];
            if (op == 'M' || op == 'X') {
                const int code = baseCode(oriented_[static_cast<std::size_t>(i)]);
                if (code < 4) {
                    PileCell& cell = cells[static_cast<std::size_t>(j)];
                    cell.w[code] += weightAt(i);
                    bump(cell.c[code]);
                }
                ++i;
                ++j;
                ++o;
            } else if (op == 'D') {
                PileCell& cell = cells[static_cast<std::size_t>(j)];
                cell.w[4] += 0.5f * (weightAt(i - 1) + weightAt(i));
                bump(cell.c[4]);
                ++j;
                ++o;
            } else {
                InsertionEvent event;
                event.contig = hit.target;
                event.pos = j;
                float sum = 0.0f;
                while (o < ops.size() && ops[o] == 'I') {
                    event.bases += oriented_[static_cast<std::size_t>(i)];
                    sum += weightAt(i);
                    ++i;
                    ++o;
                }
                event.weight = sum / static_cast<float>(event.bases.size());
                insertions_.push_back(std::move(event));
            }
        }
    }

    // Grupet e inserimeve (pozicion, baza) me peshën e tyre, për çdo contig.
    struct InsertionGroup {
        std::int32_t pos;
        std::string bases;
        float weight;
        int count;
    };

    std::vector<std::vector<InsertionGroup>> insertionGroups(std::size_t contigCount) {
        std::sort(insertions_.begin(), insertions_.end(), [](const InsertionEvent& a, const InsertionEvent& b) {
            if (a.contig != b.contig) return a.contig < b.contig;
            if (a.pos != b.pos) return a.pos < b.pos;
            return a.bases < b.bases;
        });
        std::vector<std::vector<InsertionGroup>> groups(contigCount);
        for (std::size_t e = 0; e < insertions_.size();) {
            std::size_t f = e;
            InsertionGroup g;
            g.pos = insertions_[e].pos;
            g.bases = insertions_[e].bases;
            g.weight = 0.0f;
            g.count = 0;
            while (f < insertions_.size() && insertions_[f].contig == insertions_[e].contig &&
                   insertions_[f].pos == g.pos && insertions_[f].bases == g.bases) {
                g.weight += insertions_[f].weight;
                ++g.count;
                ++f;
            }
            groups[insertions_[e].contig].push_back(std::move(g));
            e = f;
        }
        return groups;
    }

    // Ndërton konsensusin për çdo contig dhe numëron ndryshimet ndaj draft-it.
    void buildConsensus(std::vector<std::string>& contigs, PolishRound& round) {
        const std::vector<std::vector<InsertionGroup>> groups = insertionGroups(contigs.size());
        constexpr std::int32_t window = 2;
        for (std::uint32_t c = 0; c < contigs.size(); ++c) {
            const std::string& draft = contigs[c];
            const std::vector<PileCell>& cells = cells_[c];
            // Inserimet: zgjidhen "majat" sipas peshës. Peshat e inserimeve me të njëjtën gjatësi
            // brenda +-2 pozicioneve bashkohen, sepse gabimet afër bëjnë që reads ta vendosin
            // të njëjtin inserim në vende paksa të ndryshme. Pranohet nëse > 50% e peshës së
            // reads që e kalojnë vendin.
            std::vector<std::size_t> order(groups[c].size());
            for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
            std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
                if (groups[c][a].weight != groups[c][b].weight) return groups[c][a].weight > groups[c][b].weight;
                return a < b;
            });
            const std::vector<InsertionGroup>& list = groups[c];   // e renditur sipas pozicionit
            std::vector<char> blocked(draft.size() + 1, 0);
            std::vector<std::pair<std::int32_t, const std::string*>> accepted;
            for (std::size_t index : order) {
                const InsertionGroup& g = list[index];
                if (g.pos <= 0 || g.pos >= static_cast<std::int32_t>(draft.size())) continue;
                if (blocked[static_cast<std::size_t>(g.pos)]) continue;
                float pooled = g.weight;
                for (std::size_t j = index; j-- > 0 && list[j].pos >= g.pos - window;)
                    if (list[j].bases.size() == g.bases.size()) pooled += list[j].weight;
                for (std::size_t j = index + 1; j < list.size() && list[j].pos <= g.pos + window; ++j)
                    if (list[j].bases.size() == g.bases.size()) pooled += list[j].weight;
                const float spanning = std::min(total(cells[static_cast<std::size_t>(g.pos - 1)]),
                                                total(cells[static_cast<std::size_t>(g.pos)]));
                if (pooled > 0.5f * spanning) {
                    accepted.emplace_back(g.pos, &g.bases);
                    const std::int32_t from = std::max<std::int32_t>(0, g.pos - window);
                    const std::int32_t to = std::min<std::int32_t>(static_cast<std::int32_t>(draft.size()), g.pos + window);
                    for (std::int32_t x = from; x <= to; ++x) blocked[static_cast<std::size_t>(x)] = 1;
                }
            }
            std::sort(accepted.begin(), accepted.end());
            std::size_t next = 0;
            std::string polished;
            polished.reserve(draft.size() + draft.size() / 50 + 16);
            for (std::size_t p = 0; p < draft.size(); ++p) {
                if (next < accepted.size() && accepted[next].first == static_cast<std::int32_t>(p)) {
                    polished += *accepted[next].second;
                    round.insertions += accepted[next].second->size();
                    ++next;
                }
                const PileCell& cell = cells[p];
                if (total(cell) <= 0.0f) {
                    polished += draft[p];   // pa mbulim: mbetet baza e draft-it
                    continue;
                }
                const int draftCode = baseCode(draft[p]);
                int best = draftCode < 4 ? draftCode : 0;
                for (int a = 0; a < 5; ++a)
                    if (cell.w[a] > cell.w[best]) best = a;
                if (best == 4) {
                    ++round.deletions;
                    continue;
                }
                const char base = codeToBase(best);
                if (base != draft[p]) ++round.substitutions;
                polished += base;
            }
            contigs[c].swap(polished);
        }
    }

    void computeSupport(const std::vector<std::string>& contigs, const ConsensusParams& params,
                        PolishResult& result) {
        result.support.assign(contigs.size(), std::vector<SiteSupport>());
        result.mixedSites.clear();
        const std::vector<std::vector<InsertionGroup>> groups = insertionGroups(contigs.size());
        double depthSum = 0.0;
        std::size_t bases = 0;
        result.lowCoverageBases = 0;
        for (std::uint32_t c = 0; c < contigs.size(); ++c) {
            const std::string& seq = contigs[c];
            std::vector<SiteSupport>& support = result.support[c];
            support.resize(seq.size());
            std::vector<int> insertionReads(seq.size() + 1, 0);
            for (const InsertionGroup& g : groups[c])
                if (g.pos >= 0 && g.pos <= static_cast<std::int32_t>(seq.size())) insertionReads[static_cast<std::size_t>(g.pos)] += g.count;
            for (std::size_t p = 0; p < seq.size(); ++p) {
                const PileCell& cell = cells_[c][p];
                SiteSupport s;
                int depth = 0;
                for (int a = 0; a < 5; ++a) depth += cell.c[a];
                s.depth = static_cast<std::uint16_t>(std::min(depth, 65535));
                const int code = baseCode(seq[p]);
                s.support = code < 4 ? cell.c[code] : 0;
                int alt = -1;
                for (int a = 0; a < 5; ++a) {
                    if (a == code) continue;
                    if (alt < 0 || cell.c[a] > cell.c[alt]) alt = a;
                }
                if (alt >= 0 && cell.c[alt] > 0) {
                    s.alt = alt == 4 ? '-' : codeToBase(alt);
                    s.altCount = cell.c[alt];
                }
                s.insertionsBefore = static_cast<std::uint16_t>(std::min(insertionReads[p], 65535));
                support[p] = s;
                depthSum += depth;
                ++bases;
                if (depth < 3) ++result.lowCoverageBases;
                if (s.altCount >= params.mixedMinCount &&
                    s.altCount >= params.mixedMinFraction * static_cast<double>(std::max(1, depth))) {
                    MixedSite site;
                    site.contig = c;
                    site.pos = static_cast<std::int32_t>(p);
                    site.base = seq[p];
                    site.alt = s.alt;
                    site.depth = depth;
                    site.support = s.support;
                    site.altCount = s.altCount;
                    result.mixedSites.push_back(site);
                }
            }
        }
        result.meanDepth = bases > 0 ? depthSum / static_cast<double>(bases) : 0.0;
    }

private:
    static float total(const PileCell& cell) {
        return cell.w[0] + cell.w[1] + cell.w[2] + cell.w[3] + cell.w[4];
    }
    std::vector<std::vector<PileCell>> cells_;
    std::vector<InsertionEvent> insertions_;
    std::string oriented_;
};

}  // namespace

float baseWeight(int phred) {
    static const std::vector<float> table = [] {
        std::vector<float> values(94);
        for (int q = 0; q < 94; ++q) {
            const int capped = std::max(1, std::min(40, q));
            const double e = std::pow(10.0, -capped / 10.0);
            const double w = std::log10(3.0 * (1.0 - e) / e);
            values[static_cast<std::size_t>(q)] = static_cast<float>(std::max(0.05, w));
        }
        return values;
    }();
    return table[static_cast<std::size_t>(std::max(0, std::min(93, phred)))];
}

void polishContigs(std::vector<std::string>& contigs, const std::vector<const Read*>& reads,
                   const std::vector<char>& useForConsensus, const ConsensusParams& params,
                   PolishResult& result) {
    Timer timer;
    const int threads = resolveThreadCount(params.threads);
    result = PolishResult();
    std::vector<std::uint64_t> cells(static_cast<std::size_t>(threads), 0);
    std::vector<ReadHit> hits(reads.size());

    // Raundet e polimit + një kalim final vetëm për mbështetjen dhe metrikat.
    for (int round = 0; round <= params.rounds; ++round) {
        const bool final = round == params.rounds;
        Timer roundTimer;
        std::vector<const std::string*> targets;
        targets.reserve(contigs.size());
        for (const std::string& contig : contigs) targets.push_back(&contig);
        SequenceMapper mapper;
        mapper.build(targets, params.mapper, threads);
        result.mapperMemoryBytes = std::max(result.mapperMemoryBytes, mapper.memoryBytes());
        parallelFor(reads.size(), threads, [&](std::size_t i, int thread) {
            hits[i] = ReadHit();
            if (!final && !useForConsensus[i]) return;
            mapper.mapRead(reads[i]->seq, hits[i], &cells[static_cast<std::size_t>(thread)]);
        });
        Pileup pileup(contigs);
        PolishRound stats;
        for (std::size_t i = 0; i < reads.size(); ++i) {
            if (!hits[i].mapped) continue;
            ++stats.readsMapped;
            if (useForConsensus[i]) pileup.add(*reads[i], hits[i], params.useQualities);
        }
        if (!final) {
            pileup.buildConsensus(contigs, stats);
            stats.seconds = roundTimer.seconds();
            result.rounds.push_back(stats);
            continue;
        }
        pileup.computeSupport(contigs, params, result);
        result.readContig.assign(reads.size(), -1);
        result.readIncorporated.assign(reads.size(), 0);
        double identitySum = 0.0;
        for (std::size_t i = 0; i < reads.size(); ++i) {
            const ReadHit& hit = hits[i];
            if (!hit.mapped) continue;
            ++result.readsMappedFinal;
            result.readContig[i] = static_cast<int>(hit.target);
            const int alignedQuery = hit.qEnd - hit.qStart;
            const int alignedLength = std::max(alignedQuery, hit.tEnd - hit.tStart);
            identitySum += 1.0 - static_cast<double>(hit.errors) / std::max(1, alignedLength);
            if (2 * alignedQuery >= static_cast<int>(reads[i]->seq.size())) {
                result.readIncorporated[i] = 1;
                ++result.readsIncorporated;
            }
        }
        result.meanReadIdentity = result.readsMappedFinal > 0 ? identitySum / static_cast<double>(result.readsMappedFinal) : 0.0;
    }
    for (std::uint64_t value : cells) result.dpCells += value;
    result.seconds = timer.seconds();
}
