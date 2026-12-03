#include "evaluate.h"

#include "assembler.h"
#include "dna_utils.h"
#include "overlap.h"
#include "stats.h"

#include <algorithm>
#include <cstdlib>
#include <cstdio>
#include <map>
#include <set>
#include <sstream>
#include <tuple>

namespace {

std::string fixed(double value, int digits) {
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), "%.*f", digits, value);
    return buffer;
}

double safeDivide(double a, double b) { return b > 0 ? a / b : 0.0; }

double f1(double precision, double recall) {
    return precision + recall > 0 ? 2 * precision * recall / (precision + recall) : 0.0;
}

using VariantKey = std::tuple<std::string, std::int32_t, int, std::string, std::string>;

VariantKey keyOf(const Variant& v) {
    return VariantKey(v.chrom, v.pos, static_cast<int>(v.type), v.ref, v.alt);
}

}  // namespace

void compareVariants(const std::vector<Variant>& truth, const std::vector<Variant>& called,
                     const std::vector<Read>* reference, VariantMetrics& m) {
    m = VariantMetrics();
    std::map<std::string, const std::string*> referenceByName;
    if (reference != nullptr)
        for (const Read& r : *reference) referenceByName[r.name] = &r.seq;
    auto normalized = [&](Variant v) {
        const auto found = referenceByName.find(v.chrom);
        if (found != referenceByName.end() && v.type != VariantType::SNP) leftNormalize(*found->second, v);
        return v;
    };
    std::map<VariantKey, const Variant*> truthKeys;
    for (const Variant& t : truth) {
        const Variant v = normalized(t);
        truthKeys[keyOf(v)] = &t;
    }
    m.truth = truthKeys.size();
    for (const auto& item : truthKeys) {
        if (item.second->filter == "HET") ++m.truthHet;
        if (item.second->type == VariantType::SNP)
            ++m.truthSnp;
        else
            ++m.truthIndel;
    }
    std::set<VariantKey> seenAll;
    std::set<VariantKey> seenFiltered;
    for (const Variant& c : called) {
        const Variant v = normalized(c);
        const VariantKey key = keyOf(v);
        const bool filtered = v.filter == "PASS" || v.filter == "Mixed";
        const bool newAll = seenAll.insert(key).second;
        if (newAll) ++m.called;
        bool newFiltered = false;
        if (filtered) {
            newFiltered = seenFiltered.insert(key).second;
            if (newFiltered) ++m.calledFiltered;
        }
        const auto found = truthKeys.find(key);
        if (found == truthKeys.end()) continue;
        if (newAll) {
            ++m.tpAll;
            if (found->second->filter == "HET") ++m.tpHet;
        }
        if (newFiltered) {
            ++m.tpFiltered;
            if (found->second->type == VariantType::SNP)
                ++m.tpSnp;
            else
                ++m.tpIndel;
        }
    }
    m.precisionAll = safeDivide(static_cast<double>(m.tpAll), static_cast<double>(m.called));
    m.recallAll = safeDivide(static_cast<double>(m.tpAll), static_cast<double>(m.truth));
    m.f1All = f1(m.precisionAll, m.recallAll);
    m.precisionFiltered = safeDivide(static_cast<double>(m.tpFiltered), static_cast<double>(m.calledFiltered));
    m.recallFiltered = safeDivide(static_cast<double>(m.tpFiltered), static_cast<double>(m.truth));
    m.f1Filtered = f1(m.precisionFiltered, m.recallFiltered);
}

bool evaluateAssembly(const std::vector<Read>& truth, const std::vector<Read>& assembly,
                      const EvaluationParams& params, EvaluationResult& r, std::string& error) {
    Timer timer;
    r = EvaluationResult();
    if (truth.empty() || assembly.empty()) {
        error = "Mungon sekuenca origjinale ose rindertimi.";
        return false;
    }
    const int threads = resolveThreadCount(params.threads);
    std::vector<const std::string*> targets;
    std::vector<std::size_t> truthOffset;   // pozicioni i çdo sekuence në origjinalin e bashkuar
    for (const Read& t : truth) {
        truthOffset.push_back(r.truthLength);
        targets.push_back(&t.seq);
        r.truthLength += t.seq.size();
    }
    std::vector<std::size_t> lengths;
    for (const Read& a : assembly) {
        lengths.push_back(a.seq.size());
        r.assemblyLength += a.seq.size();
        r.longest = std::max(r.longest, a.seq.size());
    }
    r.contigs = assembly.size();
    r.n50 = computeN50(lengths);
    r.ng50 = computeN50(lengths, r.truthLength);

    SequenceMapper mapper;
    mapper.build(targets, params.mapper, threads);
    std::vector<std::vector<AlignmentBlock>> blocks(assembly.size());
    parallelFor(assembly.size(), threads, [&](std::size_t c, int) { blocks[c] = mapper.alignLong(assembly[c].seq); });

    // Bazat e mbuluara, kolonat e rreshtimit, misassemblies.
    std::vector<std::vector<std::pair<int, int>>> covered(truth.size());
    std::size_t spanSum = 0;
    long long costSum = 0;
    struct Placement {
        std::uint32_t target;
        int tStart;
        std::size_t contig;
        bool reverse;
    };
    std::vector<Placement> placements;
    for (std::size_t c = 0; c < assembly.size(); ++c) {
        const int m = static_cast<int>(assembly[c].seq.size());
        if (blocks[c].empty()) {
            ++r.unalignedContigs;
            r.unalignedBases += static_cast<std::size_t>(m);
            continue;
        }
        int alignedQuery = 0;
        const AlignmentBlock* primary = &blocks[c][0];
        for (const AlignmentBlock& b : blocks[c]) {
            covered[b.target].emplace_back(b.tStart, b.tEnd);
            spanSum += static_cast<std::size_t>(b.tEnd - b.tStart);
            costSum += b.cost;
            alignedQuery += b.qEnd - b.qStart;
            r.alignedColumns += b.ops.size();
            for (char op : b.ops) {
                if (op == 'M') ++r.matches;
                else if (op == 'X') ++r.mismatches;
                else if (op == 'I') ++r.insertions;
                else ++r.deletions;
            }
            if (b.matches > primary->matches) primary = &b;
        }
        r.unalignedBases += static_cast<std::size_t>(std::max(0, m - alignedQuery));
        placements.push_back(Placement{primary->target, primary->tStart, c, primary->reverse});
        for (std::size_t i = 1; i < blocks[c].size(); ++i) {
            const AlignmentBlock& a = blocks[c][i - 1];
            const AlignmentBlock& b = blocks[c][i];
            if (a.target != b.target) {
                ++r.translocations;
            } else if (a.reverse != b.reverse) {
                ++r.inversions;
            } else {
                const int queryGap = b.forwardStart(m) - a.forwardEnd(m);
                const int truthGap = a.reverse ? a.tStart - b.tEnd : b.tStart - a.tEnd;
                if (std::abs(truthGap - queryGap) > params.misassemblyDistance) ++r.relocations;
            }
        }
    }
    r.misassemblies = r.relocations + r.inversions + r.translocations;
    for (auto& intervals : covered) {
        std::sort(intervals.begin(), intervals.end());
        int start = -1, end = -1;
        for (const auto& interval : intervals) {
            if (interval.first > end) {
                if (end > start) r.truthCovered += static_cast<std::size_t>(end - start);
                start = interval.first;
                end = interval.second;
            } else {
                end = std::max(end, interval.second);
            }
        }
        if (end > start) r.truthCovered += static_cast<std::size_t>(end - start);
    }
    r.genomeFraction = safeDivide(static_cast<double>(r.truthCovered), static_cast<double>(r.truthLength));
    r.identity = safeDivide(static_cast<double>(r.matches), static_cast<double>(r.alignedColumns));
    // Vlerësimi i edit distance nga rreshtimi: gabimet në blloqe + origjinali i pambuluar
    // + bazat e rindërtimit pa rreshtim + bazat e mbuluara më shumë se një herë.
    r.editDistanceEstimate = costSum + static_cast<long long>(r.truthLength - r.truthCovered) +
                             static_cast<long long>(r.unalignedBases) +
                             static_cast<long long>(spanSum > r.truthCovered ? spanSum - r.truthCovered : 0);

    // Edit distance i saktë: contigs renditen dhe orientohen sipas vendit në origjinal,
    // bashkohen (pa N) dhe krahasohen me origjinalin e plotë me Landau-Vishkin.
    std::sort(placements.begin(), placements.end(), [](const Placement& a, const Placement& b) {
        if (a.target != b.target) return a.target < b.target;
        if (a.tStart != b.tStart) return a.tStart < b.tStart;
        return a.contig < b.contig;
    });
    std::string ordered;
    for (const Placement& p : placements) {
        const std::string& seq = assembly[p.contig].seq;
        ordered += p.reverse ? reverseComplement(seq) : seq;
    }
    for (std::size_t c = 0; c < assembly.size(); ++c)
        if (blocks[c].empty()) ordered += assembly[c].seq;
    std::string joinedTruth;
    joinedTruth.reserve(r.truthLength);
    for (const Read& t : truth) joinedTruth += t.seq;
    const long long cap = std::min<long long>(params.maxExactEditDistance, r.editDistanceEstimate + 1000);
    r.editDistance = editDistanceLV(ordered, joinedTruth, cap);
    const long long distance = r.editDistance >= 0 ? r.editDistance : r.editDistanceEstimate;
    r.accuracy = std::max(0.0, 1.0 - safeDivide(static_cast<double>(distance), static_cast<double>(r.truthLength)));
    r.seconds = timer.seconds();
    return true;
}

std::string formatEvaluation(const EvaluationResult& r) {
    std::ostringstream out;
    out << "=== Vleresimi ndaj sekuences origjinale ===\n";
    out << "Gjatesia e origjinalit / rindertimit: " << r.truthLength << " / " << r.assemblyLength << "\n";
    out << "Contigs / me i gjati / N50 / NG50:    " << r.contigs << " / " << r.longest << " / " << r.n50 << " / " << r.ng50 << "\n";
    out << "Pjesa e gjenomit e rindertuar:        " << fixed(100.0 * r.genomeFraction, 3) << "% (" << r.truthCovered << " baza)\n";
    out << "Identiteti i rreshtimit:              " << fixed(100.0 * r.identity, 4) << "% (" << r.mismatches
        << " zevendesime, " << r.insertions << " baza te shtuara, " << r.deletions << " baza qe mungojne)\n";
    out << "Edit distance (i sakte):              ";
    if (r.editDistance >= 0)
        out << r.editDistance << "\n";
    else
        out << "mbi kufirin, nuk u llogarit\n";
    out << "Edit distance (vleresim nga rreshtimi): " << r.editDistanceEstimate << "\n";
    out << "Saktesia 1 - ED/|origjinali|:         " << fixed(100.0 * r.accuracy, 4) << "%\n";
    out << "Misassemblies:                        " << r.misassemblies << " (zhvendosje " << r.relocations << ", inversione "
        << r.inversions << ", translokime " << r.translocations << ")\n";
    out << "Contigs / baza pa rreshtim:           " << r.unalignedContigs << " / " << r.unalignedBases << "\n";
    if (r.hasVariants) {
        const VariantMetrics& v = r.variants;
        out << "-- Variantet --\n";
        out << "Variante te verteta:                  " << v.truth << " (SNP " << v.truthSnp << ", indel " << v.truthIndel
            << ", heterozigote " << v.truthHet << ")\n";
        out << "Thirrje PASS+Mixed / te gjitha:       " << v.calledFiltered << " / " << v.called << "\n";
        out << "Te zbuluara sakte (PASS+Mixed):       " << v.tpFiltered << " (SNP " << v.tpSnp << ", indel " << v.tpIndel << ")\n";
        out << "Precision / recall / F1 (PASS+Mixed): " << fixed(v.precisionFiltered, 4) << " / " << fixed(v.recallFiltered, 4)
            << " / " << fixed(v.f1Filtered, 4) << "\n";
        out << "Precision / recall / F1 (te gjitha):  " << fixed(v.precisionAll, 4) << " / " << fixed(v.recallAll, 4) << " / "
            << fixed(v.f1All, 4) << "\n";
        if (v.truthHet > 0) out << "SNP heterozigote te gjetura:          " << v.tpHet << " / " << v.truthHet << "\n";
    }
    out << "Koha e vleresimit:                    " << fixed(r.seconds, 3) << " s\n";
    return out.str();
}

void writeEvaluationJson(std::ostream& out, const EvaluationResult& r) {
    JsonWriter json(out);
    json.beginObject();
    json.field("truth_length", r.truthLength).field("assembly_length", r.assemblyLength);
    json.field("contigs", r.contigs).field("longest", r.longest).field("n50", r.n50).field("ng50", r.ng50);
    json.field("genome_fraction", r.genomeFraction).field("truth_covered", r.truthCovered);
    json.field("identity", r.identity).field("aligned_columns", r.alignedColumns).field("matches", r.matches);
    json.field("mismatches", r.mismatches).field("insertions", r.insertions).field("deletions", r.deletions);
    json.field("edit_distance", r.editDistance).field("edit_distance_estimate", r.editDistanceEstimate);
    json.field("accuracy", r.accuracy);
    json.field("misassemblies", r.misassemblies).field("relocations", r.relocations);
    json.field("inversions", r.inversions).field("translocations", r.translocations);
    json.field("unaligned_contigs", r.unalignedContigs).field("unaligned_bases", r.unalignedBases);
    if (r.hasVariants) {
        const VariantMetrics& v = r.variants;
        json.key("variants").beginObject();
        json.field("truth", v.truth).field("truth_het", v.truthHet).field("truth_snp", v.truthSnp);
        json.field("truth_indel", v.truthIndel).field("called", v.called).field("called_filtered", v.calledFiltered);
        json.field("tp_all", v.tpAll).field("tp_filtered", v.tpFiltered).field("tp_het", v.tpHet);
        json.field("tp_snp", v.tpSnp).field("tp_indel", v.tpIndel);
        json.field("precision_all", v.precisionAll).field("recall_all", v.recallAll).field("f1_all", v.f1All);
        json.field("precision", v.precisionFiltered).field("recall", v.recallFiltered).field("f1", v.f1Filtered);
        json.endObject();
    }
    json.field("seconds", r.seconds);
    json.endObject();
}
