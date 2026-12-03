#include "assembler.h"

#include "dna_utils.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <sstream>

namespace {

void addStage(AssemblyStats& stats, const std::string& name, Timer& timer) {
    StageTime stage;
    stage.name = name;
    stage.seconds = timer.seconds();
    stage.memoryAfter = currentMemoryBytes();
    stats.stages.push_back(stage);
    timer.reset();
}

std::string orientedRead(const std::string& seq, std::uint32_t node) {
    return (node & 1u) ? reverseComplement(seq) : seq;
}

std::string fixed(double value, int digits) {
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), "%.*f", digits, value);
    return buffer;
}

std::string percent(std::size_t part, std::size_t whole) {
    if (whole == 0) return "0.00%";
    return fixed(100.0 * static_cast<double>(part) / static_cast<double>(whole), 2) + "%";
}

}  // namespace

std::size_t computeN50(std::vector<std::size_t> lengths, std::size_t genomeSize) {
    std::sort(lengths.begin(), lengths.end(), std::greater<std::size_t>());
    std::size_t total = genomeSize;
    if (total == 0)
        for (std::size_t length : lengths) total += length;
    std::size_t cumulative = 0;
    for (std::size_t length : lengths) {
        cumulative += length;
        if (2 * cumulative >= total) return length;
    }
    return 0;
}

bool assemble(const std::vector<Read>& reads, const std::vector<Read>* reference, const AssemblyParams& params,
              bool keepOverlaps, AssemblyResult& result, std::string& error) {
    Timer total;
    Timer stage;
    result = AssemblyResult();
    AssemblyStats& st = result.stats;
    const int threads = resolveThreadCount(params.threads);
    OverlapParams overlapParams = params.overlap;
    overlapParams.threads = threads;

    // 0) Vlerësimi i normës së gabimit nga cilësitë dhe zgjedhja e parametrave.
    {
        double probabilitySum = 0.0;
        std::size_t qualityBases = 0;
        double errorOfPhred[94];
        for (int q = 0; q < 94; ++q) errorOfPhred[q] = std::pow(10.0, -q / 10.0);
        const std::size_t step = std::max<std::size_t>(1, reads.size() / 50000);
        for (std::size_t i = 0; i < reads.size(); i += step) {
            const Read& read = reads[i];
            if (read.qual.size() != read.seq.size()) continue;
            for (char q : read.qual) probabilitySum += errorOfPhred[std::min(93, static_cast<int>(static_cast<unsigned char>(q)))];
            qualityBases += read.qual.size();
        }
        if (qualityBases > 0) {
            const double e = probabilitySum / static_cast<double>(qualityBases);
            st.estimatedErrorRate = e;
            if (params.autoParams) {
                if (!params.userErrorRate)
                    overlapParams.maxErrorRate = std::max(0.10, std::min(0.30, 2.0 * e + 3.5 * std::sqrt(2.0 * e / 100.0)));
                if (!params.userK && !params.userW) {
                    if (e < 0.02) {
                        overlapParams.k = 15;
                        overlapParams.w = 5;
                    } else if (e < 0.04) {
                        overlapParams.k = 13;
                        overlapParams.w = 5;
                    } else {
                        overlapParams.k = 11;
                        overlapParams.w = 2;
                    }
                }
                st.autoApplied = true;
            }
        }
    }
    result.overlapParams = overlapParams;
    if (overlapParams.k < 1 || overlapParams.k > 31) {
        error = "k duhet te jete mes 1 dhe 31.";
        return false;
    }

    // 1) Filtrimi sipas gjatësisë dhe dublikatat (edhe si reverse-complement).
    st.readsInput = reads.size();
    const int minLength = params.minReadLength > 0
                              ? params.minReadLength
                              : std::max(overlapParams.k + overlapParams.w, std::min(overlapParams.minOverlap, 50));
    std::vector<std::uint32_t> kept;
    for (std::uint32_t i = 0; i < reads.size(); ++i) {
        st.inputBases += reads[i].seq.size();
        if (!reads[i].qual.empty()) st.hasQualities = true;
        if (static_cast<int>(reads[i].seq.size()) < minLength)
            ++st.readsTooShort;
        else
            kept.push_back(i);
    }
    st.meanReadLength = reads.empty() ? 0.0 : static_cast<double>(st.inputBases) / static_cast<double>(reads.size());
    if (kept.empty()) {
        error = "Asnje read nuk e kalon gjatesine minimale (" + std::to_string(minLength) + ").";
        return false;
    }
    std::vector<char> isDuplicate(reads.size(), 0);
    if (params.removeDuplicates) {
        std::vector<std::pair<std::uint64_t, std::uint32_t>> keys(kept.size());
        parallelFor(kept.size(), threads, [&](std::size_t idx, int) {
            const std::string& s = reads[kept[idx]].seq;
            const std::string rc = reverseComplement(s);
            const std::uint64_t forwardHash = hashBytes(s.data(), s.size());
            const std::uint64_t reverseHash = hashBytes(rc.data(), rc.size());
            keys[idx] = std::make_pair(std::min(forwardHash, reverseHash), kept[idx]);
        });
        std::sort(keys.begin(), keys.end());
        for (std::size_t a = 0; a < keys.size();) {
            std::size_t b = a + 1;
            while (b < keys.size() && keys[b].first == keys[a].first) ++b;
            for (std::size_t x = a + 1; x < b; ++x) {
                const std::string& candidate = reads[keys[x].second].seq;
                for (std::size_t y = a; y < x; ++y) {
                    if (isDuplicate[keys[y].second]) continue;
                    const std::string& original = reads[keys[y].second].seq;
                    if (candidate.size() == original.size() &&
                        (candidate == original || candidate == reverseComplement(original))) {
                        isDuplicate[keys[x].second] = 1;
                        ++st.duplicates;
                        break;
                    }
                }
            }
            a = b;
        }
    }
    for (std::uint32_t i : kept)
        if (!isDuplicate[i]) result.uniqueIds.push_back(i);
    st.readsUnique = result.uniqueIds.size();
    std::vector<const std::string*> unique;
    std::vector<std::uint32_t> lengths;
    unique.reserve(result.uniqueIds.size());
    for (std::uint32_t id : result.uniqueIds) {
        unique.push_back(&reads[id].seq);
        lengths.push_back(static_cast<std::uint32_t>(reads[id].seq.size()));
    }
    addStage(st, "filtrim_dublikata", stage);

    // 2) Indeksi + kandidatët + mbivendosjet (paralelisht).
    std::vector<OverlapRecord> records;
    findOverlaps(unique, overlapParams, records, st.overlap);
    double lengthSum = 0.0;
    double identitySum = 0.0;
    for (const OverlapRecord& rec : records) {
        lengthSum += rec.length();
        identitySum += rec.identity();
    }
    if (!records.empty()) {
        st.meanOverlapLength = lengthSum / static_cast<double>(records.size());
        st.meanOverlapIdentity = identitySum / static_cast<double>(records.size());
    }
    addStage(st, "indeksim_mbivendosje", stage);

    // 3) Përmbajtjet dhe grafi. Kontejnerët më të gjatë përpunohen të parët; një read
    //    hiqet vetëm nëse kontejneri i tij nuk është hequr (s'ka cikle "A në B, B në A").
    std::vector<bool> active(unique.size(), true);
    {
        struct Containment {
            std::uint32_t inner;
            std::uint32_t outer;
        };
        std::vector<Containment> containments;
        for (const OverlapRecord& rec : records) {
            if (rec.kind == OverlapKind::AInB || rec.fuzzy == 1)
                containments.push_back(Containment{rec.a, rec.b});
            else if (rec.kind == OverlapKind::BInA || rec.fuzzy == 2)
                containments.push_back(Containment{rec.b, rec.a});
        }
        std::sort(containments.begin(), containments.end(), [&](const Containment& x, const Containment& y) {
            if (lengths[x.outer] != lengths[y.outer]) return lengths[x.outer] > lengths[y.outer];
            if (x.outer != y.outer) return x.outer < y.outer;
            return x.inner < y.inner;
        });
        for (const Containment& c : containments) {
            if (!active[c.inner] || !active[c.outer]) continue;
            active[c.inner] = false;
            ++st.contained;
        }
    }
    st.readsInGraph = unique.size() - st.contained;
    OverlapGraph& graph = result.graph;
    graph.build(lengths, records, active);
    const int fuzz = params.transitiveFuzz > 0
                         ? params.transitiveFuzz
                         : std::max(10, static_cast<int>(std::ceil(overlapParams.maxErrorRate * st.meanReadLength)));
    graph.transitiveReduction(fuzz);
    if (graph.popBubbles() > 0) graph.transitiveReduction(fuzz);
    graph.dropWeakEdges(params.weakEdgeRatio);
    graph.removeTips(params.maxTipReads);
    st.graph = graph.stats();
    st.graphMemoryBytes = graph.memoryBytes();
    addStage(st, "graf", stage);

    // 4) Layout dhe contigs draft.
    std::vector<std::vector<PathStep>> paths = params.layout == LayoutMode::Greedy
                                                   ? OverlapGraph::greedyPaths(lengths, records, active)
                                                   : graph.unitigPaths();
    struct Draft {
        std::string seq;
        std::size_t reads;
        double overlapLength;
        double overlapErrors;
        std::size_t edges;
    };
    std::vector<Draft> drafts;
    const bool singleRead = st.readsInGraph <= 1;
    for (const std::vector<PathStep>& path : paths) {
        if (path.empty()) continue;
        if (static_cast<int>(path.size()) < params.minContigReads && !singleRead) {
            ++st.droppedContigs;
            continue;
        }
        Draft draft;
        draft.reads = path.size();
        draft.overlapLength = 0.0;
        draft.overlapErrors = 0.0;
        draft.edges = 0;
        draft.seq = orientedRead(*unique[path[0].node >> 1], path[0].node);
        for (std::size_t s = 1; s < path.size(); ++s) {
            const std::string next = orientedRead(*unique[path[s].node >> 1], path[s].node);
            if (static_cast<std::size_t>(path[s].dstEnd) < next.size())
                draft.seq.append(next, static_cast<std::size_t>(path[s].dstEnd), std::string::npos);
            draft.overlapLength += path[s].length;
            draft.overlapErrors += path[s].errors;
            ++draft.edges;
        }
        if (static_cast<int>(draft.seq.size()) < params.minContigLength) {
            ++st.droppedContigs;
            continue;
        }
        drafts.push_back(std::move(draft));
    }
    std::stable_sort(drafts.begin(), drafts.end(), [](const Draft& a, const Draft& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
        return a.seq < b.seq;
    });
    double layoutLength = 0.0;
    double layoutIdentity = 0.0;
    for (Draft& draft : drafts) {
        st.readsInLayout += draft.reads;
        st.layoutEdges += draft.edges;
        layoutLength += draft.overlapLength;
        if (draft.overlapLength > 0) layoutIdentity += draft.overlapLength - draft.overlapErrors;
        result.contigNames.push_back("contig_" + std::to_string(result.contigs.size() + 1));
        result.contigReads.push_back(draft.reads);
        result.contigs.push_back(std::move(draft.seq));
    }
    if (st.layoutEdges > 0) {
        st.meanLayoutOverlapLength = layoutLength / static_cast<double>(st.layoutEdges);
        st.meanLayoutOverlapIdentity = layoutLength > 0 ? layoutIdentity / layoutLength : 0.0;
    }
    if (keepOverlaps) result.overlaps = records;
    std::vector<OverlapRecord>().swap(records);
    addStage(st, "layout", stage);
    if (result.contigs.empty()) {
        error = "Nuk u ndertua asnje contig me >= " + std::to_string(params.minContigReads) +
                " reads (reads nuk mbivendosen; provo --min-contig-reads 1, min_overlap me te vogel ose error_rate me te madh).";
        return false;
    }

    // 5) Polimi me konsensus (të gjitha reads e filtruara; dublikatat vetëm për metrikë).
    std::vector<const Read*> polishReads;
    std::vector<char> useForConsensus;
    for (std::uint32_t i : kept) {
        polishReads.push_back(&reads[i]);
        useForConsensus.push_back(isDuplicate[i] ? 0 : 1);
    }
    ConsensusParams consensus = params.consensus;
    consensus.threads = threads;
    consensus.mapper.maxErrorRate = std::max(consensus.mapper.maxErrorRate, overlapParams.maxErrorRate * 1.5);
    polishContigs(result.contigs, polishReads, useForConsensus, consensus, result.polish);
    for (const PolishRound& round : result.polish.rounds)
        st.corrections += round.substitutions + round.insertions + round.deletions;
    st.mixedSites = result.polish.mixedSites.size();
    st.readsMapped = result.polish.readsMappedFinal;
    st.readsIncorporated = result.polish.readsIncorporated;
    addStage(st, "konsensus", stage);

    // 6) Variantet ndaj reference-s.
    if (reference != nullptr && !reference->empty()) {
        VariantParams variantParams = params.variants;
        variantParams.threads = threads;
        callVariants(*reference, result.contigs, result.contigNames, &result.polish, variantParams, result.variants);
        result.hasVariants = true;
        addStage(st, "variante", stage);
    }

    std::vector<std::size_t> contigLengths;
    for (const std::string& contig : result.contigs) {
        contigLengths.push_back(contig.size());
        st.totalLength += contig.size();
        st.longestContig = std::max(st.longestContig, contig.size());
    }
    st.contigs = result.contigs.size();
    st.n50 = computeN50(contigLengths);
    st.totalSeconds = total.seconds();
    st.peakMemory = peakMemoryBytes();
    return true;
}

std::string formatReport(const AssemblyResult& result, const AssemblyParams& params, const std::string& input) {
    const AssemblyStats& st = result.stats;
    const OverlapStats& ov = st.overlap;
    std::ostringstream out;
    out << "=== Raporti i rindertimit te ADN-se ===\n";
    out << "Input: " << input << "\n";
    const OverlapParams& op = result.overlapParams;
    out << "Parametrat: k=" << op.k << " w=" << op.w << " min_overlap=" << op.minOverlap
        << " error_rate=" << fixed(op.maxErrorRate, 3)
        << " layout=" << (params.layout == LayoutMode::Greedy ? "greedy" : "unitig")
        << " polim=" << params.consensus.rounds << " cilesi=" << (params.consensus.useQualities && st.hasQualities ? "po" : "jo")
        << " metoda=" << (op.naive ? "naive (te gjitha ciftet)" : "indeks minimizer") << "\n";
    if (st.estimatedErrorRate >= 0.0)
        out << "Norma e gabimit e vleresuar nga cilesite: " << fixed(100.0 * st.estimatedErrorRate, 2) << "%"
            << (st.autoApplied ? " (k, w, error_rate u zgjodhen automatikisht kur nuk u dhane)" : "") << "\n";
    out << "\n";

    out << "-- Reads --\n";
    out << "Reads te lexuara:                  " << st.readsInput << " (" << st.inputBases << " baza, mesatarisht "
        << fixed(st.meanReadLength, 1) << ")\n";
    out << "Reads shume te shkurtra:           " << st.readsTooShort << "\n";
    out << "Dublikata te hequra:               " << st.duplicates << "\n";
    out << "Reads unike:                       " << st.readsUnique << "\n";
    out << "Reads te permbajtura ne te tjera:  " << st.contained << "\n";
    out << "Reads ne graf / ne layout:         " << st.readsInGraph << " / " << st.readsInLayout << "\n";
    out << "Reads te hartezuara ne rezultat:   " << st.readsMapped << " (" << percent(st.readsMapped, st.readsInput) << ")\n";
    out << "Reads te perfshira (>=50% e read): " << st.readsIncorporated << " ("
        << percent(st.readsIncorporated, st.readsInput) << ")\n\n";

    out << "-- Mbivendosjet --\n";
    out << "Krahasime kandidate (DP):          " << ov.candidatePairs << " nga " << ov.allPairs
        << " cifte te mundshme (" << percent(static_cast<std::size_t>(ov.candidatePairs), static_cast<std::size_t>(ov.allPairs)) << ")\n";
    out << "Qeliza DP:                         " << ov.dpCells << "\n";
    out << "Mbivendosje te gjetura:            " << ov.accepted << " (fundore " << ov.dovetails << ", permbajtje "
        << ov.containments << ")\n";
    out << "Gjatesia / cilesia mesatare:       " << fixed(st.meanOverlapLength, 1) << " baza / identitet "
        << fixed(100.0 * st.meanOverlapIdentity, 2) << "%\n";
    out << "Mbivendosje ne layout:             " << st.layoutEdges << " (gjatesia mesatare "
        << fixed(st.meanLayoutOverlapLength, 1) << ", identitet " << fixed(100.0 * st.meanLayoutOverlapIdentity, 2) << "%)\n";
    if (!op.naive)
        out << "Indeksi:                           " << ov.indexMinimizers << " minimizer, " << ov.indexDistinct
            << " te ndryshem, prag perseritjesh " << ov.indexMaxOccurrences << " (" << ov.indexFilteredMinimizers
            << " te filtruar), " << formatBytes(ov.indexMemoryBytes) << "\n";
    out << "\n-- Grafi --\n";
    out << "Nyje (read x orientim) / brinje:   " << st.graph.nodes << " / " << st.graph.initialEdges << " ne fillim, "
        << st.graph.edges << " pas thjeshtimit\n";
    out << "Reduktim tranzitiv / te dobeta:    " << st.graph.transitiveRemoved << " / " << st.graph.weakRemoved
        << " brinje te hequra (cift)\n";
    out << "Reads ne maja / flluska te hequra: " << st.graph.tipReadsRemoved << " / " << st.graph.bubbleReadsRemoved << "\n";
    out << "Nyje me degezim (perseritje):      " << st.graph.branchNodes << "\n\n";

    out << "-- Rezultati --\n";
    out << "Contigs:                           " << st.contigs << " (te hedhur " << st.droppedContigs << ")\n";
    out << "Gjatesia totale / me e gjata / N50: " << st.totalLength << " / " << st.longestContig << " / " << st.n50 << "\n";
    out << "Korrigjime nga konsensusi:         " << st.corrections;
    for (std::size_t r = 0; r < result.polish.rounds.size(); ++r) {
        const PolishRound& round = result.polish.rounds[r];
        out << (r == 0 ? " (" : ", ") << "raundi " << r + 1 << ": " << round.substitutions << " zev., "
            << round.insertions << " ins., " << round.deletions << " fshir.";
        if (r + 1 == result.polish.rounds.size()) out << ")";
    }
    out << "\n";
    out << "Mbulimi mesatar / baza me mbulim<3: " << fixed(result.polish.meanDepth, 2) << " / "
        << result.polish.lowCoverageBases << "\n";
    out << "Identiteti mesatar read-contig:    " << fixed(100.0 * result.polish.meanReadIdentity, 2) << "%\n";
    out << "Vende te perziera (2 alele):       " << st.mixedSites << "\n";
    if (result.hasVariants) {
        const VariantReport& vr = result.variants;
        out << "\n-- Variantet ndaj reference-s --\n";
        out << "Reference e mbuluar:               " << vr.referenceCovered << " / " << vr.referenceLength << " ("
            << percent(vr.referenceCovered, vr.referenceLength) << ")\n";
        out << "Identiteti contig-reference:       "
            << fixed(vr.alignedColumns > 0 ? 100.0 * static_cast<double>(vr.alignedMatches) / static_cast<double>(vr.alignedColumns) : 0.0, 3)
            << "%\n";
        out << "Variante:                          " << vr.variants.size() << " (SNP " << vr.snpCount << ", INS "
            << vr.insertionCount << ", DEL " << vr.deletionCount << "), PASS " << vr.passCount << "\n";
    }
    out << "\n-- Koha dhe memoria --\n";
    for (const StageTime& stage : st.stages)
        out << "  " << stage.name << ": " << fixed(stage.seconds, 3) << " s (RSS " << formatBytes(stage.memoryAfter) << ")\n";
    out << "Koha totale:                       " << fixed(st.totalSeconds, 3) << " s\n";
    out << "Memoria maksimale (peak RSS):      " << formatBytes(st.peakMemory) << "\n";
    return out.str();
}

void writeStatsJson(std::ostream& out, const AssemblyResult& result, const AssemblyParams& params,
                    const std::string& input) {
    const AssemblyStats& st = result.stats;
    const OverlapStats& ov = st.overlap;
    JsonWriter json(out);
    json.beginObject();
    json.field("input", input);
    json.key("parameters").beginObject();
    const OverlapParams& op = result.overlapParams;
    json.field("k", op.k).field("w", op.w);
    json.field("min_overlap", op.minOverlap).field("error_rate", op.maxErrorRate);
    json.field("min_shared_minimizers", op.minSharedMinimizers);
    json.field("layout", params.layout == LayoutMode::Greedy ? "greedy" : "unitig");
    json.field("naive", op.naive);
    json.field("auto_params", st.autoApplied);
    json.field("estimated_error_rate", st.estimatedErrorRate);
    json.field("polish_rounds", params.consensus.rounds);
    json.field("use_qualities", params.consensus.useQualities);
    json.field("threads", resolveThreadCount(params.threads));
    json.endObject();
    json.key("reads").beginObject();
    json.field("input", st.readsInput).field("bases", st.inputBases).field("mean_length", st.meanReadLength);
    json.field("too_short", st.readsTooShort).field("duplicates", st.duplicates).field("unique", st.readsUnique);
    json.field("contained", st.contained).field("in_graph", st.readsInGraph).field("in_layout", st.readsInLayout);
    json.field("mapped", st.readsMapped).field("incorporated", st.readsIncorporated);
    json.field("incorporated_fraction",
               st.readsInput > 0 ? static_cast<double>(st.readsIncorporated) / static_cast<double>(st.readsInput) : 0.0);
    json.field("has_qualities", st.hasQualities);
    json.endObject();
    json.key("overlaps").beginObject();
    json.field("candidate_comparisons", ov.candidatePairs).field("all_pairs", ov.allPairs);
    json.field("seed_hits", ov.seedHits).field("dp_cells", ov.dpCells);
    json.field("found", ov.accepted).field("dovetails", ov.dovetails).field("containments", ov.containments);
    json.field("rejected_candidates", ov.rejected);
    json.field("mean_length", st.meanOverlapLength).field("mean_identity", st.meanOverlapIdentity);
    json.field("layout_edges", st.layoutEdges).field("layout_mean_length", st.meanLayoutOverlapLength);
    json.field("layout_mean_identity", st.meanLayoutOverlapIdentity);
    json.field("index_minimizers", ov.indexMinimizers).field("index_distinct", ov.indexDistinct);
    json.field("index_max_occurrences", ov.indexMaxOccurrences).field("index_filtered", ov.indexFilteredMinimizers);
    json.field("index_memory_bytes", ov.indexMemoryBytes);
    json.field("index_seconds", ov.indexSeconds).field("overlap_seconds", ov.overlapSeconds);
    json.endObject();
    json.key("graph").beginObject();
    json.field("nodes", st.graph.nodes).field("initial_edges", st.graph.initialEdges).field("edges", st.graph.edges);
    json.field("transitive_removed", st.graph.transitiveRemoved).field("weak_removed", st.graph.weakRemoved);
    json.field("tip_reads_removed", st.graph.tipReadsRemoved).field("bubble_reads_removed", st.graph.bubbleReadsRemoved);
    json.field("branch_nodes", st.graph.branchNodes);
    json.field("memory_bytes", st.graphMemoryBytes);
    json.endObject();
    json.key("assembly").beginObject();
    json.field("contigs", st.contigs).field("dropped_contigs", st.droppedContigs);
    json.field("total_length", st.totalLength).field("longest", st.longestContig).field("n50", st.n50);
    json.field("corrections", st.corrections).field("mixed_sites", st.mixedSites);
    json.field("mean_depth", result.polish.meanDepth).field("low_coverage_bases", result.polish.lowCoverageBases);
    json.field("mean_read_identity", result.polish.meanReadIdentity);
    json.key("polish_rounds").beginArray();
    for (const PolishRound& round : result.polish.rounds) {
        json.beginObject();
        json.field("reads_mapped", round.readsMapped).field("substitutions", round.substitutions);
        json.field("insertions", round.insertions).field("deletions", round.deletions).field("seconds", round.seconds);
        json.endObject();
    }
    json.endArray();
    json.endObject();
    if (result.hasVariants) {
        const VariantReport& vr = result.variants;
        json.key("variants").beginObject();
        json.field("total", vr.variants.size()).field("pass", vr.passCount);
        json.field("snp", vr.snpCount).field("insertions", vr.insertionCount).field("deletions", vr.deletionCount);
        json.field("reference_length", vr.referenceLength).field("reference_covered", vr.referenceCovered);
        json.field("aligned_columns", vr.alignedColumns).field("aligned_matches", vr.alignedMatches);
        json.endObject();
    }
    json.key("time").beginObject();
    for (const StageTime& stage : st.stages) json.field(stage.name + "_seconds", stage.seconds);
    json.field("total_seconds", st.totalSeconds);
    json.endObject();
    json.key("memory").beginObject();
    json.field("peak_rss_bytes", st.peakMemory);
    json.field("index_bytes", ov.indexMemoryBytes).field("graph_bytes", st.graphMemoryBytes);
    json.field("mapper_index_bytes", result.polish.mapperMemoryBytes);
    json.endObject();
    json.endObject();
}

std::string formatGfa(const AssemblyResult& result, const std::vector<Read>& reads) {
    std::ostringstream out;
    out << "H\tVN:Z:1.0\n";
    const OverlapGraph& graph = result.graph;
    for (std::uint32_t r = 0; r < result.uniqueIds.size(); ++r) {
        if (!graph.nodeAlive(2 * r)) continue;
        out << "S\t" << reads[result.uniqueIds[r]].name << "\t*\tLN:i:" << reads[result.uniqueIds[r]].seq.size() << '\n';
    }
    for (std::uint32_t v = 0; v < graph.nodeCount(); ++v) {
        if (!graph.nodeAlive(v)) continue;
        for (const GraphEdge& e : graph.edgesOf(v)) {
            if (e.removed || (v >> 1) >= (e.to >> 1)) continue;   // çdo çift brinjësh vetëm një herë
            out << "L\t" << reads[result.uniqueIds[v >> 1]].name << '\t' << ((v & 1u) ? '-' : '+') << '\t'
                << reads[result.uniqueIds[e.to >> 1]].name << '\t' << ((e.to & 1u) ? '-' : '+') << '\t' << e.length
                << "M\tNM:i:" << e.errors << '\n';
        }
    }
    return out.str();
}

std::string formatMixedSites(const AssemblyResult& result) {
    std::ostringstream out;
    out << "#contig\tpos\tbase\talt\tdepth\tsupport\talt_count\talt_fraction\n";
    for (const MixedSite& site : result.polish.mixedSites) {
        out << result.contigNames[site.contig] << '\t' << site.pos + 1 << '\t' << site.base << '\t' << site.alt << '\t'
            << site.depth << '\t' << site.support << '\t' << site.altCount << '\t'
            << fixed(site.depth > 0 ? static_cast<double>(site.altCount) / site.depth : 0.0, 3) << '\n';
    }
    return out.str();
}
