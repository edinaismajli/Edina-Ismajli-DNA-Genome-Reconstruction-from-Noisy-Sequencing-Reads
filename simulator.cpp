#include "simulator.h"

#include "dna_utils.h"
#include "output.h"
#include "stats.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <set>
#include <sstream>

#if defined(_WIN32)
#include <direct.h>
#else
#include <sys/stat.h>
#include <sys/types.h>
#endif

namespace {

char randomBase(Rng& rng, double gc) {
    const double u = rng.uniform();
    if (u < gc / 2) return 'G';
    if (u < gc) return 'C';
    if (u < gc + (1 - gc) / 2) return 'A';
    return 'T';
}

char otherBase(Rng& rng, char base) {
    static const char bases[] = "ACGT";
    for (;;) {
        const char c = bases[rng.below(4)];
        if (c != base) return c;
    }
}

int clampInt(double value, int lo, int hi) {
    const long rounded = std::lround(value);
    return static_cast<int>(std::max<long>(lo, std::min<long>(hi, rounded)));
}

bool selectReference(const SimulationParams& params, Read& reference, std::string& source, std::string& error) {
    std::vector<Read> sequences;
    LoadReport report;
    if (!loadSequences(params.referencePath, sequences, report)) {
        error = report.error;
        return false;
    }
    const std::string& mode = params.referenceSelect;
    if (mode == "all") {
        reference.name = "reference";
        for (const Read& r : sequences) reference.seq += r.seq;
        source = params.referencePath + " (" + std::to_string(sequences.size()) + " sekuenca te bashkuara)";
    } else if (mode == "first") {
        reference = sequences.front();
        source = params.referencePath + " (e para)";
    } else if (mode.compare(0, 6, "index:") == 0) {
        std::size_t index = 0;
        try {
            index = static_cast<std::size_t>(std::stoul(mode.substr(6)));
        } catch (...) {
            error = "Vlere e pavlefshme per --ref-select: " + mode;
            return false;
        }
        if (index >= sequences.size()) {
            error = "Indeksi i sekuences eshte jashte kufijve: " + mode;
            return false;
        }
        reference = sequences[index];
        source = params.referencePath + " (indeksi " + std::to_string(index) + ")";
    } else {
        std::size_t best = 0;
        for (std::size_t i = 1; i < sequences.size(); ++i)
            if (sequences[i].seq.size() > sequences[best].seq.size()) best = i;
        reference = sequences[best];
        source = params.referencePath + " (me e gjata, indeksi " + std::to_string(best) + ")";
    }
    reference.qual.clear();
    // 'N' në reference zëvendësohen me baza të rastësishme (simulimi kërkon ACGT).
    Rng rng(params.seed ^ 0x5EEDULL);
    for (char& c : reference.seq)
        if (baseCode(c) > 3) c = randomBase(rng, params.gcContent);
    if (reference.name.empty() || reference.name.compare(0, 4, "row_") == 0 || reference.name.compare(0, 5, "line_") == 0)
        reference.name = "reference";
    return true;
}

}  // namespace

bool makeDirectories(const std::string& path) {
    if (path.empty()) return true;
    std::string current;
    for (std::size_t i = 0; i <= path.size(); ++i) {
        if (i == path.size() || path[i] == '/' || path[i] == '\\') {
            if (!current.empty() && current != "." && current != ".." && !(current.size() == 2 && current[1] == ':')) {
#if defined(_WIN32)
                const int rc = _mkdir(current.c_str());
#else
                const int rc = mkdir(current.c_str(), 0755);
#endif
                if (rc != 0 && errno != EEXIST) return false;
            }
        }
        if (i < path.size()) current += path[i];
    }
    return true;
}

bool simulate(const SimulationParams& params, SimulationOutput& out, std::string& error) {
    out = SimulationOutput();
    Rng rng(params.seed);

    // 1) Reference: nga skedari ose e rastësishme, me kopje të përsëritura.
    if (!params.referencePath.empty()) {
        if (!selectReference(params, out.reference, out.referenceSource, error)) return false;
    } else {
        out.reference.name = "reference";
        out.reference.seq.resize(params.genomeLength);
        for (char& c : out.reference.seq) c = randomBase(rng, params.gcContent);
        out.referenceSource = "e rastesishme";
    }
    std::string& ref = out.reference.seq;
    const std::size_t G = ref.size();
    if (G < 200) {
        error = "Gjenomi reference eshte shume i shkurter (" + std::to_string(G) + " baza).";
        return false;
    }
    if (params.repeats > 0 && params.repeatLength > 0 && params.referencePath.empty()) {
        const std::size_t L = static_cast<std::size_t>(params.repeatLength);
        if (static_cast<std::size_t>(params.repeats) * (L + 200) > G) {
            error = "Perseritjet nuk nxenen ne gjenom (zvogelo --repeats ose --repeat-length).";
            return false;
        }
        std::string unit(L, 'A');
        for (char& c : unit) c = randomBase(rng, params.gcContent);
        // Pozicione pa mbivendosje: gjenomi ndahet në pjesë të barabarta, një kopje për pjesë.
        const std::size_t slot = G / static_cast<std::size_t>(params.repeats);
        for (int r = 0; r < params.repeats; ++r) {
            const std::size_t room = slot - L;
            const std::size_t start = static_cast<std::size_t>(r) * slot + (room > 0 ? rng.below(room) : 0);
            for (std::size_t i = 0; i < L; ++i) {
                char c = unit[i];
                if (rng.chance(params.repeatDivergence)) c = otherBase(rng, c);
                ref[start + i] = c;
            }
        }
        out.referenceSource += ", " + std::to_string(params.repeats) + " kopje x " + std::to_string(L) + " bp";
    }

    // 2) Mutacionet (pa mbivendosje, të normalizuara majtas) dhe dy haplotipet.
    const std::size_t snpCount = static_cast<std::size_t>(std::llround(params.snpRate * static_cast<double>(G)));
    const std::size_t indelCount = static_cast<std::size_t>(std::llround(params.indelRate * static_cast<double>(G)));
    std::vector<std::pair<std::size_t, int>> proposals;   // (pozicion, 0 = SNP, 1 = INS, 2 = DEL)
    {
        std::set<std::size_t> used;
        const std::size_t margin = 10;
        auto propose = [&](int kind) {
            for (int attempt = 0; attempt < 100; ++attempt) {
                const std::size_t pos = margin + rng.below(G - 2 * margin - static_cast<std::size_t>(params.maxIndel));
                if (used.insert(pos).second) {
                    proposals.emplace_back(pos, kind);
                    return;
                }
            }
        };
        for (std::size_t i = 0; i < snpCount; ++i) propose(0);
        for (std::size_t i = 0; i < indelCount; ++i) propose(rng.chance(0.5) ? 1 : 2);
    }
    std::sort(proposals.begin(), proposals.end());
    const std::int32_t spacing = 2 * std::max(1, params.maxIndel) + 10;
    std::int32_t lastEnd = -spacing;
    for (const auto& proposal : proposals) {
        Variant v;
        v.refIndex = 0;
        v.chrom = out.reference.name;
        v.pos = static_cast<std::int32_t>(proposal.first);
        const int length = 1 + static_cast<int>(rng.below(static_cast<std::uint64_t>(std::max(1, params.maxIndel))));
        if (proposal.second == 0) {
            v.type = VariantType::SNP;
            v.ref = std::string(1, ref[proposal.first]);
            v.alt = std::string(1, otherBase(rng, ref[proposal.first]));
            v.filter = rng.chance(params.hetFraction) ? "HET" : "HOM";
        } else if (proposal.second == 1) {
            v.type = VariantType::Insertion;
            for (int i = 0; i < length; ++i) v.alt += randomBase(rng, params.gcContent);
            v.filter = "HOM";
        } else {
            v.type = VariantType::Deletion;
            v.ref = ref.substr(proposal.first, static_cast<std::size_t>(length));
            v.filter = "HOM";
        }
        const std::int32_t originalStart = v.pos;
        leftNormalize(ref, v);
        const std::int32_t start = std::min(v.pos, originalStart);
        const std::int32_t end = v.pos + static_cast<std::int32_t>(v.ref.size()) + 1;
        if (start <= lastEnd + spacing) continue;
        lastEnd = std::max(end, originalStart + static_cast<std::int32_t>(v.ref.size()) + 1);
        out.truthVariants.push_back(v);
    }
    bool anyHet = false;
    std::string hap1;
    std::string hap2;
    hap1.reserve(G + G / 100);
    hap2.reserve(G + G / 100);
    std::size_t cursor = 0;
    for (const Variant& v : out.truthVariants) {
        const std::size_t pos = static_cast<std::size_t>(v.pos);
        hap1.append(ref, cursor, pos - cursor);
        hap2.append(ref, cursor, pos - cursor);
        cursor = pos;
        if (v.type == VariantType::SNP) {
            hap1 += v.alt;
            hap2 += v.filter == "HET" ? v.ref : v.alt;
            if (v.filter == "HET") anyHet = true;
            cursor = pos + 1;
        } else if (v.type == VariantType::Insertion) {
            hap1 += v.alt;
            hap2 += v.alt;
        } else {
            cursor = pos + v.ref.size();
        }
    }
    hap1.append(ref, cursor, std::string::npos);
    hap2.append(ref, cursor, std::string::npos);
    out.genome.name = "genome";
    out.genome.seq = hap1;
    if (anyHet) {
        out.genome2.name = "genome_hap2";
        out.genome2.seq = hap2;
    }

    // 3) Reads.
    const std::size_t H = hap1.size();   // SNP-të heterozigote nuk ndryshojnë gjatësinë
    const int maxLength = std::max(params.minReadLength,
                                   params.maxReadLength > 0 ? params.maxReadLength : 3 * params.readLength);
    std::vector<double> weights((H + static_cast<std::size_t>(params.coverageSegment) - 1) /
                                static_cast<std::size_t>(std::max(1, params.coverageSegment)) + 1);
    double maxWeight = 0.0;
    for (double& w : weights) {
        w = std::max(0.02, 1.0 + params.coverageVariation * (2.0 * rng.uniform() - 1.0));
        maxWeight = std::max(maxWeight, w);
    }
    std::size_t baseReads = params.readCount;
    if (baseReads == 0)
        baseReads = static_cast<std::size_t>(std::llround(params.coverage * static_cast<double>(H) / std::max(1, params.readLength)));
    const std::size_t targetTotal = params.readCount > 0 ? params.readCount : std::numeric_limits<std::size_t>::max();
    // Cilësi të kalibruara: çdo bazë merr Q nga dy shpërndarje (e mirë ~Q35, e dobët ~Q7)
    // dhe është gabim me probabilitet 10^(-Q/10). Pjesa e bazave të dobëta zgjidhet që
    // norma mesatare e gabimit të jetë errorRate.
    auto highQuality = [&](Rng& g) { return clampInt(35.0 + 3.0 * g.normal(), 20, 41); };
    auto lowQuality = [&](Rng& g) { return clampInt(7.0 + 2.0 * g.normal(), 2, 12); };
    double meanHigh = 0.0, meanLow = 0.0;
    {
        Rng calibration(params.seed ^ 0xCA11B7A7EULL);
        const int samples = 20000;
        for (int i = 0; i < samples; ++i) {
            meanHigh += std::pow(10.0, -highQuality(calibration) / 10.0);
            meanLow += std::pow(10.0, -lowQuality(calibration) / 10.0);
        }
        meanHigh /= samples;
        meanLow /= samples;
    }
    double lowFraction = 0.0;
    double errorScale = 1.0;
    if (params.errorRate <= meanHigh) {
        errorScale = meanHigh > 0 ? params.errorRate / meanHigh : 0.0;
    } else if (params.errorRate >= meanLow) {
        lowFraction = 1.0;
        errorScale = params.errorRate / meanLow;
    } else {
        lowFraction = (params.errorRate - meanHigh) / (meanLow - meanHigh);
    }
    const double indelHalf = params.errorIndelFraction / 2.0;
    std::size_t produced = 0;
    std::string fragment;
    char nameBuffer[64];
    for (std::size_t r = 0; r < baseReads && out.reads.size() < targetTotal; ++r) {
        int length = clampInt(params.readLength + params.readLengthSd * rng.normal(), params.minReadLength, maxLength);
        length = std::min<int>(length, static_cast<int>(H));
        std::size_t start = 0;
        for (int attempt = 0; attempt < 1000; ++attempt) {
            start = rng.below(H - static_cast<std::size_t>(length) + 1);
            const double w = weights[start / static_cast<std::size_t>(std::max(1, params.coverageSegment))];
            if (rng.uniform() * maxWeight <= w) break;
        }
        ReadTruth truth;
        truth.haplotype = (anyHet && rng.chance(0.5)) ? 2 : 1;
        truth.start = static_cast<std::int64_t>(start);
        truth.end = static_cast<std::int64_t>(start) + length;
        truth.reverse = rng.chance(params.rcFraction);
        const std::string& hap = truth.haplotype == 2 ? hap2 : hap1;
        fragment.assign(hap, start, static_cast<std::size_t>(length));
        if (truth.reverse) fragment = reverseComplement(fragment);
        Read read;
        read.seq.reserve(fragment.size() + 8);
        read.qual.reserve(fragment.size() + 8);
        for (char base : fragment) {
            const int q = rng.chance(lowFraction) ? lowQuality(rng) : highQuality(rng);
            const double pError = std::min(0.75, errorScale * std::pow(10.0, -q / 10.0));
            if (!rng.chance(pError)) {
                read.seq += base;
                read.qual += static_cast<char>(q);
                continue;
            }
            const double kind = rng.uniform();
            if (kind < indelHalf) {
                ++truth.deletions;   // baza humbet (fshirje në read)
            } else if (kind < 2 * indelHalf) {
                read.seq += randomBase(rng, 0.5);   // bazë e tepërt (inserim në read)
                read.qual += static_cast<char>(q);
                read.seq += base;
                read.qual += static_cast<char>(highQuality(rng));
                ++truth.insertions;
            } else {
                read.seq += otherBase(rng, base);
                read.qual += static_cast<char>(q);
                ++truth.substitutions;
            }
        }
        if (params.nRate > 0.0) {
            for (std::size_t i = 0; i < read.seq.size(); ++i) {
                if (rng.chance(params.nRate)) {
                    read.seq[i] = 'N';
                    read.qual[i] = 2;
                }
            }
        }
        out.errorBases += static_cast<std::size_t>(truth.substitutions + truth.insertions + truth.deletions);
        if (!params.qualities) read.qual.clear();
        ++produced;
        std::snprintf(nameBuffer, sizeof(nameBuffer), "read_%07zu", produced);
        read.name = nameBuffer;
        const std::int64_t originalIndex = static_cast<std::int64_t>(out.reads.size());
        out.reads.push_back(read);
        out.readTruth.push_back(truth);
        // Dublikata (p.sh. nga PCR): kopje identike e read-it.
        if (rng.chance(params.duplicateRate) && out.reads.size() < targetTotal) {
            Read copy = read;
            copy.name += "_dup";
            ReadTruth copyTruth = truth;
            copyTruth.duplicateOf = originalIndex;
            out.reads.push_back(copy);
            out.readTruth.push_back(copyTruth);
            ++out.duplicates;
        }
    }
    if (out.reads.empty()) {
        error = "Nuk u krijua asnje read.";
        return false;
    }
    return true;
}

bool writeSimulation(const std::string& directory, const SimulationParams& params, const SimulationOutput& out,
                     std::string& error) {
    if (!makeDirectories(directory)) {
        error = "Direktoria nuk u krijua: " + directory;
        return false;
    }
    const std::string base = directory.empty() ? std::string() : directory + "/";
    bool ok = writeFasta(base + "reference.fasta", std::vector<SequenceRecord>{{out.reference.name, out.reference.seq}});
    std::vector<SequenceRecord> genome{{out.genome.name, out.genome.seq}};
    ok = ok && writeFasta(base + "genome.fasta", genome);
    if (!out.genome2.seq.empty())
        ok = ok && writeFasta(base + "genome_hap2.fasta", std::vector<SequenceRecord>{{out.genome2.name, out.genome2.seq}});
    if (params.qualities) {
        ok = ok && writeFastq(base + "reads.fastq", out.reads);
    } else {
        std::vector<SequenceRecord> records;
        records.reserve(out.reads.size());
        for (const Read& r : out.reads) records.push_back(SequenceRecord{r.name, r.seq});
        ok = ok && writeFasta(base + "reads.fasta", records, 1000000);
    }
    std::vector<Read> referenceList{out.reference};
    ok = ok && writeTextFile(base + "variants_truth.tsv", formatVariantsTsv(out.truthVariants));
    ok = ok && writeTextFile(base + "variants_truth.vcf",
                             formatVariantsVcf(out.truthVariants, referenceList, "dna_assembler simulate"));
    {
        std::ostringstream truth;
        truth << "#read\thaplotype\tstart\tend\tstrand\tduplicate_of\tsubstitutions\tinsertions\tdeletions\n";
        for (std::size_t i = 0; i < out.reads.size(); ++i) {
            const ReadTruth& t = out.readTruth[i];
            truth << out.reads[i].name << '\t' << t.haplotype << '\t' << t.start << '\t' << t.end << '\t'
                  << (t.reverse ? '-' : '+') << '\t'
                  << (t.duplicateOf >= 0 ? out.reads[static_cast<std::size_t>(t.duplicateOf)].name : std::string("-"))
                  << '\t' << t.substitutions << '\t' << t.insertions << '\t' << t.deletions << '\n';
        }
        ok = ok && writeTextFile(base + "reads_truth.tsv", truth.str());
    }
    {
        std::ostringstream json;
        JsonWriter writer(json);
        std::size_t readBases = 0;
        for (const Read& r : out.reads) readBases += r.seq.size();
        std::size_t snp = 0, ins = 0, del = 0, het = 0;
        for (const Variant& v : out.truthVariants) {
            if (v.type == VariantType::SNP) ++snp;
            else if (v.type == VariantType::Insertion) ++ins;
            else ++del;
            if (v.filter == "HET") ++het;
        }
        writer.beginObject();
        writer.field("seed", static_cast<unsigned long long>(params.seed));
        writer.field("reference_source", out.referenceSource);
        writer.field("reference_length", out.reference.seq.size());
        writer.field("genome_length", out.genome.seq.size());
        writer.field("repeats", params.repeats).field("repeat_length", params.repeatLength);
        writer.field("repeat_divergence", params.repeatDivergence);
        writer.field("variants", out.truthVariants.size()).field("snp", snp).field("insertions", ins);
        writer.field("deletions", del).field("heterozygous", het);
        writer.field("reads", out.reads.size()).field("read_bases", readBases);
        writer.field("duplicates", out.duplicates);
        writer.field("coverage", static_cast<double>(readBases) / static_cast<double>(std::max<std::size_t>(1, out.genome.seq.size())));
        writer.field("read_length", params.readLength).field("read_length_sd", params.readLengthSd);
        writer.field("error_rate", params.errorRate).field("error_indel_fraction", params.errorIndelFraction);
        writer.field("error_bases", out.errorBases);
        writer.field("rc_fraction", params.rcFraction).field("duplicate_rate", params.duplicateRate);
        writer.field("coverage_variation", params.coverageVariation).field("n_rate", params.nRate);
        writer.field("qualities", params.qualities);
        writer.endObject();
        ok = ok && writeTextFile(base + "simulation.json", json.str());
    }
    if (!ok) error = "Gabim gjate shkrimit te skedareve ne " + directory;
    return ok;
}
