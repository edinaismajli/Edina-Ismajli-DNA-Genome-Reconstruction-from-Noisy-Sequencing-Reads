// Programi kryesor: rindërtimi i ADN-së nga reads me zhurmë.
//
//   dna_assembler assemble -i reads.fastq [-r reference.fasta] [-o output] [opsione]
//   dna_assembler simulate -o data/sim [opsione]
//   dna_assembler evaluate --truth genome.fasta --assembly output/contigs.fasta [...]
//   dna_assembler <reads> [min_overlap] [kmer] [error_rate] [output.fasta]   (mënyra e vjetër)

#include "assembler.h"
#include "dna_utils.h"
#include "evaluate.h"
#include "output.h"
#include "read_parser.h"
#include "simulator.h"
#include "stats.h"
#include "variants.h"

#include <algorithm>
#include <cstdlib>B
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

const char* kUsage =
    "Perdorimi:\n"
    "  dna_assembler assemble -i READS [-i READS2] [-r REFERENCE] [-o DIR] [opsione]\n"
    "  dna_assembler simulate -o DIR [opsione]\n"
    "  dna_assembler evaluate --truth GENOME --assembly CONTIGS [--reference REF\n"
    "                         --truth-variants TRUTH.tsv --variants CALLS.tsv] [--json FILE]\n"
    "  dna_assembler READS [min_overlap] [kmer] [error_rate] [output.fasta]   (menyra e vjeter)\n"
    "\n"
    "Formatet e hyrjes: FASTA, FASTQ (me cilesi), tekst (nje sekuence per rresht),\n"
    "TSV me kolonen 'sequence' (p.sh. human_data.txt nga Kaggle).\n"
    "\n"
    "Opsionet e assemble:\n"
    "  -k N                  gjatesia e k-mer-it (5..31, parazgjedhur 13)\n"
    "  -w N                  dritarja e minimizer-ave (1 = te gjithe k-mer-at, parazgjedhur 5)\n"
    "  --min-overlap N       mbivendosja minimale (parazgjedhur 30)\n"
    "  --error-rate X        norma maksimale e gabimit ne mbivendosje (parazgjedhur 0.15)\n"
    "  --no-auto             mos i zgjidh k, w, error_rate nga cilesite FASTQ\n"
    "  --min-shared N        minimizer-a te perbashket per kandidat (parazgjedhur 2)\n"
    "  --max-occ N           prag per k-mer-at e perseritur (0 = automatik)\n"
    "  --naive               krahaso te gjitha ciftet (baze O(n^2), per krahasim)\n"
    "  --layout unitig|greedy  algoritmi i rindertimit (parazgjedhur unitig)\n"
    "  --polish-rounds N     raunde konsensusi (parazgjedhur 2)\n"
    "  --no-qualities        mos perdor cilesite FASTQ ne konsensus\n"
    "  --min-read-length N   reads me te shkurtra hidhen (0 = automatik)\n"
    "  --min-contig-reads N  (parazgjedhur 2)   --min-contig-length N (parazgjedhur 0)\n"
    "  --max-tips N          (parazgjedhur 2)   --weak-edge-ratio X  (parazgjedhur 0.7, 0 = jo)\n"
    "  --keep-duplicates     mos i hiq reads e dyfishta\n"
    "  --min-depth N         mbulimi minimal per variant PASS (parazgjedhur 3)\n"
    "  --pass-fraction X     pjesa e reads per PASS (parazgjedhur 0.7)\n"
    "  --threads N           (0 = te gjitha berthamat)\n"
    "  --gfa                 shkruaj grafin (graph.gfa)\n"
    "  --overlaps            shkruaj mbivendosjet (overlaps.tsv)\n"
    "  --quiet               mos e shtyp raportin\n"
    "\n"
    "Opsionet e simulate:\n"
    "  --seed N  --genome-length N  --reference FILE  --ref-select longest|first|all|index:N\n"
    "  --gc X  --repeats N  --repeat-length N  --repeat-divergence X\n"
    "  --snp-rate X  --indel-rate X  --max-indel N  --het-fraction X\n"
    "  --coverage X | --reads N  --read-length N  --read-length-sd N  --min-read-length N\n"
    "  --max-read-length N  --error-rate X  --error-indel-fraction X  --rc-fraction X\n"
    "  --duplicate-rate X  --coverage-variation X  --coverage-segment N  --n-rate X  --no-qualities\n";

class Args {
public:
    Args(int argc, char** argv, int first) {
        for (int i = first; i < argc; ++i) items_.emplace_back(argv[i]);
    }
    bool done() const { return position_ >= items_.size(); }
    std::string next() { return items_[position_++]; }
    std::string value(const std::string& option) {
        if (done()) throw std::runtime_error("Mungon vlera per " + option);
        return next();
    }
    int intValue(const std::string& option) {
        const std::string text = value(option);
        try {
            std::size_t used = 0;
            const long v = std::stol(text, &used);
            if (used != text.size()) throw std::invalid_argument(text);
            return static_cast<int>(v);
        } catch (...) {
            throw std::runtime_error("Vlere jo e plote per " + option + ": " + text);
        }
    }
    double doubleValue(const std::string& option) {
        const std::string text = value(option);
        try {
            std::size_t used = 0;
            const double v = std::stod(text, &used);
            if (used != text.size()) throw std::invalid_argument(text);
            return v;
        } catch (...) {
            throw std::runtime_error("Vlere jo numerike per " + option + ": " + text);
        }
    }
private:
    std::vector<std::string> items_;
    std::size_t position_ = 0;
};

void requireRange(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

bool loadAll(const std::vector<std::string>& paths, std::vector<Read>& reads, std::string& error, bool& hasQualities) {
    hasQualities = false;
    for (const std::string& path : paths) {
        LoadReport report;
        std::vector<Read> part;
        if (!loadSequences(path, part, report)) {
            error = report.error;
            return false;
        }
        if (report.badQualities > 0)
            std::cerr << "Kujdes: " << report.badQualities << " rekorde FASTQ me cilesi te gabuar u hodhen (" << path << ").\n";
        if (report.emptyRecords > 0)
            std::cerr << "Kujdes: " << report.emptyRecords << " rekorde bosh u hodhen (" << path << ").\n";
        if (report.hasQualities) hasQualities = true;
        reads.insert(reads.end(), std::make_move_iterator(part.begin()), std::make_move_iterator(part.end()));
    }
    return true;
}

std::string joinPath(const std::string& directory, const std::string& file) {
    if (directory.empty()) return file;
    const char last = directory.back();
    return (last == '/' || last == '\\') ? directory + file : directory + "/" + file;
}

void validateAssemblyParams(const AssemblyParams& p) {
    requireRange(p.overlap.k >= 5 && p.overlap.k <= 31, "k duhet te jete mes 5 dhe 31.");
    requireRange(p.overlap.w >= 1 && p.overlap.w <= 255, "w duhet te jete mes 1 dhe 255.");
    requireRange(p.overlap.minOverlap >= 1, "min_overlap duhet te jete > 0.");
    requireRange(p.overlap.maxErrorRate >= 0.0 && p.overlap.maxErrorRate < 0.5, "error_rate duhet te jete ne [0, 0.5).");
    requireRange(p.overlap.minSharedMinimizers >= 1, "min-shared duhet te jete >= 1.");
    requireRange(p.consensus.rounds >= 0 && p.consensus.rounds <= 10, "polish-rounds duhet te jete 0..10.");
    requireRange(p.weakEdgeRatio >= 0.0 && p.weakEdgeRatio <= 1.0, "weak-edge-ratio duhet te jete ne [0, 1].");
    requireRange(p.variants.passFraction > 0.0 && p.variants.passFraction <= 1.0, "pass-fraction duhet te jete ne (0, 1].");
}

std::vector<SequenceRecord> contigRecords(const AssemblyResult& result) {
    std::vector<SequenceRecord> records;
    for (std::size_t c = 0; c < result.contigs.size(); ++c) {
        std::ostringstream name;
        name << result.contigNames[c] << " length=" << result.contigs[c].size() << " reads=" << result.contigReads[c];
        records.push_back(SequenceRecord{name.str(), result.contigs[c]});
    }
    return records;
}

// Sekuenca e vetme e rindërtuar sipas reference-s: contigs renditen e orientohen sipas
// vendit në reference dhe zbrazëtirat mbushen me 'N' (scaffold).
std::vector<SequenceRecord> scaffoldRecords(const AssemblyResult& result, const std::vector<Read>& reference) {
    struct Item {
        std::uint32_t target;
        int tStart;
        int tEnd;
        std::size_t contig;
        bool reverse;
    };
    std::vector<Item> items;
    std::vector<char> placed(result.contigs.size(), 0);
    for (std::size_t c = 0; c < result.variants.blocks.size(); ++c) {
        const std::vector<AlignmentBlock>& blocks = result.variants.blocks[c];
        if (blocks.empty()) continue;
        const AlignmentBlock* best = &blocks[0];
        for (const AlignmentBlock& b : blocks)
            if (b.matches > best->matches) best = &b;
        items.push_back(Item{best->target, best->tStart, best->tEnd, c, best->reverse});
        placed[c] = 1;
    }
    std::sort(items.begin(), items.end(), [](const Item& a, const Item& b) {
        if (a.target != b.target) return a.target < b.target;
        return a.tStart < b.tStart;
    });
    std::vector<SequenceRecord> records;
    for (std::size_t i = 0; i < items.size();) {
        const std::uint32_t target = items[i].target;
        std::string seq;
        int lastEnd = -1;
        for (; i < items.size() && items[i].target == target; ++i) {
            const Item& item = items[i];
            if (lastEnd >= 0) seq.append(static_cast<std::size_t>(std::max(10, item.tStart - lastEnd)), 'N');
            const std::string& contig = result.contigs[item.contig];
            seq += item.reverse ? reverseComplement(contig) : contig;
            lastEnd = std::max(lastEnd, item.tEnd);
        }
        records.push_back(SequenceRecord{"scaffold_" + reference[target].name, seq});
    }
    for (std::size_t c = 0; c < result.contigs.size(); ++c)
        if (!placed[c]) records.push_back(SequenceRecord{result.contigNames[c] + "_pa_vend", result.contigs[c]});
    return records;
}

std::string formatOverlaps(const AssemblyResult& result, const std::vector<Read>& reads) {
    std::ostringstream out;
    out << "#read_a\tread_b\tstrand\ttype\ta_start\ta_end\tb_start\tb_end\tlength\terrors\tidentity\n";
    const char* kinds[] = {"dovetail_ab", "dovetail_ba", "a_in_b", "b_in_a"};
    char identity[32];
    for (const OverlapRecord& rec : result.overlaps) {
        std::snprintf(identity, sizeof(identity), "%.4f", rec.identity());
        out << reads[result.uniqueIds[rec.a]].name << '\t' << reads[result.uniqueIds[rec.b]].name << '\t'
            << (rec.rel ? '-' : '+') << '\t' << kinds[static_cast<int>(rec.kind)] << '\t' << rec.aStart << '\t' << rec.aEnd
            << '\t' << rec.bStart << '\t' << rec.bEnd << '\t' << rec.length() << '\t' << rec.errors << '\t' << identity << '\n';
    }
    return out.str();
}

int runAssembly(const std::vector<std::string>& inputs, const std::string& referencePath, const std::string& outDir,
                const std::string& contigFile, AssemblyParams params, bool writeGfa, bool writeOverlaps, bool quiet) {
    validateAssemblyParams(params);
    Timer loadTimer;
    std::vector<Read> reads;
    std::string error;
    bool hasQualities = false;
    if (!loadAll(inputs, reads, error, hasQualities)) {
        std::cerr << error << "\n";
        return 1;
    }
    std::vector<Read> reference;
    if (!referencePath.empty()) {
        LoadReport report;
        if (!loadSequences(referencePath, reference, report)) {
            std::cerr << report.error << "\n";
            return 1;
        }
    }
    const double loadSeconds = loadTimer.seconds();
    const std::size_t loadMemory = currentMemoryBytes();
    AssemblyResult result;
    if (!assemble(reads, reference.empty() ? nullptr : &reference, params, writeOverlaps, result, error)) {
        std::cerr << error << "\n";
        return 1;
    }
    StageTime load;
    load.name = "leximi";
    load.seconds = loadSeconds;
    load.memoryAfter = loadMemory;
    result.stats.stages.insert(result.stats.stages.begin(), load);
    result.stats.totalSeconds += loadSeconds;

    std::string inputLabel;
    for (const std::string& input : inputs) inputLabel += (inputLabel.empty() ? "" : ", ") + input;
    if (!outDir.empty() && !makeDirectories(outDir)) {
        std::cerr << "Direktoria e daljes nuk u krijua: " << outDir << "\n";
        return 1;
    }
    const std::string contigsPath = contigFile.empty() ? joinPath(outDir, "contigs.fasta") : contigFile;
    bool ok = writeFasta(contigsPath, contigRecords(result));
    std::vector<std::string> written{contigsPath};
    const std::string report = formatReport(result, params, inputLabel);
    if (!outDir.empty()) {
        ok = ok && writeTextFile(joinPath(outDir, "report.txt"), report);
        std::ostringstream json;
        writeStatsJson(json, result, params, inputLabel);
        ok = ok && writeTextFile(joinPath(outDir, "stats.json"), json.str());
        ok = ok && writeTextFile(joinPath(outDir, "mixed_sites.tsv"), formatMixedSites(result));
        written.push_back(joinPath(outDir, "report.txt"));
        written.push_back(joinPath(outDir, "stats.json"));
        written.push_back(joinPath(outDir, "mixed_sites.tsv"));
        if (result.hasVariants) {
            ok = ok && writeTextFile(joinPath(outDir, "variants.tsv"), formatVariantsTsv(result.variants.variants));
            ok = ok && writeTextFile(joinPath(outDir, "variants.vcf"),
                                     formatVariantsVcf(result.variants.variants, reference, "dna_assembler assemble"));
            ok = ok && writeFasta(joinPath(outDir, "scaffold.fasta"), scaffoldRecords(result, reference));
            written.push_back(joinPath(outDir, "variants.tsv"));
            written.push_back(joinPath(outDir, "variants.vcf"));
            written.push_back(joinPath(outDir, "scaffold.fasta"));
        }
        if (writeGfa) {
            ok = ok && writeTextFile(joinPath(outDir, "graph.gfa"), formatGfa(result, reads));
            written.push_back(joinPath(outDir, "graph.gfa"));
        }
        if (writeOverlaps) {
            ok = ok && writeTextFile(joinPath(outDir, "overlaps.tsv"), formatOverlaps(result, reads));
            written.push_back(joinPath(outDir, "overlaps.tsv"));
        }
    }
    if (!ok) {
        std::cerr << "Gabim gjate shkrimit te rezultateve.\n";
        return 1;
    }
    if (!quiet) std::cout << report;
    std::cout << "\nSkedaret e daljes:\n";
    for (const std::string& path : written) std::cout << "  " << path << "\n";
    if (!hasQualities && params.consensus.useQualities)
        std::cout << "Shenim: hyrja nuk ka cilesi, konsensusi perdor pesha te barabarta.\n";
    return 0;
}

int commandAssemble(Args& args) {
    AssemblyParams params;
    std::vector<std::string> inputs;
    std::string reference;
    std::string outDir = "output";
    bool gfa = false, overlaps = false, quiet = false;
    while (!args.done()) {
        const std::string option = args.next();
        if (option == "-i" || option == "--input") inputs.push_back(args.value(option));
        else if (option == "-r" || option == "--reference") reference = args.value(option);
        else if (option == "-o" || option == "--out") outDir = args.value(option);
        else if (option == "-k") {
            params.overlap.k = args.intValue(option);
            params.userK = true;
        } else if (option == "-w") {
            params.overlap.w = args.intValue(option);
            params.userW = true;
        } else if (option == "--min-overlap") params.overlap.minOverlap = args.intValue(option);
        else if (option == "--error-rate") {
            params.overlap.maxErrorRate = args.doubleValue(option);
            params.userErrorRate = true;
        }
        else if (option == "--no-auto") params.autoParams = false;
        else if (option == "--min-shared") params.overlap.minSharedMinimizers = args.intValue(option);
        else if (option == "--max-occ") params.overlap.maxOccurrences = static_cast<std::size_t>(std::max(0, args.intValue(option)));
        else if (option == "--naive") params.overlap.naive = true;
        else if (option == "--layout") {
            const std::string layout = args.value(option);
            if (layout == "greedy") params.layout = LayoutMode::Greedy;
            else if (layout == "unitig") params.layout = LayoutMode::Unitig;
            else throw std::runtime_error("--layout pranon vetem unitig ose greedy");
        }
        else if (option == "--polish-rounds") params.consensus.rounds = args.intValue(option);
        else if (option == "--no-qualities") params.consensus.useQualities = false;
        else if (option == "--min-read-length") params.minReadLength = args.intValue(option);
        else if (option == "--min-contig-reads") params.minContigReads = args.intValue(option);
        else if (option == "--min-contig-length") params.minContigLength = args.intValue(option);
        else if (option == "--max-tips") params.maxTipReads = args.intValue(option);
        else if (option == "--weak-edge-ratio") params.weakEdgeRatio = args.doubleValue(option);
        else if (option == "--keep-duplicates") params.removeDuplicates = false;
        else if (option == "--min-depth") params.variants.minDepth = args.intValue(option);
        else if (option == "--pass-fraction") params.variants.passFraction = args.doubleValue(option);
        else if (option == "--threads") params.threads = args.intValue(option);
        else if (option == "--gfa") gfa = true;
        else if (option == "--overlaps") overlaps = true;
        else if (option == "--quiet") quiet = true;
        else throw std::runtime_error("Opsion i panjohur per assemble: " + option);
    }
    if (inputs.empty()) throw std::runtime_error("assemble kerkon te pakten nje -i READS");
    return runAssembly(inputs, reference, outDir, std::string(), params, gfa, overlaps, quiet);
}

int commandSimulate(Args& args) {
    SimulationParams p;
    std::string outDir = "data/sim";
    while (!args.done()) {
        const std::string option = args.next();
        if (option == "-o" || option == "--out") outDir = args.value(option);
        else if (option == "--seed") p.seed = static_cast<std::uint64_t>(std::stoull(args.value(option)));
        else if (option == "--genome-length") p.genomeLength = static_cast<std::size_t>(std::max(0, args.intValue(option)));
        else if (option == "--reference") p.referencePath = args.value(option);
        else if (option == "--ref-select") p.referenceSelect = args.value(option);
        else if (option == "--gc") p.gcContent = args.doubleValue(option);
        else if (option == "--repeats") p.repeats = args.intValue(option);
        else if (option == "--repeat-length") p.repeatLength = args.intValue(option);
        else if (option == "--repeat-divergence") p.repeatDivergence = args.doubleValue(option);
        else if (option == "--snp-rate") p.snpRate = args.doubleValue(option);
        else if (option == "--indel-rate") p.indelRate = args.doubleValue(option);
        else if (option == "--max-indel") p.maxIndel = args.intValue(option);
        else if (option == "--het-fraction") p.hetFraction = args.doubleValue(option);
        else if (option == "--coverage") p.coverage = args.doubleValue(option);
        else if (option == "--reads") p.readCount = static_cast<std::size_t>(std::max(0, args.intValue(option)));
        else if (option == "--read-length") p.readLength = args.intValue(option);
        else if (option == "--read-length-sd") p.readLengthSd = args.intValue(option);
        else if (option == "--min-read-length") p.minReadLength = args.intValue(option);
        else if (option == "--max-read-length") p.maxReadLength = args.intValue(option);
        else if (option == "--error-rate") p.errorRate = args.doubleValue(option);
        else if (option == "--error-indel-fraction") p.errorIndelFraction = args.doubleValue(option);
        else if (option == "--rc-fraction") p.rcFraction = args.doubleValue(option);
        else if (option == "--duplicate-rate") p.duplicateRate = args.doubleValue(option);
        else if (option == "--coverage-variation") p.coverageVariation = args.doubleValue(option);
        else if (option == "--coverage-segment") p.coverageSegment = args.intValue(option);
        else if (option == "--n-rate") p.nRate = args.doubleValue(option);
        else if (option == "--no-qualities") p.qualities = false;
        else throw std::runtime_error("Opsion i panjohur per simulate: " + option);
    }
    requireRange(p.readLength >= 20, "read-length duhet te jete >= 20.");
    requireRange(p.minReadLength >= 10, "min-read-length duhet te jete >= 10.");
    requireRange(p.errorRate >= 0.0 && p.errorRate < 0.5, "error-rate duhet te jete ne [0, 0.5).");
    requireRange(p.coverageVariation >= 0.0 && p.coverageVariation < 1.0, "coverage-variation duhet te jete ne [0, 1).");
    requireRange(p.coverageSegment >= 1, "coverage-segment duhet te jete >= 1.");
    requireRange(p.maxIndel >= 1, "max-indel duhet te jete >= 1.");
    SimulationOutput out;
    std::string error;
    if (!simulate(p, out, error) || !writeSimulation(outDir, p, out, error)) {
        std::cerr << error << "\n";
        return 1;
    }
    std::size_t bases = 0;
    for (const Read& r : out.reads) bases += r.seq.size();
    std::cout << "Simulimi u ruajt te " << outDir << "\n"
              << "  reference: " << out.reference.seq.size() << " baza (" << out.referenceSource << ")\n"
              << "  gjenomi origjinal: " << out.genome.seq.size() << " baza, " << out.truthVariants.size() << " mutacione\n"
              << "  reads: " << out.reads.size() << " (" << bases << " baza, mbulim "
              << static_cast<double>(bases) / static_cast<double>(out.genome.seq.size()) << "x, dublikata " << out.duplicates
              << ", gabime " << out.errorBases << ")\n";
    return 0;
}

int commandEvaluate(Args& args) {
    std::string truthPath, assemblyPath, referencePath, truthVariantsPath, variantsPath, jsonPath;
    EvaluationParams params;
    while (!args.done()) {
        const std::string option = args.next();
        if (option == "--truth") truthPath = args.value(option);
        else if (option == "--assembly") assemblyPath = args.value(option);
        else if (option == "--reference") referencePath = args.value(option);
        else if (option == "--truth-variants") truthVariantsPath = args.value(option);
        else if (option == "--variants") variantsPath = args.value(option);
        else if (option == "--json") jsonPath = args.value(option);
        else if (option == "--threads") params.threads = args.intValue(option);
        else if (option == "--max-exact-ed") params.maxExactEditDistance = args.intValue(option);
        else if (option == "-k") params.mapper.k = args.intValue(option);
        else if (option == "-w") params.mapper.w = args.intValue(option);
        else throw std::runtime_error("Opsion i panjohur per evaluate: " + option);
    }
    if (truthPath.empty() || assemblyPath.empty()) throw std::runtime_error("evaluate kerkon --truth dhe --assembly");
    std::vector<Read> truth, assembly, reference;
    LoadReport report;
    if (!loadSequences(truthPath, truth, report)) {
        std::cerr << report.error << "\n";
        return 1;
    }
    LoadReport assemblyReport;
    if (!loadSequences(assemblyPath, assembly, assemblyReport)) {
        std::cerr << assemblyReport.error << "\n";
        return 1;
    }
    if (!referencePath.empty()) {
        LoadReport referenceReport;
        if (!loadSequences(referencePath, reference, referenceReport)) {
            std::cerr << referenceReport.error << "\n";
            return 1;
        }
    }
    EvaluationResult result;
    std::string error;
    if (!evaluateAssembly(truth, assembly, params, result, error)) {
        std::cerr << error << "\n";
        return 1;
    }
    if (!truthVariantsPath.empty() && !variantsPath.empty()) {
        std::vector<Variant> truthVariants, called;
        if (!loadVariantsTsv(truthVariantsPath, truthVariants, error) || !loadVariantsTsv(variantsPath, called, error)) {
            std::cerr << error << "\n";
            return 1;
        }
        compareVariants(truthVariants, called, reference.empty() ? nullptr : &reference, result.variants);
        result.hasVariants = true;
    }
    std::cout << formatEvaluation(result);
    if (!jsonPath.empty()) {
        std::ostringstream json;
        writeEvaluationJson(json, result);
        if (!writeTextFile(jsonPath, json.str())) {
            std::cerr << "Nuk u shkrua " << jsonPath << "\n";
            return 1;
        }
    }
    return 0;
}

// Mënyra e vjetër me argumente pozicionale (si në versionin e parë të projektit).
int commandLegacy(int argc, char** argv) {
    AssemblyParams params;
    std::string output = "assembly.fasta";
    try {
        if (argc > 2) params.overlap.minOverlap = std::stoi(argv[2]);
        if (argc > 3) {
            params.overlap.k = std::stoi(argv[3]);
            params.userK = true;
        }
        if (argc > 4) {
            params.overlap.maxErrorRate = std::stod(argv[4]);
            params.userErrorRate = true;
        }
        if (argc > 5) output = argv[5];
    } catch (...) {
        std::cerr << "Parametrat numerike nuk jane valide.\n";
        return 1;
    }
    // Për k të vegjël (p.sh. 5 te shembulli) merren të gjithë k-mer-at.
    if (params.overlap.k < 11) {
        params.overlap.w = 1;
        params.userW = true;
    }
    return runAssembly(std::vector<std::string>{argv[1]}, std::string(), std::string(), output, params, false, false, false);
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << kUsage;
        return 1;
    }
    const std::string command = argv[1];
    try {
        if (command == "-h" || command == "--help" || command == "help") {
            std::cout << kUsage;
            return 0;
        }
        Args args(argc, argv, 2);
        if (command == "assemble") return commandAssemble(args);
        if (command == "simulate") return commandSimulate(args);
        if (command == "evaluate") return commandEvaluate(args);
        return commandLegacy(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "Gabim: " << e.what() << "\n\n" << kUsage;
        return 1;
    }
}
