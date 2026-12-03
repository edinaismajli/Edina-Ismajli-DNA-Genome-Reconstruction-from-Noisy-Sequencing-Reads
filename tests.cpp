// Testet e projektit (pa librari të jashtme). Çdo algoritm krahasohet me një version
// të thjeshtë "brute force" ose me rezultatin e njohur; testet end-to-end simulojnë
// një gjenom, e rindërtojnë dhe e vlerësojnë.
//
//   dna_tests [direktoria_e_projektit]

#include "Algorithms.h"
#include "assembler.h"
#include "consensus.h"
#include "dna_utils.h"
#include "evaluate.h"
#include "kmer_index.h"
#include "mapper.h"
#include "output.h"
#include "overlap.h"
#include "overlap_graph.h"
#include "read_parser.h"
#include "simulator.h"
#include "stats.h"
#include "variants.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace {

int gChecks = 0;
int gFailures = 0;
std::string gSourceDir = ".";
std::string gTempDir = "dna_tests_tmp";

#define CHECK(condition)                                                                  \
    do {                                                                                  \
        ++gChecks;                                                                        \
        if (!(condition)) {                                                               \
            ++gFailures;                                                                  \
            std::cerr << "  DESHTOI: " << __FILE__ << ":" << __LINE__ << ": " #condition "\n"; \
        }                                                                                 \
    } while (0)

#define CHECK_EQ(a, b)                                                                              \
    do {                                                                                            \
        ++gChecks;                                                                                  \
        const auto checkA = (a);                                                                    \
        const auto checkB = (b);                                                                    \
        if (!(checkA == checkB)) {                                                                  \
            ++gFailures;                                                                            \
            std::cerr << "  DESHTOI: " << __FILE__ << ":" << __LINE__ << ": " #a " == " #b " (" << checkA \
                      << " != " << checkB << ")\n";                                                 \
        }                                                                                           \
    } while (0)

struct TestCase {
    const char* name;
    std::function<void()> body;
};

std::vector<TestCase>& registry() {
    static std::vector<TestCase> tests;
    return tests;
}

struct Register {
    Register(const char* name, std::function<void()> body) { registry().push_back(TestCase{name, std::move(body)}); }
};

#define TEST(name)                                  \
    void name();                                    \
    const Register register_##name(#name, name);    \
    void name()

std::string randomDna(Rng& rng, std::size_t length) {
    std::string s(length, 'A');
    for (char& c : s) c = "ACGT"[rng.below(4)];
    return s;
}

std::string mutate(Rng& rng, std::string s, int edits) {
    for (int e = 0; e < edits; ++e) {
        if (s.empty()) {
            s = "A";
            continue;
        }
        const std::size_t p = rng.below(s.size());
        const int op = static_cast<int>(rng.below(3));
        if (op == 0)
            s[p] = "ACGT"[rng.below(4)];
        else if (op == 1)
            s.insert(s.begin() + static_cast<std::ptrdiff_t>(p), "ACGT"[rng.below(4)]);
        else
            s.erase(s.begin() + static_cast<std::ptrdiff_t>(p));
    }
    return s;
}

// Referencat brute force -------------------------------------------------------------

// Mbivendosje me skaje të lira (+1/-1), DP e plotë.
int bruteOverlapScore(const std::string& q, const std::string& t) {
    const int m = static_cast<int>(q.size()), n = static_cast<int>(t.size());
    const int neg = -1000000;
    std::vector<std::vector<int>> S(static_cast<std::size_t>(m + 1), std::vector<int>(static_cast<std::size_t>(n + 1), neg));
    int best = neg;
    for (int i = 0; i <= m; ++i)
        for (int j = 0; j <= n; ++j) {
            int v = neg;
            if (i == 0 || j == 0) {
                v = 0;
            } else {
                v = std::max(v, S[static_cast<std::size_t>(i - 1)][static_cast<std::size_t>(j - 1)] + (q[static_cast<std::size_t>(i - 1)] == t[static_cast<std::size_t>(j - 1)] ? 1 : -1));
                v = std::max(v, S[static_cast<std::size_t>(i - 1)][static_cast<std::size_t>(j)] - 1);
                v = std::max(v, S[static_cast<std::size_t>(i)][static_cast<std::size_t>(j - 1)] - 1);
            }
            S[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = v;
            if ((i == m || j == n) && v > best) best = v;
        }
    return best;
}

int bruteGotoh(const std::string& a, const std::string& b) {
    const int m = static_cast<int>(a.size()), n = static_cast<int>(b.size());
    const int inf = 1 << 28;
    std::vector<std::vector<int>> H(static_cast<std::size_t>(m + 1), std::vector<int>(static_cast<std::size_t>(n + 1), inf)), E = H, F = H;
    H[0][0] = 0;
    for (int i = 0; i <= m; ++i)
        for (int j = 0; j <= n; ++j) {
            if (i == 0 && j == 0) continue;
            const std::size_t I = static_cast<std::size_t>(i), J = static_cast<std::size_t>(j);
            if (j > 0) E[I][J] = std::min(H[I][J - 1] + 6, E[I][J - 1] + 2);
            if (i > 0) F[I][J] = std::min(H[I - 1][J] + 6, F[I - 1][J] + 2);
            int h = inf;
            if (i > 0 && j > 0) h = H[I - 1][J - 1] + (a[I - 1] == b[J - 1] ? 0 : 4);
            H[I][J] = std::min(h, std::min(E[I][J], F[I][J]));
        }
    return H[static_cast<std::size_t>(m)][static_cast<std::size_t>(n)];
}

int affineCostOf(const std::string& ops) {
    int cost = 0;
    char previous = 'M';
    for (char op : ops) {
        if (op == 'X') cost += 4;
        else if (op == 'I' || op == 'D') cost += (op == previous ? 0 : 4) + 2;
        previous = op;
    }
    return cost;
}

// Kontrollon që operacionet e rreshtimit përputhen me sekuencat.
bool opsConsistent(const std::string& q, int qStart, const std::string& t, int tStart, const std::string& ops, int* qEnd,
                   int* tEnd) {
    int i = qStart, j = tStart;
    for (char op : ops) {
        if (op == 'M') {
            if (i >= static_cast<int>(q.size()) || j >= static_cast<int>(t.size()) || q[static_cast<std::size_t>(i)] != t[static_cast<std::size_t>(j)]) return false;
            ++i;
            ++j;
        } else if (op == 'X') {
            if (i >= static_cast<int>(q.size()) || j >= static_cast<int>(t.size())) return false;
            ++i;
            ++j;
        } else if (op == 'I') {
            ++i;
        } else if (op == 'D') {
            ++j;
        } else {
            return false;
        }
    }
    *qEnd = i;
    *tEnd = j;
    return true;
}

std::string tempPath(const std::string& name) { return gTempDir + "/" + name; }

// Testet ----------------------------------------------------------------------------

TEST(reverseComplementAndNormalize) {
    CHECK_EQ(reverseComplement("ACGTTN"), std::string("NAACGT"));
    CHECK_EQ(reverseComplement(""), std::string(""));
    std::size_t removed = 0;
    CHECK_EQ(normalizeSequence("acg tU-RN12", &removed), std::string("ACGTTNN"));
    CHECK_EQ(removed, static_cast<std::size_t>(3));
    Rng rng(3);
    for (int i = 0; i < 50; ++i) {
        const std::string s = randomDna(rng, rng.below(100));
        CHECK_EQ(reverseComplement(reverseComplement(s)), s);
    }
}

TEST(rngIsDeterministic) {
    Rng a(123), b(123), c(124);
    bool differs = false;
    for (int i = 0; i < 100; ++i) {
        const std::uint64_t x = a.next();
        CHECK_EQ(x, b.next());
        if (x != c.next()) differs = true;
    }
    CHECK(differs);
    Rng r(9);
    std::vector<int> counts(7, 0);
    for (int i = 0; i < 70000; ++i) ++counts[static_cast<std::size_t>(r.below(7))];
    for (int value : counts) CHECK(value > 9000 && value < 11000);
    double sum = 0, squares = 0;
    for (int i = 0; i < 20000; ++i) {
        const double x = r.normal();
        sum += x;
        squares += x * x;
    }
    CHECK(std::abs(sum / 20000) < 0.05);
    CHECK(std::abs(squares / 20000 - 1.0) < 0.05);
}

TEST(parallelForVisitsEveryIndexOnce) {
    std::vector<int> visits(10007, 0);
    parallelFor(visits.size(), 8, [&](std::size_t i, int) { visits[i] += 1; });
    for (int v : visits) CHECK_EQ(v, 1);
}

TEST(parsesFastaFastqTextAndTable) {
    CHECK(makeDirectories(gTempDir));
    writeTextFile(tempPath("a.fasta"), ">r1 desc\r\nACGTac\r\ngtNN\r\n>empty\n\n>r3\nTTTT\n");
    std::vector<Read> reads;
    LoadReport report;
    CHECK(loadSequences(tempPath("a.fasta"), reads, report));
    CHECK(report.format == InputFormat::Fasta);
    CHECK_EQ(reads.size(), static_cast<std::size_t>(2));
    CHECK_EQ(reads[0].name, std::string("r1"));
    CHECK_EQ(reads[0].seq, std::string("ACGTACGTNN"));
    CHECK_EQ(report.emptyRecords, static_cast<std::size_t>(1));

    writeTextFile(tempPath("b.fastq"), "@q1\nACGTA\n+\nII#5I\n@q2 x\nacgt\n+q2\n!!!!\n");
    reads.clear();
    report = LoadReport();
    CHECK(loadSequences(tempPath("b.fastq"), reads, report));
    CHECK(report.format == InputFormat::Fastq);
    CHECK(report.hasQualities);
    CHECK_EQ(reads.size(), static_cast<std::size_t>(2));
    CHECK_EQ(reads[0].qual.size(), reads[0].seq.size());
    CHECK_EQ(static_cast<int>(reads[0].qual[0]), 40);
    CHECK_EQ(static_cast<int>(reads[0].qual[2]), 2);
    CHECK_EQ(reads[1].seq, std::string("ACGT"));
    CHECK_EQ(static_cast<int>(reads[1].qual[3]), 0);

    // Tabela si human_data.txt i Kaggle: kolonat sequence dhe class.
    writeTextFile(tempPath("c.txt"), "sequence\tclass\nATGCCCCAACTAAATACT\t4\nATGAACGAAAATCTGTTCG\t1\n");
    reads.clear();
    report = LoadReport();
    CHECK(loadSequences(tempPath("c.txt"), reads, report));
    CHECK(report.format == InputFormat::Table);
    CHECK_EQ(reads.size(), static_cast<std::size_t>(2));
    CHECK_EQ(reads[1].seq, std::string("ATGAACGAAAATCTGTTCG"));

    writeTextFile(tempPath("d.txt"), "ACGT\n\nGGCC\n");
    reads.clear();
    report = LoadReport();
    CHECK(loadSequences(tempPath("d.txt"), reads, report));
    CHECK(report.format == InputFormat::PlainText);
    CHECK_EQ(reads.size(), static_cast<std::size_t>(2));

    // Shkrimi dhe leximi i FASTQ ruan cilësitë.
    std::vector<Read> original(1);
    original[0].name = "x";
    original[0].seq = "ACGTN";
    original[0].qual = std::string("\x28\x02\x1e\x0a\x00", 5);
    CHECK(writeFastq(tempPath("e.fastq"), original));
    reads.clear();
    report = LoadReport();
    CHECK(loadSequences(tempPath("e.fastq"), reads, report));
    CHECK_EQ(reads.size(), static_cast<std::size_t>(1));
    CHECK(reads[0].qual == original[0].qual);
    CHECK(!loadSequences(tempPath("mungon.fasta"), reads, report));
}

TEST(minimizersAreCanonical) {
    Rng rng(5);
    for (int trial = 0; trial < 20; ++trial) {
        const std::string s = randomDna(rng, 300 + rng.below(200));
        std::vector<Minimizer> forward, reverse;
        computeMinimizers(s, 15, 5, forward);
        computeMinimizers(reverseComplement(s), 15, 5, reverse);
        CHECK_EQ(forward.size(), reverse.size());
        std::set<std::tuple<std::uint64_t, std::uint32_t, int>> expected;
        for (const Minimizer& m : forward)
            expected.insert(std::make_tuple(m.hash, static_cast<std::uint32_t>(s.size() - 15 - m.pos), 1 - m.strand));
        for (const Minimizer& m : reverse) CHECK(expected.count(std::make_tuple(m.hash, m.pos, static_cast<int>(m.strand))) == 1);
    }
    // w = 1: të gjithë k-mer-at (pa palindroma); k-mer-at me N anashkalohen.
    std::vector<Minimizer> all;
    computeMinimizers("ACGTTGCAAGGCTTANNNNACGGATCCATTGAC", 5, 1, all);
    for (const Minimizer& m : all) CHECK(m.pos + 5 <= 15 || m.pos >= 19);
    std::string s = randomDna(rng, 100);
    computeMinimizers(s, 11, 1, all);
    CHECK(all.size() >= 85 && all.size() <= 90);
    // Sekuenca e shkurtër (më pak se w k-mer-a) ka të paktën një minimizer.
    computeMinimizers(s.substr(0, 14), 11, 10, all);
    CHECK_EQ(all.size(), static_cast<std::size_t>(1));
}

TEST(indexLookupMatchesLinearScan) {
    Rng rng(6);
    std::vector<std::string> sequences;
    const std::string repeat = randomDna(rng, 40);
    for (int i = 0; i < 60; ++i) sequences.push_back(randomDna(rng, 120) + (i % 2 == 0 ? repeat : std::string()));
    std::vector<const std::string*> pointers;
    for (const std::string& s : sequences) pointers.push_back(&s);
    MinimizerIndex index;
    index.build(pointers, 13, 4, 4, 1000);
    std::map<std::uint64_t, std::vector<std::uint64_t>> linear;
    for (std::uint32_t id = 0; id < sequences.size(); ++id) {
        std::vector<Minimizer> ms;
        computeMinimizers(sequences[id], 13, 4, ms);
        for (const Minimizer& m : ms)
            linear[m.hash].push_back((static_cast<std::uint64_t>(id) << 32) | (static_cast<std::uint64_t>(m.pos) << 1) | m.strand);
    }
    for (auto& item : linear) {
        const std::uint64_t* begin = nullptr;
        const std::uint64_t* end = nullptr;
        const std::size_t found = index.find(item.first, &begin, &end);
        std::sort(item.second.begin(), item.second.end());
        CHECK_EQ(found, item.second.size());
        CHECK(std::vector<std::uint64_t>(begin, end) == item.second);
    }
    // Pragu i përsëritjeve: minimizer-at e kopjes 30x hiqen me maxOcc = 10.
    MinimizerIndex filtered;
    filtered.build(pointers, 13, 4, 4, 10);
    CHECK(filtered.filteredMinimizers() > 0);
    std::vector<Minimizer> repeatMinimizers;
    computeMinimizers(repeat, 13, 4, repeatMinimizers);
    const std::uint64_t* begin = nullptr;
    const std::uint64_t* end = nullptr;
    CHECK_EQ(filtered.find(repeatMinimizers[0].hash, &begin, &end), static_cast<std::size_t>(0));
    // linearSearch (baza e kërkimit linear) gjen të njëjtin read si krahasimi i drejtpërdrejtë.
    CHECK_EQ(linearSearch(sequences, sequences[17]), static_cast<std::size_t>(17));
    CHECK_EQ(linearSearch(sequences, "ACGT"), sequences.size());
}

TEST(overlapDpMatchesBruteForce) {
    Rng rng(7);
    for (int trial = 0; trial < 600; ++trial) {
        const std::string genome = randomDna(rng, 120);
        const std::size_t cut = 10 + rng.below(80);
        std::string q = genome.substr(0, cut + 20 + rng.below(20));
        std::string t = mutate(rng, genome.substr(cut), static_cast<int>(rng.below(6)));
        if (rng.chance(0.2)) t = randomDna(rng, 1 + rng.below(80));
        const int m = static_cast<int>(q.size()), n = static_cast<int>(t.size());
        const OverlapAlignment full = overlapAlign(q, t, -m, n, -1);
        CHECK(full.found);
        CHECK_EQ(full.score, bruteOverlapScore(q, t));
        CHECK(full.qStart == 0 || full.tStart == 0);
        CHECK(full.qEnd == m || full.tEnd == n);
        const ScoredAlignment scored = alignScored(q.data(), m, t.data(), n, -m, n, EndMode::Overlap);
        CHECK_EQ(scored.score, full.score);
        int qEnd = 0, tEnd = 0;
        CHECK(opsConsistent(q, scored.qStart, t, scored.tStart, scored.ops, &qEnd, &tEnd));
        CHECK_EQ(qEnd, scored.qEnd);
        CHECK_EQ(tEnd, scored.tEnd);
    }
    // Zgjatja me X-drop dhe penalitete 3/3 nuk kalon nëpër sekuenca të rastësishme.
    for (int trial = 0; trial < 50; ++trial) {
        const std::string shared = randomDna(rng, 200);
        const std::string q2 = shared + randomDna(rng, 2000);
        const std::string t2 = mutate(rng, shared, 2) + randomDna(rng, 2000);
        const ScoredAlignment ext = alignScored(q2.data(), static_cast<int>(q2.size()), t2.data(),
                                                static_cast<int>(t2.size()), -64, 64, EndMode::Extension, 60, 3, 3);
        CHECK(ext.ok);
        CHECK(ext.qEnd >= 190 && ext.qEnd <= 260);
    }
    // Brezi rreth diagonales së saktë gjen të njëjtën mbivendosje me më pak qeliza.
    const std::string genome = randomDna(rng, 400);
    const std::string q = genome.substr(0, 200);
    const std::string t = mutate(rng, genome.substr(120, 200), 3);
    const OverlapAlignment banded = overlapAlign(q, t, -120 - 10, -120 + 10, 20);
    const OverlapAlignment full = overlapAlign(q, t, -200, 200, -1);
    CHECK(banded.found);
    CHECK_EQ(banded.score, full.score);
    CHECK(banded.cells * 5 < full.cells);
}

TEST(editDistancesAgree) {
    Rng rng(8);
    for (int trial = 0; trial < 1500; ++trial) {
        const std::string a = randomDna(rng, rng.below(70));
        std::string b = mutate(rng, a, static_cast<int>(rng.below(10)));
        if (rng.chance(0.25)) b = randomDna(rng, rng.below(70));
        const int classic = editDistance(a, b);
        CHECK_EQ(editDistanceLV(a, b, -1), static_cast<long long>(classic));
        CHECK_EQ(editDistanceLV(a, b, classic), static_cast<long long>(classic));
        if (classic > 0) CHECK_EQ(editDistanceLV(a, b, classic - 1), -1LL);
        const Alignment global = alignGlobal(a, b, 8);
        CHECK(global.ok);
        CHECK_EQ(global.cost, classic);
        int qEnd = 0, tEnd = 0;
        CHECK(opsConsistent(a, 0, b, 0, global.ops, &qEnd, &tEnd));
        CHECK_EQ(qEnd, static_cast<int>(a.size()));
        CHECK_EQ(tEnd, static_cast<int>(b.size()));
        const Alignment affine = alignGlobalAffine(a, b, 8);
        CHECK(affine.ok);
        CHECK_EQ(affineCostOf(affine.ops), bruteGotoh(a, b));
        CHECK(opsConsistent(a, 0, b, 0, affine.ops, &qEnd, &tEnd));
    }
    // Një fshirje 4-bazëshe paraqitet si një gap i vetëm i shtyrë majtas.
    const std::string ref = "ACGTACGTTTGACCGTAGCTAGCTAGGATCCGATCGATGCATGCA";
    const std::string query = ref.substr(0, 20) + ref.substr(24);
    const Alignment affine = alignGlobalAffine(query, ref, 8);
    CHECK(affine.ops.find("DDDD") != std::string::npos);
    CHECK_EQ(static_cast<int>(std::count(affine.ops.begin(), affine.ops.end(), 'D')), 4);
}

TEST(fitAlignmentFindsReadInReference) {
    Rng rng(9);
    const std::string ref = randomDna(rng, 1000);
    std::string read = ref.substr(400, 150);
    read[70] = read[70] == 'A' ? 'C' : 'A';
    const Alignment fit = alignBanded(read, ref, 390, 410, true, true);
    CHECK(fit.ok);
    CHECK_EQ(fit.refStart, 400);
    CHECK_EQ(fit.refEnd, 550);
    CHECK_EQ(fit.cost, 1);
}

TEST(overlapsIndexedVersusNaive) {
    SimulationParams sp;
    sp.seed = 21;
    sp.genomeLength = 3000;
    sp.coverage = 8;
    sp.errorRate = 0.01;
    sp.duplicateRate = 0.0;
    sp.snpRate = 0.0;
    sp.indelRate = 0.0;
    SimulationOutput sim;
    std::string error;
    CHECK(simulate(sp, sim, error));
    std::vector<const std::string*> reads;
    for (const Read& r : sim.reads) reads.push_back(&r.seq);
    OverlapParams params;
    params.k = 13;
    params.w = 5;
    params.maxErrorRate = 0.15;
    std::vector<OverlapRecord> indexed, naive;
    OverlapStats indexedStats, naiveStats;
    findOverlaps(reads, params, indexed, indexedStats);
    params.naive = true;
    findOverlaps(reads, params, naive, naiveStats);
    CHECK_EQ(naiveStats.candidatePairs, naiveStats.allPairs);
    CHECK(indexedStats.candidatePairs * 5 < naiveStats.candidatePairs);
    std::set<std::tuple<std::uint32_t, std::uint32_t, int>> naiveSet, indexedSet;
    for (const OverlapRecord& r : naive) naiveSet.insert(std::make_tuple(r.a, r.b, static_cast<int>(r.rel)));
    for (const OverlapRecord& r : indexed) indexedSet.insert(std::make_tuple(r.a, r.b, static_cast<int>(r.rel)));
    std::size_t longNaive = 0, longFound = 0, inNaive = 0;
    for (const OverlapRecord& r : naive) {
        if (r.length() < 60) continue;
        ++longNaive;
        if (indexedSet.count(std::make_tuple(r.a, r.b, static_cast<int>(r.rel)))) ++longFound;
    }
    for (const OverlapRecord& r : indexed)
        if (naiveSet.count(std::make_tuple(r.a, r.b, static_cast<int>(r.rel)))) ++inNaive;
    CHECK(longNaive > 100);
    CHECK(longFound >= longNaive * 97 / 100);
    CHECK(inNaive >= indexed.size() * 98 / 100);
    // Mbivendosjet e vërteta (nga pozicionet e simulimit) kanë drejtimin e saktë.
    std::size_t correctStrand = 0;
    for (const OverlapRecord& r : indexed) {
        const bool sameStrand = sim.readTruth[r.a].reverse == sim.readTruth[r.b].reverse;
        if (sameStrand == (r.rel == 0)) ++correctStrand;
    }
    CHECK_EQ(correctStrand, indexed.size());
}

TEST(classifiesOverlapKinds) {
    Rng rng(10);
    const std::string g = randomDna(rng, 400);
    std::vector<std::string> seqs = {g.substr(0, 150), reverseComplement(g.substr(100, 150)), g.substr(20, 80)};
    std::vector<const std::string*> ptrs;
    for (const std::string& s : seqs) ptrs.push_back(&s);
    OverlapParams params;
    params.k = 13;
    params.w = 3;
    std::vector<OverlapRecord> records;
    OverlapStats stats;
    findOverlaps(ptrs, params, records, stats);
    bool dovetail = false, contained = false;
    for (const OverlapRecord& r : records) {
        if (r.a == 0 && r.b == 1) {
            dovetail = true;
            CHECK_EQ(static_cast<int>(r.rel), 1);
            CHECK(r.kind == OverlapKind::DovetailAB);
            CHECK_EQ(r.length(), 50);
            CHECK_EQ(r.errors, 0);
        }
        if (r.a == 0 && r.b == 2) {
            contained = true;
            CHECK(r.kind == OverlapKind::BInA);
            CHECK_EQ(r.aStart, 20);
        }
    }
    CHECK(dovetail);
    CHECK(contained);
}

TEST(graphReductionAndLayouts) {
    // Reads pa gabime çdo 30 baza: pas reduktimit tranzitiv rruga është lineare.
    Rng rng(11);
    const std::string genome = randomDna(rng, 2000);
    std::vector<std::string> seqs;
    for (std::size_t start = 0; start + 150 <= genome.size(); start += 30) {
        const std::string piece = genome.substr(start, 150);
        seqs.push_back(seqs.size() % 3 == 1 ? reverseComplement(piece) : piece);
    }
    std::vector<const std::string*> ptrs;
    std::vector<std::uint32_t> lengths;
    for (const std::string& s : seqs) {
        ptrs.push_back(&s);
        lengths.push_back(static_cast<std::uint32_t>(s.size()));
    }
    OverlapParams params;
    params.k = 15;
    params.w = 5;
    std::vector<OverlapRecord> records;
    OverlapStats stats;
    findOverlaps(ptrs, params, records, stats);
    std::vector<bool> active(seqs.size(), true);
    OverlapGraph graph;
    graph.build(lengths, records, active);
    CHECK(graph.stats().edges > 2 * seqs.size());
    graph.transitiveReduction(10);
    for (std::uint32_t v = 0; v < graph.nodeCount(); ++v) CHECK(graph.outDegree(v) <= 1);
    CHECK_EQ(graph.stats().branchNodes, static_cast<std::size_t>(0));
    auto spell = [&](const std::vector<PathStep>& path) {
        std::string seq = (path[0].node & 1u) ? reverseComplement(seqs[path[0].node >> 1]) : seqs[path[0].node >> 1];
        for (std::size_t s = 1; s < path.size(); ++s) {
            const std::string next = (path[s].node & 1u) ? reverseComplement(seqs[path[s].node >> 1]) : seqs[path[s].node >> 1];
            seq += next.substr(static_cast<std::size_t>(path[s].dstEnd));
        }
        return seq;
    };
    const auto unitigs = graph.unitigPaths();
    CHECK_EQ(unitigs.size(), static_cast<std::size_t>(1));
    const std::string contig = spell(unitigs[0]);
    CHECK(contig == genome.substr(0, contig.size()) || reverseComplement(contig) == genome.substr(0, contig.size()));
    CHECK_EQ(unitigs[0].size(), seqs.size());
    const auto greedy = OverlapGraph::greedyPaths(lengths, records, active);
    CHECK_EQ(greedy.size(), static_cast<std::size_t>(1));
    CHECK(spell(greedy[0]) == contig || reverseComplement(spell(greedy[0])) == contig);
}

TEST(consensusCorrectsDraftErrors) {
    Rng rng(12);
    const std::string genome = randomDna(rng, 5000);
    std::vector<Read> reads;
    for (int r = 0; r < 600; ++r) {
        const std::size_t start = rng.below(genome.size() - 150);
        Read read;
        read.name = "r" + std::to_string(r);
        read.seq = genome.substr(start, 150);
        // gabime të rralla me cilësi të ulët
        read.qual.assign(read.seq.size(), static_cast<char>(35));
        for (std::size_t i = 0; i < read.seq.size(); ++i)
            if (rng.chance(0.01)) {
                read.seq[i] = read.seq[i] == 'A' ? 'G' : 'A';
                read.qual[i] = 8;
            }
        if (rng.chance(0.5)) {
            read.seq = reverseComplement(read.seq);
            std::reverse(read.qual.begin(), read.qual.end());
        }
        reads.push_back(read);
    }
    std::string draft = genome;
    // 6 zëvendësime, 3 inserime dhe 3 fshirje në draft
    for (int e = 0; e < 6; ++e) {
        const std::size_t p = 300 + static_cast<std::size_t>(e) * 700;
        draft[p] = draft[p] == 'C' ? 'T' : 'C';
    }
    draft.insert(draft.begin() + 1000, 'G');
    draft.insert(draft.begin() + 2500, 'T');
    draft.insert(draft.begin() + 4000, 'A');
    draft.erase(draft.begin() + 1500);
    draft.erase(draft.begin() + 3000);
    draft.erase(draft.begin() + 4500);
    std::vector<std::string> contigs{draft};
    std::vector<const Read*> pointers;
    std::vector<char> use;
    for (const Read& r : reads) {
        pointers.push_back(&r);
        use.push_back(1);
    }
    ConsensusParams params;
    params.rounds = 2;
    PolishResult result;
    polishContigs(contigs, pointers, use, params, result);
    CHECK_EQ(editDistance(contigs[0], genome), 0);
    CHECK(result.readsMappedFinal >= 595);
    CHECK(result.meanDepth > 15.0);
    CHECK_EQ(result.mixedSites.size(), static_cast<std::size_t>(0));
    CHECK(baseWeight(30) > baseWeight(10));
}

TEST(variantNormalizationAndFormats) {
    const std::string ref = "GATTTTTCAGCAGCAGT";
    Variant del;
    del.type = VariantType::Deletion;
    del.pos = 5;   // një T e fshirë në mes të TTTTT
    del.ref = "T";
    leftNormalize(ref, del);
    CHECK_EQ(del.pos, 2);
    Variant ins;
    ins.type = VariantType::Insertion;
    ins.pos = 16;   // CAG e inseruar pas përsëritjes CAGCAGCAG (para T-së së fundit)
    ins.alt = "CAG";
    leftNormalize(ref, ins);
    CHECK_EQ(ins.pos, 7);   // zhvendoset në fillim të përsëritjes
    CHECK_EQ(ins.alt, std::string("CAG"));
    std::vector<Read> reference(1);
    reference[0].name = "chr";
    reference[0].seq = ref;
    del.chrom = ins.chrom = "chr";
    Variant snp;
    snp.chrom = "chr";
    snp.pos = 0;
    snp.ref = "G";
    snp.alt = "C";
    std::vector<Variant> variants{snp, del, ins};
    const std::string vcf = formatVariantsVcf(variants, reference, "test");
    CHECK(vcf.find("chr\t1\t.\tG\tC\t") != std::string::npos);
    CHECK(vcf.find("chr\t2\t.\tAT\tA\t") != std::string::npos);   // ankora A para fshirjes
    CHECK(vcf.find("chr\t7\t.\tT\tTCAG\t") != std::string::npos);   // ankora T para inserimit
    CHECK(writeTextFile(tempPath("v.tsv"), formatVariantsTsv(variants)));
    std::vector<Variant> loaded;
    std::string error;
    CHECK(loadVariantsTsv(tempPath("v.tsv"), loaded, error));
    CHECK_EQ(loaded.size(), variants.size());
    for (std::size_t i = 0; i < loaded.size() && i < variants.size(); ++i) {
        CHECK_EQ(loaded[i].pos, variants[i].pos);
        CHECK(loaded[i].type == variants[i].type);
        CHECK_EQ(loaded[i].ref, variants[i].ref);
        CHECK_EQ(loaded[i].alt, variants[i].alt);
    }
    VariantMetrics metrics;
    std::vector<Variant> called{snp, ins};
    compareVariants(variants, called, &reference, metrics);
    CHECK_EQ(metrics.tpAll, static_cast<std::size_t>(2));
    CHECK_EQ(metrics.truth, static_cast<std::size_t>(3));
}

TEST(evaluationMetrics) {
    Rng rng(13);
    std::vector<Read> truth(1);
    truth[0].name = "g";
    truth[0].seq = randomDna(rng, 50000);
    std::vector<Read> assembly(1);
    assembly[0].name = "c";
    assembly[0].seq = truth[0].seq;
    EvaluationParams params;
    EvaluationResult result;
    std::string error;
    CHECK(evaluateAssembly(truth, assembly, params, result, error));
    CHECK_EQ(result.editDistance, 0LL);
    CHECK(result.genomeFraction > 0.9999);
    CHECK_EQ(result.misassemblies, 0);
    // Contig në drejtimin e kundërt me 5 ndryshime.
    std::string edited = truth[0].seq;
    edited[1000] = edited[1000] == 'A' ? 'C' : 'A';
    edited[9000] = edited[9000] == 'A' ? 'C' : 'A';
    edited.erase(20000, 2);
    edited.insert(30000, "G");
    assembly[0].seq = reverseComplement(edited);
    CHECK(evaluateAssembly(truth, assembly, params, result, error));
    CHECK_EQ(result.editDistance, 5LL);
    CHECK_EQ(result.editDistanceEstimate, 5LL);
    CHECK_EQ(result.mismatches + result.insertions + result.deletions, static_cast<std::size_t>(5));
    // Contig kimerik: dy rajone larg njëri-tjetrit të bashkuara -> misassembly.
    assembly[0].seq = truth[0].seq.substr(0, 10000) + truth[0].seq.substr(30000, 10000);
    CHECK(evaluateAssembly(truth, assembly, params, result, error));
    CHECK_EQ(result.misassemblies, 1);
    CHECK(result.genomeFraction > 0.39 && result.genomeFraction < 0.41);
    CHECK_EQ(computeN50({100, 50, 30, 20}), static_cast<std::size_t>(100));
    CHECK_EQ(computeN50({40, 30, 20, 10}), static_cast<std::size_t>(30));
    CHECK_EQ(computeN50({40, 30, 20, 10}, 300), static_cast<std::size_t>(0));
}

TEST(simulatorProducesConsistentTruth) {
    SimulationParams sp;
    sp.seed = 31;
    sp.genomeLength = 20000;
    sp.coverage = 10;
    sp.snpRate = 0.002;
    sp.indelRate = 0.001;
    sp.duplicateRate = 0.05;
    sp.repeats = 3;
    sp.repeatLength = 500;
    SimulationOutput out;
    std::string error;
    CHECK(simulate(sp, out, error));
    long long delta = 0;
    for (const Variant& v : out.truthVariants)
        delta += static_cast<long long>(v.alt.size()) - static_cast<long long>(v.ref.size());
    CHECK_EQ(static_cast<long long>(out.genome.seq.size()), static_cast<long long>(out.reference.seq.size()) + delta);
    CHECK(out.truthVariants.size() > 40);
    CHECK(out.duplicates > 0);
    std::size_t bases = 0;
    for (std::size_t i = 0; i < out.reads.size(); ++i) {
        CHECK_EQ(out.reads[i].qual.size(), out.reads[i].seq.size());
        CHECK(out.readTruth[i].end <= static_cast<std::int64_t>(out.genome.seq.size()));
        bases += out.reads[i].seq.size();
    }
    const double coverage = static_cast<double>(bases) / static_cast<double>(out.genome.seq.size());
    CHECK(coverage > 9.0 && coverage < 11.5);
    // Variantet e vërteta janë në formë kanonike (të normalizuara majtas).
    for (const Variant& v : out.truthVariants) {
        Variant copy = v;
        leftNormalize(out.reference.seq, copy);
        CHECK_EQ(copy.pos, v.pos);
    }
    // Norma e gabimit e vlerësuar nga cilësitë është afër asaj të simuluar.
    SimulationParams noisy = sp;
    noisy.errorRate = 0.03;
    CHECK(simulate(noisy, out, error));
    double expected = 0.0;
    std::size_t n = 0;
    for (const Read& r : out.reads)
        for (char q : r.qual) {
            expected += std::pow(10.0, -static_cast<unsigned char>(q) / 10.0);
            ++n;
        }
    CHECK(std::abs(expected / static_cast<double>(n) - 0.03) < 0.006);
    CHECK(makeDirectories(tempPath("sim")));
    CHECK(writeSimulation(tempPath("sim"), sp, out, error));
    std::vector<Read> reloaded;
    LoadReport report;
    CHECK(loadSequences(tempPath("sim/reads.fastq"), reloaded, report));
    CHECK_EQ(reloaded.size(), out.reads.size());
}

struct PipelineOutcome {
    bool ok = false;
    AssemblyResult result;
    EvaluationResult evaluation;
};

PipelineOutcome runPipeline(const SimulationParams& sp, AssemblyParams params) {
    PipelineOutcome outcome;
    SimulationOutput sim;
    std::string error;
    if (!simulate(sp, sim, error)) return outcome;
    std::vector<Read> reference{sim.reference};
    if (!assemble(sim.reads, &reference, params, false, outcome.result, error)) {
        std::cerr << "  assemble: " << error << "\n";
        return outcome;
    }
    std::vector<Read> truth{sim.genome};
    std::vector<Read> contigs;
    for (std::size_t c = 0; c < outcome.result.contigs.size(); ++c) {
        Read r;
        r.name = outcome.result.contigNames[c];
        r.seq = outcome.result.contigs[c];
        contigs.push_back(r);
    }
    EvaluationParams evaluationParams;
    if (!evaluateAssembly(truth, contigs, evaluationParams, outcome.evaluation, error)) return outcome;
    compareVariants(sim.truthVariants, outcome.result.variants.variants, &reference, outcome.evaluation.variants);
    outcome.evaluation.hasVariants = true;
    outcome.ok = true;
    return outcome;
}

TEST(endToEndReconstruction) {
    SimulationParams sp;
    sp.seed = 41;
    sp.genomeLength = 30000;
    sp.coverage = 25;
    sp.errorRate = 0.01;
    AssemblyParams params;
    const PipelineOutcome outcome = runPipeline(sp, params);
    CHECK(outcome.ok);
    if (!outcome.ok) return;
    const EvaluationResult& e = outcome.evaluation;
    CHECK_EQ(outcome.result.contigs.size(), static_cast<std::size_t>(1));
    CHECK(e.genomeFraction > 0.995);
    CHECK(e.editDistance >= 0 && e.editDistance <= 30);
    CHECK_EQ(e.misassemblies, 0);
    CHECK(e.variants.recallFiltered >= 0.95);
    CHECK(e.variants.precisionFiltered >= 0.95);
    CHECK(outcome.result.stats.overlap.candidatePairs * 100 < outcome.result.stats.overlap.allPairs);
    CHECK(outcome.result.stats.readsIncorporated * 100 >= outcome.result.stats.readsInput * 99);
    CHECK(outcome.result.stats.duplicates > 0);
    // Layout-i greedy dhe hyrja pa cilësi japin gjithashtu rindërtim të saktë.
    params.layout = LayoutMode::Greedy;
    const PipelineOutcome greedy = runPipeline(sp, params);
    CHECK(greedy.ok && greedy.evaluation.genomeFraction > 0.99);
    CHECK(greedy.ok && greedy.evaluation.identity > 0.999);
    SimulationParams noQualities = sp;
    noQualities.qualities = false;
    const PipelineOutcome plain = runPipeline(noQualities, AssemblyParams());
    CHECK(plain.ok && plain.evaluation.genomeFraction > 0.99);
    CHECK(plain.ok && plain.evaluation.editDistance >= 0 && plain.evaluation.editDistance <= 60);
}

TEST(endToEndHeterozygousAndNoisy) {
    SimulationParams sp;
    sp.seed = 42;
    sp.genomeLength = 30000;
    sp.coverage = 30;
    sp.errorRate = 0.04;
    sp.snpRate = 0.002;
    sp.hetFraction = 0.3;
    const PipelineOutcome outcome = runPipeline(sp, AssemblyParams());
    CHECK(outcome.ok);
    if (!outcome.ok) return;
    CHECK(outcome.evaluation.genomeFraction > 0.99);
    CHECK(outcome.evaluation.identity > 0.999);
    CHECK(outcome.evaluation.variants.recallFiltered >= 0.9);
    CHECK(outcome.evaluation.variants.truthHet > 0);
    CHECK(outcome.evaluation.variants.tpHet * 10 >= outcome.evaluation.variants.truthHet * 8);
    CHECK(outcome.result.stats.estimatedErrorRate > 0.03 && outcome.result.stats.estimatedErrorRate < 0.05);
}

TEST(deterministicAcrossThreadCounts) {
    SimulationParams sp;
    sp.seed = 43;
    sp.genomeLength = 15000;
    sp.coverage = 20;
    AssemblyParams one;
    one.threads = 1;
    AssemblyParams many;
    many.threads = 8;
    const PipelineOutcome a = runPipeline(sp, one);
    const PipelineOutcome b = runPipeline(sp, many);
    CHECK(a.ok && b.ok);
    CHECK(a.result.contigs == b.result.contigs);
    CHECK_EQ(a.result.stats.overlap.accepted, b.result.stats.overlap.accepted);
    CHECK_EQ(a.result.variants.variants.size(), b.result.variants.variants.size());
}

TEST(sampleReadsFromRepository) {
    std::vector<Read> reads;
    LoadReport report;
    if (!loadSequences(gSourceDir + "/examples/sample_reads.fasta", reads, report)) {
        std::cerr << "  (examples/sample_reads.fasta nuk u gjet, testi kalohet)\n";
        return;
    }
    // Rindërtimi i pritur: pesë reads mbulojnë [0,80) [40,120) [80,160) [120,200) RC dhe [127,207).
    const std::string expected =
        "ATGCCCCAACTAAATACTACCGTATGGCCCACCATAATTACCCCCATACTCCTTACACTATTCCTCATCACCCAACTAAA"
        "AATATTAAACACAAACTACCACCTACCTCCCTCACCAAAGCCCATAAAAATAAAAAATTATAACAAACCCTGAGAACCAA"
        "AATGAACGAAAATCTGTTCGCTTCATTCATTGCCCCCACAATCCTAG";
    for (int k : {15, 5}) {
        AssemblyParams params;
        params.overlap.k = k;
        params.overlap.w = k < 11 ? 1 : 5;
        params.overlap.minOverlap = 30;
        params.overlap.maxErrorRate = 0.15;
        AssemblyResult result;
        std::string error;
        CHECK(assemble(reads, nullptr, params, false, result, error));
        CHECK_EQ(result.contigs.size(), static_cast<std::size_t>(1));
        if (result.contigs.size() == 1)
            CHECK(result.contigs[0] == expected || reverseComplement(result.contigs[0]) == expected);
        CHECK_EQ(result.stats.readsIncorporated, static_cast<std::size_t>(5));
    }
}

TEST(memoryAndJson) {
#if defined(__linux__) || defined(_WIN32)
    CHECK(peakMemoryBytes() > 0);
#endif
    CHECK_EQ(formatBytes(1536), std::string("1.50 KB"));
    std::ostringstream out;
    JsonWriter json(out);
    json.beginObject();
    json.field("a", 1).field("b", std::string("x\"y"));
    json.key("c").beginArray();
    json.value(1.5).value(true);
    json.endArray();
    json.endObject();
    const std::string text = out.str();
    CHECK(text.find("\"a\": 1") != std::string::npos);
    CHECK(text.find("\"b\": \"x\\\"y\"") != std::string::npos);
    CHECK(text.find("1.5") != std::string::npos);
    CHECK_EQ(std::count(text.begin(), text.end(), '{'), std::count(text.begin(), text.end(), '}'));
}

}  // namespace

int main(int argc, char** argv) {
    if (argc > 1) gSourceDir = argv[1];
    makeDirectories(gTempDir);
    const std::string filter = argc > 2 ? argv[2] : "";
    int failedTests = 0;
    int ran = 0;
    Timer total;
    for (const TestCase& test : registry()) {
        if (!filter.empty() && std::string(test.name).find(filter) == std::string::npos) continue;
        const int before = gFailures;
        Timer timer;
        test.body();
        ++ran;
        const bool passed = gFailures == before;
        if (!passed) ++failedTests;
        std::printf("[%s] %s (%.2f s)\n", passed ? " OK " : "FAIL", test.name, timer.seconds());
    }
    std::printf("\n%d teste, %d kontrolle, %d deshtime, %d teste te deshtuara (%.1f s)\n", ran, gChecks, gFailures,
                failedTests, total.seconds());
    return failedTests == 0 ? 0 : 1;
}
