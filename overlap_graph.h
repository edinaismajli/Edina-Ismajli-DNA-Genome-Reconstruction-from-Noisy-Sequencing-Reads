#ifndef OVERLAP_GRAPH_H
#define OVERLAP_GRAPH_H

// Gjenerimi i kandidatëve me indeksin e minimizer-ave (algoritmi a), verifikimi me DP
// në brez (algoritmi b) dhe grafi i mbivendosjeve (algoritmi c): çdo read ka dy nyje
// (forward = 2r, reverse-complement = 2r+1); çdo mbivendosje jep dy brinjë të drejtuara
// (brinja dhe binjakja e saj në drejtimin e kundërt), me peshë = gjatësia/cilësia.

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

struct OverlapParams {
    int k = 13;                    // gjatësia e k-mer-it
    int w = 5;                     // dritarja e minimizer-ave (1 = të gjithë k-mer-at)
    int minOverlap = 30;           // gjatësia minimale e mbivendosjes
    double maxErrorRate = 0.15;    // gabime / gjatësi e mbivendosjes (të dy reads kanë gabime)
    int minSharedMinimizers = 2;   // minimizer-a të përbashkët në të njëjtën diagonale
    std::size_t maxOccurrences = 0;  // 0 = prag automatik për k-mer-at e përsëritur
    int containmentFuzz = 3;       // varje <= fuzz konsiderohet përmbajtje
    int threads = 0;
    bool naive = false;            // true: krahasohen të gjitha çiftet (bazë O(n^2))
};

enum class OverlapKind : std::uint8_t {
    DovetailAB = 0,   // fundi i a mbivendoset me fillimin e b (b në orientimin rel)
    DovetailBA = 1,   // fundi i b mbivendoset me fillimin e a
    AInB = 2,         // a përmbahet në b
    BInA = 3          // b përmbahet në a
};

struct OverlapRecord {
    std::uint32_t a = 0;           // a < b
    std::uint32_t b = 0;
    std::uint8_t rel = 0;          // 0: b forward; 1: b reverse-complement
    OverlapKind kind = OverlapKind::DovetailAB;
    // Mbivendosje fundore ku njëri read del jashtë tjetrit me <= fuzz baza:
    // 0 = jo; 1 = a është pothuajse brenda b; 2 = b është pothuajse brenda a.
    std::uint8_t fuzzy = 0;
    std::int32_t aStart = 0, aEnd = 0;   // koordinata në a (forward)
    std::int32_t bStart = 0, bEnd = 0;   // koordinata në b të orientuar sipas rel
    std::int32_t errors = 0;
    std::int32_t score = 0;
    int length() const { return ((aEnd - aStart) + (bEnd - bStart)) / 2; }
    double identity() const {
        const int len = length();
        return len > 0 ? 1.0 - static_cast<double>(errors) / len : 0.0;
    }
};

struct OverlapStats {
    std::uint64_t seedHits = 0;            // hit-e minimizer-ash të përpunuara
    std::uint64_t candidatePairs = 0;      // krahasime DP (çift + orientim)
    std::uint64_t allPairs = 0;            // n(n-1) = çifte x 2 orientime (për krahasim)
    std::uint64_t dpCells = 0;
    std::uint64_t accepted = 0;
    std::uint64_t dovetails = 0;
    std::uint64_t containments = 0;
    std::uint64_t rejected = 0;
    std::size_t indexMinimizers = 0;
    std::size_t indexDistinct = 0;
    std::size_t indexMaxOccurrences = 0;
    std::size_t indexFilteredMinimizers = 0;
    std::size_t indexMemoryBytes = 0;
    double indexSeconds = 0.0;
    double overlapSeconds = 0.0;
};

// Gjen të gjitha mbivendosjet mes sekuencave të dhëna. Rezultati renditet sipas (a, b, rel).
void findOverlaps(const std::vector<const std::string*>& reads, const OverlapParams& params,
                  std::vector<OverlapRecord>& out, OverlapStats& stats);

struct GraphEdge {
    std::uint32_t to = 0;        // nyja e orientuar e synuar
    std::int32_t srcStart = 0;   // mbivendosja fillon këtu në burim (= zhvendosja e target-it)
    std::int32_t dstEnd = 0;     // mbivendosja mbaron këtu në target
    std::int32_t length = 0;
    std::int32_t errors = 0;
    std::int32_t score = 0;
    bool removed = false;
};

struct GraphStats {
    std::size_t nodes = 0;               // nyje të orientuara aktive
    std::size_t edges = 0;               // brinjë aktive (çdo mbivendosje numërohet dy herë)
    std::size_t initialEdges = 0;
    std::size_t transitiveRemoved = 0;
    std::size_t weakRemoved = 0;
    std::size_t tipReadsRemoved = 0;
    std::size_t bubbleReadsRemoved = 0;
    std::size_t branchNodes = 0;         // nyje me më shumë se një pasardhës (përsëritje/paqartësi)
    std::size_t isolatedReads = 0;       // reads pa asnjë mbivendosje
};

struct PathStep {
    std::uint32_t node = 0;     // nyja e orientuar
    std::int32_t srcStart = 0;  // për hapin i > 0: zhvendosja në read-in e mëparshëm
    std::int32_t dstEnd = 0;    // për hapin i > 0: ku mbaron mbivendosja në këtë read
    std::int32_t length = 0;    // gjatësia e mbivendosjes me read-in e mëparshëm
    std::int32_t errors = 0;
};

class OverlapGraph {
public:
    // active[r] = false për reads e përmbajtura/dyfishta që nuk hyjnë në graf.
    void build(const std::vector<std::uint32_t>& readLengths, const std::vector<OverlapRecord>& records,
               const std::vector<bool>& active);
    void transitiveReduction(int fuzz);
    // Flluska të vogla X -> {A, B} -> Y (zakonisht A brenda B, por mbivendosja A-B nuk u gjet):
    // hiqet read-i më i shkurtër. Kthen numrin e reads të hequra.
    std::size_t popBubbles();
    void removeTips(int maxTipReads);
    void dropWeakEdges(double ratio);
    void countBranches();

    std::vector<std::vector<PathStep>> unitigPaths() const;
    // Montim greedy: mbivendosjet renditen sipas rezultatit dhe pranohen nëse të dy skajet
    // janë të lira dhe reads janë në komponentë të ndryshëm (union-find, pa cikle).
    static std::vector<std::vector<PathStep>> greedyPaths(const std::vector<std::uint32_t>& readLengths,
                                                          const std::vector<OverlapRecord>& records,
                                                          const std::vector<bool>& active);

    std::size_t outDegree(std::uint32_t node) const;
    std::size_t inDegree(std::uint32_t node) const { return outDegree(node ^ 1u); }
    const std::vector<GraphEdge>& edgesOf(std::uint32_t node) const { return out_[node]; }
    bool nodeAlive(std::uint32_t node) const { return alive_[node >> 1]; }
    std::size_t nodeCount() const { return out_.size(); }
    const GraphStats& stats() const { return stats_; }
    void refreshStats();
    std::size_t memoryBytes() const;

private:
    void removeEdgePair(std::uint32_t from, std::size_t edgeIndex);
    std::vector<std::vector<GraphEdge>> out_;
    std::vector<std::uint32_t> lengths_;
    std::vector<bool> alive_;
    GraphStats stats_;
};

#endif
