#ifndef MAPPER_H
#define MAPPER_H

// Hartëzimi i sekuencave në një bashkësi target-esh (contigs ose reference) me
// minimizer-a: (1) reads të shkurtra -> grupim i diagonaleve + DP në brez;
// (2) sekuenca të gjata (contig -> reference) -> zinxhirë anchor-ash (chaining me
// programim dinamik, si te minimap2) + rreshtim copë-copë mes anchor-ave.

#include "kmer_index.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

struct MapperParams {
    int k = 15;
    int w = 5;
    double maxErrorRate = 0.15;   // gabime / gjatësi e rreshtuar për reads
    int minAnchors = 2;           // minimizer-a të përbashkët për një vendosje
    int maxCandidates = 4;        // vendosje kandidate që rreshtohen për çdo read
    int maxGap = 5000;            // zbrazëtira maksimale mes dy anchor-ave në zinxhir
    int chainLookback = 64;
    int minChainAnchors = 3;
    double minChainScore = 40.0;
    int flankBand = 64;           // brezi për zgjatjen e skajeve
    int maxFlank = 20000;
};

struct ReadHit {
    bool mapped = false;
    std::uint32_t target = 0;
    bool reverse = false;     // read-i u rreshtua si reverse-complement
    int qStart = 0, qEnd = 0; // koordinata në read-in e orientuar
    int tStart = 0, tEnd = 0;
    int score = 0;
    int errors = 0;
    int secondScore = -1;     // pikët e vendosjes alternative më të mirë (-1 = s'ka)
    std::string ops;          // M/X/I/D
};

struct AlignmentBlock {
    std::uint32_t target = 0;
    bool reverse = false;     // query u rreshtua si reverse-complement
    int qStart = 0, qEnd = 0; // koordinata në query-n e orientuar
    int tStart = 0, tEnd = 0;
    int matches = 0;
    int cost = 0;             // zëvendësime + baza të inseruara + baza të fshira
    int anchors = 0;
    double chainScore = 0.0;
    std::string ops;
    // Koordinatat në query-n forward (për renditjen e blloqeve të një contig-u).
    int forwardStart(int queryLength) const { return reverse ? queryLength - qEnd : qStart; }
    int forwardEnd(int queryLength) const { return reverse ? queryLength - qStart : qEnd; }
};

class SequenceMapper {
public:
    void build(const std::vector<const std::string*>& targets, const MapperParams& params, int threads);
    bool mapRead(const std::string& read, ReadHit& hit, std::uint64_t* cells = nullptr) const;
    std::vector<AlignmentBlock> alignLong(const std::string& query, std::uint64_t* cells = nullptr) const;
    std::size_t memoryBytes() const { return index_.memoryBytes(); }
    const MapperParams& params() const { return params_; }
    std::size_t targetCount() const { return targets_.size(); }

private:
    MinimizerIndex index_;
    std::vector<const std::string*> targets_;
    MapperParams params_;
};

#endif
