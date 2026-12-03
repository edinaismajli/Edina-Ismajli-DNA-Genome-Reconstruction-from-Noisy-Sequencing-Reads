#ifndef SIMULATOR_H
#define SIMULATOR_H

// Gjeneratori i të dhënave për testim dhe eksperimente (kërkesa 7, input d):
// gjenom reference (i rastësishëm me përsëritje, ose nga një skedar si human_data.txt),
// gjenomi "i panjohur" = reference + mutacione (SNP, INS, DEL; opsionalisht SNP
// heterozigote), dhe reads me gabime sekuencimi, indel-e, reverse-complement,
// dublikata, mbulim të ndryshueshëm dhe cilësi Phred. Ruhet edhe e vërteta (truth).

#include "read_parser.h"
#include "variants.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

struct SimulationParams {
    std::uint64_t seed = 42;
    std::string referencePath;               // bosh = gjenom i rastësishëm
    std::string referenceSelect = "longest"; // longest | first | all | index:N
    std::size_t genomeLength = 50000;
    double gcContent = 0.5;
    int repeats = 0;                 // kopje të një sekuence të përsëritur
    int repeatLength = 1000;
    double repeatDivergence = 0.0;   // pjesa e bazave të ndryshuara në çdo kopje
    double snpRate = 0.001;          // mutacione për bazë të reference-s
    double indelRate = 0.0002;
    int maxIndel = 5;
    double hetFraction = 0.0;        // pjesa e SNP-ve që gjenden vetëm në gjysmën e reads
    double coverage = 30.0;
    std::size_t readCount = 0;       // > 0: numri i reads (anashkalon coverage)
    int readLength = 150;
    int readLengthSd = 30;
    int minReadLength = 60;
    int maxReadLength = 0;           // 0 = 3 x readLength
    double errorRate = 0.01;         // gabime sekuencimi për bazë
    double errorIndelFraction = 0.3; // pjesa e gabimeve që janë inserime/fshirje
    double rcFraction = 0.5;
    double duplicateRate = 0.02;
    double coverageVariation = 0.5;  // shumëzuesi i mbulimit në [1 - v, 1 + v] për çdo segment
    int coverageSegment = 2000;
    double nRate = 0.0;              // baza të panjohura 'N' në reads
    bool qualities = true;
};

struct ReadTruth {
    int haplotype = 1;
    std::int64_t start = 0;   // në gjenomin e vërtetë (0-based)
    std::int64_t end = 0;
    bool reverse = false;
    std::int64_t duplicateOf = -1;
    int substitutions = 0, insertions = 0, deletions = 0;
};

struct SimulationOutput {
    Read reference;
    Read genome;     // haplotipi 1 = sekuenca "origjinale" për vlerësim
    Read genome2;    // haplotipi 2 (vetëm nëse ka SNP heterozigote)
    std::vector<Read> reads;
    std::vector<ReadTruth> readTruth;
    std::vector<Variant> truthVariants;   // në koordinatat e reference-s, të normalizuara majtas
    std::size_t errorBases = 0;
    std::size_t duplicates = 0;
    std::string referenceSource;
};

bool simulate(const SimulationParams& params, SimulationOutput& out, std::string& error);
bool writeSimulation(const std::string& directory, const SimulationParams& params, const SimulationOutput& out,
                     std::string& error);

// Krijon direktorinë (edhe prindërit) nëse mungon.
bool makeDirectories(const std::string& path);

#endif
