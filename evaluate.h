#ifndef EVALUATE_H
#define EVALUATE_H

// Vlerësimi i rindërtimit ndaj sekuencës origjinale të njohur (metrikat e detyrës):
// saktësia (identiteti i rreshtimit), edit distance, pjesa e gjenomit e rindërtuar,
// gabimet e montimit (misassemblies), N50 dhe saktësia e varianteve (precision/recall/F1).

#include "mapper.h"
#include "read_parser.h"
#include "variants.h"

#include <cstddef>
#include <cstdint>
#include <ostream>
#include <string>
#include <vector>

struct EvaluationParams {
    long long maxExactEditDistance = 20000;   // mbi këtë kufi edit distance vetëm vlerësohet
    int misassemblyDistance = 1000;           // kërcim > kaq baza në reference = misassembly
    int threads = 0;
    MapperParams mapper;
};

struct VariantMetrics {
    std::size_t truth = 0;
    std::size_t truthHet = 0;
    std::size_t called = 0;          // të gjitha thirrjet
    std::size_t calledFiltered = 0;  // PASS + Mixed
    std::size_t tpAll = 0;
    std::size_t tpFiltered = 0;
    std::size_t tpHet = 0;           // SNP heterozigote të gjetura (në çdo filtër)
    std::size_t truthSnp = 0, truthIndel = 0, tpSnp = 0, tpIndel = 0;   // për thirrjet PASS + Mixed
    double precisionAll = 0, recallAll = 0, f1All = 0;
    double precisionFiltered = 0, recallFiltered = 0, f1Filtered = 0;
};

struct EvaluationResult {
    std::size_t truthLength = 0;
    std::size_t contigs = 0;
    std::size_t assemblyLength = 0;
    std::size_t longest = 0;
    std::size_t n50 = 0;
    std::size_t ng50 = 0;
    std::size_t unalignedContigs = 0;
    std::size_t unalignedBases = 0;
    std::size_t truthCovered = 0;
    double genomeFraction = 0.0;
    std::size_t alignedColumns = 0;
    std::size_t matches = 0;
    std::size_t mismatches = 0;
    std::size_t insertions = 0;
    std::size_t deletions = 0;
    double identity = 0.0;            // përputhje / kolona të rreshtuara
    long long editDistance = -1;      // i saktë (Landau-Vishkin) mes rindërtimit të renditur dhe origjinalit
    long long editDistanceEstimate = 0;   // nga blloqet e rreshtimit (+ pjesët që mungojnë)
    double accuracy = 0.0;            // 1 - ED / |origjinali|
    int misassemblies = 0;
    int relocations = 0;
    int inversions = 0;
    int translocations = 0;
    bool hasVariants = false;
    VariantMetrics variants;
    double seconds = 0.0;
};

bool evaluateAssembly(const std::vector<Read>& truth, const std::vector<Read>& assembly,
                      const EvaluationParams& params, EvaluationResult& result, std::string& error);

// Krahasimi i varianteve: përputhje e saktë (kromozomi, pozicioni, tipi, REF, ALT)
// pas normalizimit majtas (nëse jepet reference-a).
void compareVariants(const std::vector<Variant>& truth, const std::vector<Variant>& called,
                     const std::vector<Read>* reference, VariantMetrics& metrics);

std::string formatEvaluation(const EvaluationResult& result);
void writeEvaluationJson(std::ostream& out, const EvaluationResult& result);

#endif
