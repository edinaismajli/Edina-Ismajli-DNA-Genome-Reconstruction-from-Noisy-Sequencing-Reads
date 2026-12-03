#ifndef ASSEMBLER_H
#define ASSEMBLER_H

// Rrjedha e plotë e rindërtimit (kërkesa 1-6):
//  1. filtrimi i reads dhe heqja e dublikatave (edhe ato në reverse-complement);
//  2. indeksi i minimizer-ave + kandidatët + verifikimi me DP në brez;
//  3. grafi i mbivendosjeve: përmbajtjet, reduktimi tranzitiv, majat, brinjët e dobëta;
//  4. layout: unitig-e (rrugë pa degëzime) ose greedy (union-find);
//  5. konsensus i peshuar me cilësi (polim) dhe mbështetja për çdo bazë;
//  6. variantet ndaj reference-s (nëse jepet).

#include "consensus.h"
#include "overlap_graph.h"
#include "read_parser.h"
#include "stats.h"
#include "variants.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

enum class LayoutMode { Unitig, Greedy };

struct AssemblyParams {
    OverlapParams overlap;
    ConsensusParams consensus;
    VariantParams variants;
    LayoutMode layout = LayoutMode::Unitig;
    int minReadLength = 0;        // 0 = automatik: max(k + w, minOverlap)
    int minContigReads = 2;       // contigs me më pak reads hidhen (përveç kur ka vetëm një read)
    int minContigLength = 0;
    int maxTipReads = 2;          // degë pa dalje me <= kaq reads hiqen
    double weakEdgeRatio = 0.7;   // brinjë < ratio x më e gjata nga e njëjta nyje hiqen (0 = jo)
    int transitiveFuzz = 0;       // 0 = automatik (sipas gjatësisë dhe normës së gabimit)
    bool removeDuplicates = true;
    int threads = 0;
    // Zgjedhja automatike e parametrave (sfida d): nga cilësitë FASTQ vlerësohet norma e
    // gabimit e dhe zgjidhen k, w dhe error_rate që nuk i ka dhënë përdoruesi.
    bool autoParams = true;
    bool userK = false, userW = false, userErrorRate = false;
};

struct AssemblyStats {
    std::size_t readsInput = 0;
    std::size_t readsTooShort = 0;
    std::size_t duplicates = 0;
    std::size_t readsUnique = 0;
    std::size_t contained = 0;
    std::size_t readsInGraph = 0;
    std::size_t readsInLayout = 0;     // reads në rrugët e contigs finale
    std::size_t readsMapped = 0;       // reads të hartëzuara në contigs finale
    std::size_t readsIncorporated = 0; // >= 50% e read-it rreshtohet në contigs finale
    std::size_t inputBases = 0;
    double meanReadLength = 0.0;
    bool hasQualities = false;
    double estimatedErrorRate = -1.0;   // nga cilësitë (mesatarja e 10^(-Q/10)); -1 = s'ka cilësi
    bool autoApplied = false;

    OverlapStats overlap;
    double meanOverlapLength = 0.0;
    double meanOverlapIdentity = 0.0;    // cilësia mesatare e mbivendosjeve të pranuara
    std::size_t layoutEdges = 0;
    double meanLayoutOverlapLength = 0.0;
    double meanLayoutOverlapIdentity = 0.0;

    GraphStats graph;
    std::size_t graphMemoryBytes = 0;

    std::size_t contigs = 0;
    std::size_t droppedContigs = 0;
    std::size_t totalLength = 0;
    std::size_t longestContig = 0;
    std::size_t n50 = 0;

    std::size_t corrections = 0;   // ndryshime të konsensusit ndaj draft-it (të gjitha raundet)
    std::size_t mixedSites = 0;

    std::vector<StageTime> stages;
    double totalSeconds = 0.0;
    std::size_t peakMemory = 0;
};

struct AssemblyResult {
    OverlapParams overlapParams;              // parametrat e përdorur realisht (pas zgjedhjes automatike)
    std::vector<std::string> contigs;
    std::vector<std::string> contigNames;
    std::vector<std::size_t> contigReads;     // reads në layout për çdo contig
    PolishResult polish;
    bool hasVariants = false;
    VariantReport variants;
    std::vector<OverlapRecord> overlaps;      // ruhen vetëm nëse kërkohen
    OverlapGraph graph;
    std::vector<std::uint32_t> uniqueIds;     // indekset (në input) e reads unike
    AssemblyStats stats;
};

bool assemble(const std::vector<Read>& reads, const std::vector<Read>* reference, const AssemblyParams& params,
              bool keepOverlaps, AssemblyResult& result, std::string& error);

std::size_t computeN50(std::vector<std::size_t> lengths, std::size_t genomeSize = 0);

// Raporti i lexueshëm (shqip, pa diakritikë për konsolën) dhe JSON.
std::string formatReport(const AssemblyResult& result, const AssemblyParams& params, const std::string& input);
void writeStatsJson(std::ostream& out, const AssemblyResult& result, const AssemblyParams& params,
                    const std::string& input);
std::string formatGfa(const AssemblyResult& result, const std::vector<Read>& reads);
std::string formatMixedSites(const AssemblyResult& result);

#endif
