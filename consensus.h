#ifndef CONSENSUS_H
#define CONSENSUS_H

// Korrigjimi i gabimeve me konsensus (algoritmi e): reads hartëzohen në contigs,
// ndërtohet pileup (A, C, G, T, fshirje + inserime) dhe zgjidhet aleli me peshën
// më të madhe. Me cilësi Phred pesha e një baze është log10(3(1-e)/e), që është
// raporti i përgjasisë (likelihood) nën gabime të pavarura; pa cilësi pesha = 1.

#include "mapper.h"
#include "read_parser.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

struct ConsensusParams {
    bool useQualities = true;
    int rounds = 2;                   // raunde polimi (hartëzim + konsensus)
    double mixedMinFraction = 0.25;   // aleli i dytë >= kjo pjesë e reads -> vend i përzier
    int mixedMinCount = 3;
    int threads = 0;
    MapperParams mapper;
};

struct SiteSupport {
    std::uint16_t depth = 0;     // reads (pa dublikata) që mbulojnë bazën
    std::uint16_t support = 0;   // reads që kanë të njëjtën bazë si konsensusi
    std::uint16_t altCount = 0;  // reads me alelin e dytë
    std::uint16_t insertionsBefore = 0;  // reads me inserim menjëherë para kësaj baze
    char alt = 0;                // aleli i dytë: 'A','C','G','T','-' (fshirje) ose 0
};

struct MixedSite {
    std::uint32_t contig = 0;
    std::int32_t pos = 0;        // pozicioni në contig (0-based)
    char base = 'N';
    char alt = 'N';
    int depth = 0;
    int support = 0;
    int altCount = 0;
};

struct PolishRound {
    std::size_t readsMapped = 0;
    std::size_t substitutions = 0;
    std::size_t insertions = 0;    // baza të shtuara
    std::size_t deletions = 0;     // baza të hequra
    double seconds = 0.0;
};

struct PolishResult {
    std::vector<PolishRound> rounds;
    std::vector<std::vector<SiteSupport>> support;   // për çdo contig final, për çdo bazë
    std::vector<MixedSite> mixedSites;
    std::vector<int> readContig;      // contig-u ku u vendos read-i në kalimin final (-1 = jo)
    std::vector<char> readIncorporated;  // 1 nëse >= 50% e read-it rreshtohet në contigs finale
    std::size_t readsMappedFinal = 0;
    std::size_t readsIncorporated = 0;
    double meanReadIdentity = 0.0;   // identiteti mesatar i reads të hartëzuara
    double meanDepth = 0.0;          // mbulimi mesatar i contigs finale
    std::size_t lowCoverageBases = 0;  // baza me mbulim < 3
    std::uint64_t dpCells = 0;
    double seconds = 0.0;
    std::size_t mapperMemoryBytes = 0;
};

// Polish-on contigs-at në vend. reads: të gjitha reads; useForConsensus[i] = false për
// dublikatat (ato hartëzohen vetëm për metrikën e reads të përfshira).
void polishContigs(std::vector<std::string>& contigs, const std::vector<const Read*>& reads,
                   const std::vector<char>& useForConsensus, const ConsensusParams& params,
                   PolishResult& result);

// Pesha e një baze me cilësi Phred q (e përdorur edhe në teste).
float baseWeight(int phred);

#endif
