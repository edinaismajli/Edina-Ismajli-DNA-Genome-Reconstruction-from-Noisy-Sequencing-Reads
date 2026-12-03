#ifndef KMER_INDEX_H
#define KMER_INDEX_H

// Indeksimi me k-mer hashing: minimizer-at kanonikë (w, k) dhe një indeks i invertuar
// hash -> lista e (read, pozicion, drejtim). Përdoret për gjenerimin e kandidatëve
// (kërkesa 2, algoritmi a) dhe për hartëzimin e reads në contigs.

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

struct Minimizer {
    std::uint64_t hash = 0;   // hash i k-mer-it kanonik (min(forward, reverse-complement))
    std::uint32_t pos = 0;    // pozicioni i fillimit të k-mer-it në sekuencë
    std::uint8_t strand = 0;  // 0: forward është kanonik; 1: reverse-complement është kanonik
};

// Llogarit minimizer-at kanonikë: në çdo dritare me w k-mer-a të njëpasnjëshëm ruhet
// k-mer-i me hash-in më të vogël. K-mer-at me 'N' anashkalohen. 1 <= k <= 31, w >= 1.
void computeMinimizers(const std::string& seq, int k, int w, std::vector<Minimizer>& out);

class MinimizerIndex {
public:
    struct Hit {
        std::uint32_t id;      // indeksi i sekuencës
        std::uint32_t pos;     // pozicioni i k-mer-it
        std::uint8_t strand;   // drejtimi kanonik i k-mer-it në atë sekuencë
    };

    // maxOccurrences = 0: pragu llogaritet automatikisht nga shpërndarja e frekuencave.
    void build(const std::vector<const std::string*>& sequences, int k, int w, int threads,
               std::size_t maxOccurrences = 0, std::size_t minAutoThreshold = 32);

    // Kthen numrin e hit-eve dhe i shkruan në [begin, end). Bosh nëse hash-i mungon
    // ose është filtruar si i përsëritur (frekuencë > maxOccurrences).
    std::size_t find(std::uint64_t hash, const std::uint64_t** begin,
                     const std::uint64_t** end) const;

    static Hit unpack(std::uint64_t packed) {
        Hit hit;
        hit.id = static_cast<std::uint32_t>(packed >> 32);
        hit.pos = static_cast<std::uint32_t>((packed >> 1) & 0x7FFFFFFFu);
        hit.strand = static_cast<std::uint8_t>(packed & 1u);
        return hit;
    }

    int k() const { return k_; }
    int w() const { return w_; }
    std::size_t maxOccurrences() const { return maxOcc_; }
    std::size_t totalMinimizers() const { return totalEntries_; }
    std::size_t distinctMinimizers() const { return keys_.size(); }
    std::size_t filteredMinimizers() const { return filteredKeys_; }
    std::size_t filteredOccurrences() const { return filteredEntries_; }
    std::size_t memoryBytes() const;

private:
    int k_ = 15;
    int w_ = 5;
    std::size_t maxOcc_ = 0;
    std::size_t totalEntries_ = 0;
    std::size_t filteredKeys_ = 0;
    std::size_t filteredEntries_ = 0;
    std::vector<std::uint64_t> keys_;      // hash-et unike, të renditura
    std::vector<std::uint64_t> offsets_;   // keys_.size()+1 kufij në entries_
    std::vector<std::uint64_t> entries_;   // (id << 32) | (pos << 1) | strand
    std::vector<std::uint32_t> table_;     // tabelë hash me adresim të hapur -> indeks në keys_
    std::uint64_t tableMask_ = 0;
};

#endif
