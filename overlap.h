#ifndef OVERLAP_H
#define OVERLAP_H

// Algoritmet e krahasimit të përafërt të stringjeve (kërkesa 5, algoritmi b):
//  - overlapAlign: programim dinamik "overlap/semi-global" me skajet e lira, brenda një
//    brezi diagonalesh (banded), me ndalim të hershëm kur gabimet kalojnë kufirin;
//  - alignBanded: edit distance me traceback (query global, reference me skaje opsionale
//    të lira), për hartëzimin e reads dhe krahasimin e contigs me reference-n;
//  - editDistanceLV: edit distance i saktë Landau-Vishkin O((n+m)D) për vlerësim;
//  - editDistance: DP klasike O(nm), mbahet si bazë krahasimi dhe për testet.

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

// Rezultati i një mbivendosjeje q (query) me t (target i orientuar).
// Rrjedha fillon në kufirin e parë (qStart == 0 ose tStart == 0) dhe mbaron në
// kufirin e fundit (qEnd == |q| ose tEnd == |t|).
struct OverlapAlignment {
    bool found = false;
    int qStart = 0, qEnd = 0;
    int tStart = 0, tEnd = 0;
    int errors = 0;          // zëvendësime + inserime + fshirje në rrugën e zgjedhur
    int score = 0;           // +1 përputhje, -1 për çdo gabim
    std::uint64_t cells = 0; // qeliza DP të llogaritura
    int length() const { return ((qEnd - qStart) + (tEnd - tStart)) / 2; }
    double identity() const {
        const int len = length();
        return len > 0 ? 1.0 - static_cast<double>(errors) / len : 0.0;
    }
};

// Diagonalja d = j - i (indeksi në t minus indeksi në q). Për DP të plotë:
// diagLo = -|q|, diagHi = |t|. maxErrors < 0 do të thotë pa ndalim të hershëm.
OverlapAlignment overlapAlign(const std::string& q, const std::string& t, int diagLo, int diagHi,
                              int maxErrors);

// Operacionet e një rreshtimi: 'M' përputhje, 'X' zëvendësim,
// 'I' bazë në query që mungon në reference, 'D' bazë në reference që mungon në query.
struct Alignment {
    bool ok = false;
    int refStart = 0;   // pozicioni në reference ku fillon rreshtimi
    int refEnd = 0;     // pozicioni pas bazës së fundit të reference-s në rreshtim
    int cost = 0;       // edit distance i rreshtimit
    std::uint64_t cells = 0;
    std::string ops;
    int matches() const;
};

// Rreshtim i query-t të plotë me ref brenda brezit [diagLo, diagHi] (d = j - i).
// freeRefStart/freeRefEnd: bazat e reference-s para/pas rreshtimit nuk kushtojnë.
// Zbrazëtitë (gaps) vendosen sa më majtas (preferohet diagonalja në traceback).
Alignment alignBanded(const char* query, int m, const char* ref, int n, int diagLo, int diagHi,
                      bool freeRefStart, bool freeRefEnd);

inline Alignment alignBanded(const std::string& query, const std::string& ref, int diagLo,
                             int diagHi, bool freeRefStart, bool freeRefEnd) {
    return alignBanded(query.data(), static_cast<int>(query.size()), ref.data(),
                       static_cast<int>(ref.size()), diagLo, diagHi, freeRefStart, freeRefEnd);
}

// Rreshtim global (Needleman-Wunsch me kosto njësie) me brez automatik.
Alignment alignGlobal(const std::string& a, const std::string& b, int extraBand = 64);

// Rreshtim global me gap afin (Gotoh): zëvendësim 4, hapje gap 4, zgjatje 2 për bazë.
// Me kosto njësie një fshirje 4-bazëshe dhe tri fshirje të vogla kanë të njëjtën kosto;
// gap-i afin zgjedh paraqitjen biologjikisht të arsyeshme (një ngjarje e vetme).
// Përdoret për rreshtimin contig -> reference, nga i cili nxirren variantet.
Alignment alignGlobalAffine(const std::string& a, const std::string& b, int extraBand = 16);

// Rreshtim me pikë (+1 përputhje, -1 gabim) dhe traceback:
//  - Overlap: fillon në kufirin e parë (i == 0 ose j == 0) dhe mbaron në kufirin e
//    fundit (i == |q| ose j == |t|); përdoret për hartëzimin e reads në contigs,
//    sepse read-i mund të dalë jashtë skajit të contig-ut;
//  - Extension: fillon te (0, 0) dhe mbaron kudo ku pikët janë maksimale (me X-drop);
//    përdoret për zgjatjen e skajeve të një rreshtimi të gjatë.
enum class EndMode { Overlap, Extension };

struct ScoredAlignment {
    bool ok = false;
    int qStart = 0, qEnd = 0;
    int tStart = 0, tEnd = 0;
    int score = 0;
    int errors = 0;
    std::uint64_t cells = 0;
    std::string ops;   // M/X/I/D si te Alignment
};

// Pikët: +1 për përputhje, -mismatchPenalty për zëvendësim, -gapPenalty për çdo bazë gap.
// Kujdes: me +1/-1/-1 rreshtimi i dy sekuencave të rastësishme ka pikë mesatare pozitive
// (kur lejohen gap-et), ndaj zgjatja (Extension) përdor penalitete më të forta (p.sh. 3/3).
ScoredAlignment alignScored(const char* q, int m, const char* t, int n, int diagLo, int diagHi,
                            EndMode mode, int xDrop = 60, int mismatchPenalty = 1, int gapPenalty = 1);

// Edit distance i saktë (Levenshtein) me algoritmin Landau-Vishkin / Ukkonen.
// Kthen -1 nëse distanca është më e madhe se maxDistance.
long long editDistanceLV(const std::string& a, const std::string& b, long long maxDistance);

// DP klasike O(|a||b|) me dy rreshta.
int editDistance(const std::string& first, const std::string& second);

#endif
