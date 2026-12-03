#ifndef DNA_UTILS_H
#define DNA_UTILS_H

// Funksione bazë për sekuencat e ADN-së: kodimi 2-bitësh, reverse-complement,
// normalizimi, hash-i, gjeneratori i numrave të rastësishëm dhe paralelizimi.

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>

// Tabela e kodimit 2-bitësh: A=0, C=1, G=2, T=3; çdo karakter tjetër = 4 (N).
struct BaseCodeTable {
    std::uint8_t code[256];
    constexpr BaseCodeTable() : code() {
        for (int i = 0; i < 256; ++i) code[i] = 4;
        code[static_cast<unsigned char>('A')] = 0;
        code[static_cast<unsigned char>('C')] = 1;
        code[static_cast<unsigned char>('G')] = 2;
        code[static_cast<unsigned char>('T')] = 3;
        code[static_cast<unsigned char>('a')] = 0;
        code[static_cast<unsigned char>('c')] = 1;
        code[static_cast<unsigned char>('g')] = 2;
        code[static_cast<unsigned char>('t')] = 3;
    }
};

inline constexpr BaseCodeTable kBaseCodes{};

inline int baseCode(char base) {
    return kBaseCodes.code[static_cast<unsigned char>(base)];
}

inline char codeToBase(int code) {
    return "ACGTN"[(code >= 0 && code <= 3) ? code : 4];
}

char complementBase(char base);

// Normalizon një karakter: kthen 'A','C','G','T','N' ose 0 kur karakteri nuk është bazë.
char normalizeBaseChar(char raw);
// Kthen sekuencën me shkronja të mëdha: A/C/G/T ruhen, U -> T, kodet IUPAC -> N,
// karakteret e tjera (hapësira, shifra, '-') hiqen. "removed" numëron të hequrat.
std::string normalizeSequence(const std::string& text, std::size_t* removed = nullptr);

// Emri i vjetër i funksionit (ruhet për përputhshmëri me versionin e parë).
inline std::string normalizeRead(const std::string& text) { return normalizeSequence(text); }

std::string reverseComplement(const std::string& sequence);

// Hash i kthyeshëm (bijektiv) për vlerat me 2k bit (si te minimap2).
std::uint64_t hash64(std::uint64_t key, std::uint64_t mask);

// Hash 64-bitësh për stringje (FNV-1a + përzierje splitmix).
std::uint64_t hashBytes(const char* data, std::size_t length, std::uint64_t seed = 0);

std::uint64_t splitMix64(std::uint64_t& state);

// Gjenerator xoshiro256**: i njëjti seed jep të njëjtat të dhëna në Linux dhe Windows
// (shpërndarjet e std:: ndryshojnë mes kompajlerëve, ndaj nuk përdoren).
class Rng {
public:
    explicit Rng(std::uint64_t seed = 1);
    std::uint64_t next();
    std::uint64_t below(std::uint64_t bound);   // uniform në [0, bound)
    double uniform();                           // uniform në [0, 1)
    bool chance(double probability);
    double normal();                            // N(0, 1), Box-Muller
private:
    std::uint64_t state_[4];
    bool hasSpare_ = false;
    double spare_ = 0.0;
};

// Numri i thread-eve: <= 0 do të thotë "sa bërthama ka kompjuteri".
int resolveThreadCount(int requested);

// Ekzekuton body(i, thread) për i = 0..count-1 me ndarje dinamike të punës.
// Rezultatet duhet të shkruhen sipas indeksit i, kështu dalja nuk varet nga thread-et.
void parallelFor(std::size_t count, int threads,
                 const std::function<void(std::size_t, int)>& body);

#endif
