#ifndef VARIANTS_H
#define VARIANTS_H

// Zbulimi i mutacioneve/variacioneve (kërkesa 6, algoritmi e): contigs e polira
// rreshtohen me reference-n; çdo zëvendësim (SNP), inserim (INS) ose fshirje (DEL)
// në rreshtim bëhet variant kandidat. Mbështetja nga reads (pileup-i final) dallon
// mutacionet e vërteta (pothuajse të gjitha reads e kanë) nga zhurma e sekuencimit.

#include "consensus.h"
#include "mapper.h"
#include "read_parser.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

enum class VariantType { SNP, Insertion, Deletion };

const char* variantTypeName(VariantType type);

struct Variant {
    std::int32_t refIndex = 0;   // indeksi i sekuencës reference
    std::string chrom;           // emri i sekuencës reference
    // Pozicioni 0-based: SNP/DEL = baza e parë e prekur; INS = inserimi bëhet para kësaj baze.
    std::int32_t pos = 0;
    VariantType type = VariantType::SNP;
    std::string ref;             // aleli në reference ("" për INS)
    std::string alt;             // aleli në rindërtim ("" për DEL)
    std::string contig;
    std::int32_t contigPos = -1;
    int depth = 0;               // reads që mbulojnë vendin
    int support = 0;             // reads që mbështesin alelin e rindërtimit
    double fraction = 0.0;       // support / depth
    std::string filter = "PASS"; // PASS, LowDepth, LowSupport, Mixed
};

struct VariantParams {
    int minDepth = 3;
    double passFraction = 0.7;    // >= kjo pjesë e reads -> PASS
    double mixedFraction = 0.3;   // [mixed, pass) -> Mixed; më pak -> LowSupport
    int threads = 0;
    MapperParams mapper;
};

struct VariantReport {
    std::vector<Variant> variants;
    std::vector<std::vector<AlignmentBlock>> blocks;   // blloqet kryesore për çdo contig
    std::size_t referenceLength = 0;
    std::size_t referenceCovered = 0;   // baza të reference-s të mbuluara nga contigs
    std::size_t alignedColumns = 0;
    std::size_t alignedMatches = 0;
    std::size_t passCount = 0;
    std::size_t snpCount = 0, insertionCount = 0, deletionCount = 0;
    std::uint64_t dpCells = 0;
    double seconds = 0.0;
};

// Rreshton contigs me reference-n dhe nxjerr variantet. polish mund të jetë nullptr
// (atëherë mbështetja nuk dihet dhe të gjitha variantet marrin filtrin LowDepth).
void callVariants(const std::vector<Read>& reference, const std::vector<std::string>& contigs,
                  const std::vector<std::string>& contigNames, const PolishResult* polish,
                  const VariantParams& params, VariantReport& report);

// Zhvendos inserimet/fshirjet sa më majtas (paraqitja kanonike, si te VCF).
void leftNormalize(const std::string& reference, Variant& variant);

// Rendit dhe heq dublikatat (p.sh. nga skajet e contigs që mbivendosen).
void sortAndDeduplicate(std::vector<Variant>& variants);

// TSV: pos 1-based (SNP/DEL = baza e parë; INS = baza pas së cilës futet inserimi).
std::string formatVariantsTsv(const std::vector<Variant>& variants);
std::string formatVariantsVcf(const std::vector<Variant>& variants, const std::vector<Read>& reference,
                              const std::string& source);
bool loadVariantsTsv(const std::string& path, std::vector<Variant>& out, std::string& error);

#endif
