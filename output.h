#ifndef OUTPUT_H
#define OUTPUT_H

// Shkrimi i rezultateve: FASTA, FASTQ dhe skedarë teksti.

#include "read_parser.h"

#include <cstddef>
#include <string>
#include <vector>

struct SequenceRecord {
    std::string name;
    std::string seq;
};

bool writeFasta(const std::string& fileName, const std::vector<SequenceRecord>& records,
                std::size_t lineWidth = 80);

// Versioni i vjetër: një sekuencë e vetme me emrin "reconstructed_sequence".
bool writeFasta(const std::string& fileName, const std::string& sequence);

bool writeFastq(const std::string& fileName, const std::vector<Read>& reads);

bool writeTextFile(const std::string& fileName, const std::string& content);

#endif
