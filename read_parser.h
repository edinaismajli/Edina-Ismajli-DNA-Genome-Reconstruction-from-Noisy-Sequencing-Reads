#ifndef READ_PARSER_H
#define READ_PARSER_H

// Leximi i reads dhe i sekuencave reference nga FASTA, FASTQ, tekst i thjeshtë
// (një sekuencë për rresht) dhe tabela me tab (p.sh. human_data.txt nga Kaggle).

#include <cstddef>
#include <string>
#include <vector>

struct Read {
    std::string name;
    std::string seq;
    std::string qual;   // vlerat Phred (0..93) si bajte; bosh kur skedari nuk ka cilësi
};

enum class InputFormat { Unknown, Fasta, Fastq, PlainText, Table };

struct LoadReport {
    InputFormat format = InputFormat::Unknown;
    std::size_t records = 0;            // rekorde të lexuara
    std::size_t emptyRecords = 0;       // rekorde të hedhura (bosh pas normalizimit)
    std::size_t removedCharacters = 0;  // karaktere që nuk janë baza
    std::size_t badQualities = 0;       // FASTQ me gjatësi cilësie të gabuar
    bool hasQualities = false;
    std::string error;
};

const char* inputFormatName(InputFormat format);

// Lexon të gjitha sekuencat; kthen false nëse skedari nuk hapet ose nuk ka asnjë sekuencë.
bool loadSequences(const std::string& path, std::vector<Read>& out, LoadReport& report);

// Versioni i thjeshtë i ndërfaqes së vjetër: vetëm sekuencat.
std::vector<std::string> loadReads(const std::string& path);

#endif
