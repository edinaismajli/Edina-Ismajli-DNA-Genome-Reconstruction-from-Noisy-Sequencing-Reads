#include "read_parser.h"

#include "dna_utils.h"

#include <algorithm>
#include <cctype>
#include <fstream>

namespace {

void stripCarriageReturn(std::string& line) {
    while (!line.empty() && (line.back() == '\r' || line.back() == '\n')) line.pop_back();
}

bool isBlank(const std::string& line) {
    for (char c : line)
        if (!std::isspace(static_cast<unsigned char>(c))) return false;
    return true;
}

std::string firstWord(const std::string& text, std::size_t from) {
    std::size_t begin = from;
    while (begin < text.size() && std::isspace(static_cast<unsigned char>(text[begin]))) ++begin;
    std::size_t end = begin;
    while (end < text.size() && !std::isspace(static_cast<unsigned char>(text[end]))) ++end;
    return text.substr(begin, end - begin);
}

// Normalizon sekuencën dhe cilësinë njëkohësisht, që indekset të mbeten të lidhura.
void normalizeWithQuality(const std::string& rawSeq, const std::string& rawQual, Read& read,
                          LoadReport& report) {
    read.seq.clear();
    read.qual.clear();
    read.seq.reserve(rawSeq.size());
    read.qual.reserve(rawSeq.size());
    for (std::size_t i = 0; i < rawSeq.size(); ++i) {
        const char base = normalizeBaseChar(rawSeq[i]);
        if (base == 0) {
            if (!std::isspace(static_cast<unsigned char>(rawSeq[i]))) ++report.removedCharacters;
            continue;
        }
        read.seq += base;
        int phred = static_cast<unsigned char>(rawQual[i]) - 33;
        phred = std::max(0, std::min(93, phred));
        read.qual += static_cast<char>(phred);
    }
}

std::vector<std::string> splitTabs(const std::string& line) {
    std::vector<std::string> fields;
    std::size_t start = 0;
    for (;;) {
        const std::size_t tab = line.find('\t', start);
        if (tab == std::string::npos) {
            fields.push_back(line.substr(start));
            break;
        }
        fields.push_back(line.substr(start, tab - start));
        start = tab + 1;
    }
    return fields;
}

std::string lowerCase(std::string text) {
    for (char& c : text) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return text;
}

void addRecord(std::vector<Read>& out, Read&& read, LoadReport& report) {
    ++report.records;
    if (read.seq.empty()) {
        ++report.emptyRecords;
        return;
    }
    if (read.name.empty()) read.name = "read_" + std::to_string(out.size() + 1);
    out.push_back(std::move(read));
}

}  // namespace

const char* inputFormatName(InputFormat format) {
    switch (format) {
    case InputFormat::Fasta: return "FASTA";
    case InputFormat::Fastq: return "FASTQ";
    case InputFormat::PlainText: return "TEXT";
    case InputFormat::Table: return "TSV";
    default: return "UNKNOWN";
    }
}

bool loadSequences(const std::string& path, std::vector<Read>& out, LoadReport& report) {
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        report.error = "Skedari nuk u hap: " + path;
        return false;
    }
    std::string line;
    // Gjej rreshtin e parë jo-bosh për të njohur formatin.
    bool found = false;
    while (std::getline(input, line)) {
        stripCarriageReturn(line);
        if (!isBlank(line)) {
            found = true;
            break;
        }
    }
    if (!found) {
        report.error = "Skedari eshte bosh: " + path;
        return false;
    }

    if (line[0] == '>') {
        report.format = InputFormat::Fasta;
        Read current;
        current.name = firstWord(line, 1);
        bool open = true;
        while (std::getline(input, line)) {
            stripCarriageReturn(line);
            if (line.empty() || line[0] == ';') continue;
            if (line[0] == '>') {
                addRecord(out, std::move(current), report);
                current = Read();
                current.name = firstWord(line, 1);
                open = true;
                continue;
            }
            current.seq += normalizeSequence(line, &report.removedCharacters);
        }
        if (open) addRecord(out, std::move(current), report);
    } else if (line[0] == '@') {
        report.format = InputFormat::Fastq;
        report.hasQualities = true;
        std::string header = line;
        for (;;) {
            Read read;
            read.name = firstWord(header, 1);
            std::string rawSeq;
            bool plusFound = false;
            while (std::getline(input, line)) {
                stripCarriageReturn(line);
                if (!line.empty() && line[0] == '+') {
                    plusFound = true;
                    break;
                }
                rawSeq += line;
            }
            if (!plusFound) {
                ++report.badQualities;
                ++report.records;
                break;
            }
            std::string rawQual;
            while (rawQual.size() < rawSeq.size() && std::getline(input, line)) {
                stripCarriageReturn(line);
                rawQual += line;
            }
            if (rawQual.size() != rawSeq.size()) {
                ++report.badQualities;
                ++report.records;
            } else {
                normalizeWithQuality(rawSeq, rawQual, read, report);
                addRecord(out, std::move(read), report);
            }
            // Kërko header-in e radhës.
            bool next = false;
            while (std::getline(input, line)) {
                stripCarriageReturn(line);
                if (isBlank(line)) continue;
                if (line[0] == '@') {
                    header = line;
                    next = true;
                }
                break;
            }
            if (!next) break;
        }
    } else if (line.find('\t') != std::string::npos) {
        report.format = InputFormat::Table;
        // Tabela: kolona "sequence" nëse ekziston header, përndryshe kolona e parë.
        std::vector<std::string> fields = splitTabs(line);
        std::size_t column = 0;
        bool header = false;
        for (std::size_t i = 0; i < fields.size(); ++i) {
            if (lowerCase(fields[i]) == "sequence") {
                column = i;
                header = true;
                break;
            }
        }
        std::size_t row = 0;
        auto handle = [&](const std::vector<std::string>& cells) {
            ++row;
            Read read;
            read.name = "row_" + std::to_string(row);
            if (column < cells.size()) read.seq = normalizeSequence(cells[column], &report.removedCharacters);
            addRecord(out, std::move(read), report);
        };
        if (!header) handle(fields);
        while (std::getline(input, line)) {
            stripCarriageReturn(line);
            if (isBlank(line)) continue;
            handle(splitTabs(line));
        }
    } else {
        report.format = InputFormat::PlainText;
        std::size_t row = 0;
        do {
            stripCarriageReturn(line);
            if (isBlank(line)) continue;
            ++row;
            Read read;
            read.name = "line_" + std::to_string(row);
            read.seq = normalizeSequence(line, &report.removedCharacters);
            addRecord(out, std::move(read), report);
        } while (std::getline(input, line));
    }

    if (out.empty()) {
        report.error = "Skedari nuk permban sekuenca te vlefshme: " + path;
        return false;
    }
    return true;
}

std::vector<std::string> loadReads(const std::string& path) {
    std::vector<Read> reads;
    LoadReport report;
    std::vector<std::string> sequences;
    if (!loadSequences(path, reads, report)) return sequences;
    sequences.reserve(reads.size());
    for (Read& read : reads) sequences.push_back(std::move(read.seq));
    return sequences;
}
