#include "output.h"

#include <algorithm>
#include <fstream>

bool writeFasta(const std::string& fileName, const std::vector<SequenceRecord>& records,
                std::size_t lineWidth) {
    std::ofstream output(fileName, std::ios::binary);
    if (!output) return false;
    if (lineWidth == 0) lineWidth = 80;
    for (const SequenceRecord& record : records) {
        output << '>' << record.name << '\n';
        for (std::size_t position = 0; position < record.seq.size(); position += lineWidth)
            output.write(record.seq.data() + position,
                         static_cast<std::streamsize>(std::min(lineWidth, record.seq.size() - position)))
                << '\n';
    }
    return static_cast<bool>(output);
}

bool writeFasta(const std::string& fileName, const std::string& sequence) {
    return writeFasta(fileName, std::vector<SequenceRecord>{{"reconstructed_sequence", sequence}});
}

bool writeFastq(const std::string& fileName, const std::vector<Read>& reads) {
    std::ofstream output(fileName, std::ios::binary);
    if (!output) return false;
    std::string quality;
    for (const Read& read : reads) {
        quality.assign(read.seq.size(), 'I');
        for (std::size_t i = 0; i < read.qual.size() && i < quality.size(); ++i)
            quality[i] = static_cast<char>(33 + static_cast<unsigned char>(read.qual[i]));
        output << '@' << read.name << '\n' << read.seq << "\n+\n" << quality << '\n';
    }
    return static_cast<bool>(output);
}

bool writeTextFile(const std::string& fileName, const std::string& content) {
    std::ofstream output(fileName, std::ios::binary);
    if (!output) return false;
    output << content;
    return static_cast<bool>(output);
}
