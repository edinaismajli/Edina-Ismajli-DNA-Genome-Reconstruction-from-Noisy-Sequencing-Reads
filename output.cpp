#include "output.h"

#include <fstream>

bool writeFasta(const std::string& fileName, const std::string& sequence) {
    std::ofstream output(fileName);
    if (!output) return false;

    output << ">reconstructed_sequence\n";
    constexpr std::size_t lineWidth = 80;
    for (std::size_t position = 0; position < sequence.size(); position += lineWidth)
        output << sequence.substr(position, lineWidth) << '\n';

    return static_cast<bool>(output);
}
