#include "kmer_index.h"

#include "dna_utils.h"

#include <algorithm>
#include <limits>
#include <map>

namespace {

struct WindowItem {
    std::uint64_t hash;
    std::uint64_t index;   // indeksi i k-mer-it brenda segmentit pa 'N'
    std::uint32_t pos;
    std::uint8_t strand;
};

// Deque monoton me buffer rrethor: ruan kandidatët e dritares me hash në rritje.
class MonotonicWindow {
public:
    explicit MonotonicWindow(std::size_t capacity) : items_(capacity + 1) {}
    bool empty() const { return size_ == 0; }
    void clear() { head_ = 0; size_ = 0; }
    const WindowItem& front() const { return items_[head_]; }
    void popFront() { head_ = (head_ + 1) % items_.size(); --size_; }
    const WindowItem& back() const { return items_[(head_ + size_ - 1) % items_.size()]; }
    void popBack() { --size_; }
    void pushBack(const WindowItem& item) {
        items_[(head_ + size_) % items_.size()] = item;
        ++size_;
    }
private:
    std::vector<WindowItem> items_;
    std::size_t head_ = 0;
    std::size_t size_ = 0;
};

constexpr std::uint32_t kEmptySlot = std::numeric_limits<std::uint32_t>::max();

}  // namespace

void computeMinimizers(const std::string& seq, int k, int w, std::vector<Minimizer>& out) {
    out.clear();
    if (k < 1 || k > 31 || w < 1 || seq.size() < static_cast<std::size_t>(k)) return;
    const std::uint64_t mask = (std::uint64_t(1) << (2 * k)) - 1;
    const int shift = 2 * (k - 1);
    std::uint64_t forward = 0;
    std::uint64_t reverse = 0;
    int validLength = 0;
    std::uint64_t kmerIndex = 0;
    bool emittedInRun = false;
    std::uint32_t lastPos = std::numeric_limits<std::uint32_t>::max();
    MonotonicWindow window(static_cast<std::size_t>(w));

    auto emit = [&](const WindowItem& item) {
        if (item.pos == lastPos) return;
        Minimizer m;
        m.hash = item.hash;
        m.pos = item.pos;
        m.strand = item.strand;
        out.push_back(m);
        lastPos = item.pos;
        emittedInRun = true;
    };
    // Në fund të një segmenti të shkurtër (më pak se w k-mer-a) ruhet minimumi i tij,
    // që edhe reads/overlaps shumë të shkurtra të kenë të paktën një minimizer.
    auto flushRun = [&]() {
        if (!emittedInRun && !window.empty()) emit(window.front());
        window.clear();
        kmerIndex = 0;
        emittedInRun = false;
    };

    for (std::size_t i = 0; i < seq.size(); ++i) {
        const int c = baseCode(seq[i]);
        if (c > 3) {
            flushRun();
            validLength = 0;
            forward = 0;
            reverse = 0;
            continue;
        }
        forward = ((forward << 2) | static_cast<std::uint64_t>(c)) & mask;
        reverse = (reverse >> 2) | (static_cast<std::uint64_t>(3 - c) << shift);
        if (++validLength < k) continue;
        const std::uint64_t index = kmerIndex++;
        if (forward != reverse) {   // k-mer-at palindromikë (vetëm për k çift) anashkalohen
            WindowItem item;
            item.strand = forward < reverse ? 0 : 1;
            item.hash = hash64(forward < reverse ? forward : reverse, mask);
            item.pos = static_cast<std::uint32_t>(i + 1 - static_cast<std::size_t>(k));
            item.index = index;
            while (!window.empty() && window.back().hash > item.hash) window.popBack();
            window.pushBack(item);
        }
        while (!window.empty() && window.front().index + static_cast<std::uint64_t>(w) <= index)
            window.popFront();
        if (index + 1 >= static_cast<std::uint64_t>(w) && !window.empty()) emit(window.front());
    }
    flushRun();
}

void MinimizerIndex::build(const std::vector<const std::string*>& sequences, int k, int w,
                           int threads, std::size_t maxOccurrences, std::size_t minAutoThreshold) {
    k_ = k;
    w_ = w;
    keys_.clear();
    offsets_.clear();
    entries_.clear();
    table_.clear();
    filteredKeys_ = 0;
    filteredEntries_ = 0;

    // 1) Minimizer-at e çdo sekuence (paralelisht).
    std::vector<std::vector<Minimizer>> perSequence(sequences.size());
    parallelFor(sequences.size(), threads, [&](std::size_t i, int) {
        computeMinimizers(*sequences[i], k, w, perSequence[i]);
    });

    // 2) Shpërndarja në 256 kova sipas bitëve të lartë të hash-it, pastaj renditje paralele.
    const int bucketShift = std::max(0, 2 * k - 8);
    std::vector<std::size_t> bucketStart(257, 0);
    totalEntries_ = 0;
    for (const auto& list : perSequence) {
        totalEntries_ += list.size();
        for (const Minimizer& m : list) ++bucketStart[(m.hash >> bucketShift) + 1];
    }
    for (std::size_t b = 1; b < bucketStart.size(); ++b) bucketStart[b] += bucketStart[b - 1];
    struct Pair {
        std::uint64_t hash;
        std::uint64_t packed;
    };
    std::vector<Pair> pairs(totalEntries_);
    {
        std::vector<std::size_t> cursor(bucketStart.begin(), bucketStart.end() - 1);
        for (std::size_t id = 0; id < perSequence.size(); ++id) {
            for (const Minimizer& m : perSequence[id]) {
                Pair p;
                p.hash = m.hash;
                p.packed = (static_cast<std::uint64_t>(id) << 32) |
                           (static_cast<std::uint64_t>(m.pos) << 1) | m.strand;
                pairs[cursor[m.hash >> bucketShift]++] = p;
            }
            std::vector<Minimizer>().swap(perSequence[id]);
        }
    }
    parallelFor(256, threads, [&](std::size_t b, int) {
        std::sort(pairs.begin() + static_cast<std::ptrdiff_t>(bucketStart[b]),
                  pairs.begin() + static_cast<std::ptrdiff_t>(bucketStart[b + 1]),
                  [](const Pair& x, const Pair& y) {
                      return x.hash != y.hash ? x.hash < y.hash : x.packed < y.packed;
                  });
    });

    // 3) Hash-et unike dhe frekuencat e tyre.
    std::vector<std::uint64_t> counts;
    for (std::size_t i = 0; i < pairs.size();) {
        std::size_t j = i;
        while (j < pairs.size() && pairs[j].hash == pairs[i].hash) ++j;
        keys_.push_back(pairs[i].hash);
        counts.push_back(j - i);
        i = j;
    }

    // 4) Pragu i përsëritjeve: automatikisht = max(minAuto, 10 x mediana e peshuar
    //    e frekuencave >= 2). Minimizer-at me frekuencë 1 janë shpesh gabime leximi.
    if (maxOccurrences == 0) {
        std::map<std::uint64_t, std::uint64_t> histogram;
        std::uint64_t weightTotal = 0;
        for (std::uint64_t c : counts) {
            if (c < 2) continue;
            histogram[c] += c;
            weightTotal += c;
        }
        std::uint64_t median = 1;
        std::uint64_t cumulative = 0;
        for (const auto& item : histogram) {
            cumulative += item.second;
            if (2 * cumulative >= weightTotal) {
                median = item.first;
                break;
            }
        }
        maxOcc_ = std::max<std::size_t>(minAutoThreshold, static_cast<std::size_t>(10 * median));
    } else {
        maxOcc_ = maxOccurrences;
    }

    // 5) Ruhen vetëm hit-et e hash-eve jo të filtruar (kursehet memorie).
    offsets_.assign(keys_.size() + 1, 0);
    std::size_t kept = 0;
    for (std::size_t i = 0; i < keys_.size(); ++i)
        if (counts[i] <= maxOcc_) kept += counts[i];
    entries_.reserve(kept);
    std::size_t position = 0;
    for (std::size_t i = 0; i < keys_.size(); ++i) {
        offsets_[i] = entries_.size();
        if (counts[i] <= maxOcc_) {
            for (std::size_t j = 0; j < counts[i]; ++j) entries_.push_back(pairs[position + j].packed);
        } else {
            ++filteredKeys_;
            filteredEntries_ += counts[i];
        }
        position += counts[i];
    }
    offsets_[keys_.size()] = entries_.size();
    std::vector<Pair>().swap(pairs);

    // 6) Tabela hash me adresim të hapur (linear probing) për kërkim O(1).
    std::size_t tableSize = 16;
    while (tableSize < 2 * keys_.size()) tableSize <<= 1;
    table_.assign(tableSize, kEmptySlot);
    tableMask_ = tableSize - 1;
    for (std::size_t i = 0; i < keys_.size(); ++i) {
        std::uint64_t slot = keys_[i] & tableMask_;
        while (table_[slot] != kEmptySlot) slot = (slot + 1) & tableMask_;
        table_[slot] = static_cast<std::uint32_t>(i);
    }
}

std::size_t MinimizerIndex::find(std::uint64_t hash, const std::uint64_t** begin,
                                 const std::uint64_t** end) const {
    *begin = nullptr;
    *end = nullptr;
    if (table_.empty()) return 0;
    std::uint64_t slot = hash & tableMask_;
    for (;;) {
        const std::uint32_t index = table_[slot];
        if (index == kEmptySlot) return 0;
        if (keys_[index] == hash) {
            *begin = entries_.data() + offsets_[index];
            *end = entries_.data() + offsets_[index + 1];
            return static_cast<std::size_t>(*end - *begin);
        }
        slot = (slot + 1) & tableMask_;
    }
}

std::size_t MinimizerIndex::memoryBytes() const {
    return keys_.capacity() * sizeof(std::uint64_t) + offsets_.capacity() * sizeof(std::uint64_t) +
           entries_.capacity() * sizeof(std::uint64_t) + table_.capacity() * sizeof(std::uint32_t);
}
