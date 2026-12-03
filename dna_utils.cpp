#include "dna_utils.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

char complementBase(char base) {
    switch (base) {
    case 'A': return 'T';
    case 'C': return 'G';
    case 'G': return 'C';
    case 'T': return 'A';
    case 'a': return 't';
    case 'c': return 'g';
    case 'g': return 'c';
    case 't': return 'a';
    default: return 'N';
    }
}

char normalizeBaseChar(char raw) {
    const char c = static_cast<char>(std::toupper(static_cast<unsigned char>(raw)));
    switch (c) {
    case 'A': case 'C': case 'G': case 'T':
        return c;
    case 'U':
        return 'T';
    case 'N': case 'R': case 'Y': case 'K': case 'M': case 'S': case 'W':
    case 'B': case 'D': case 'H': case 'V':
        return 'N';
    default:
        return 0;
    }
}

std::string normalizeSequence(const std::string& text, std::size_t* removed) {
    std::string result;
    result.reserve(text.size());
    std::size_t dropped = 0;
    for (char raw : text) {
        const char base = normalizeBaseChar(raw);
        if (base != 0) {
            result += base;
        } else if (!std::isspace(static_cast<unsigned char>(raw))) {
            // Hapësirat nuk numërohen si karaktere të pavlefshme.
            ++dropped;
        }
    }
    if (removed != nullptr) *removed += dropped;
    return result;
}

std::string reverseComplement(const std::string& sequence) {
    std::string result(sequence.size(), 'N');
    const std::size_t n = sequence.size();
    for (std::size_t i = 0; i < n; ++i) result[n - 1 - i] = complementBase(sequence[i]);
    return result;
}

std::uint64_t hash64(std::uint64_t key, std::uint64_t mask) {
    key = (~key + (key << 21)) & mask;
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8)) & mask;
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4)) & mask;
    key = key ^ (key >> 28);
    key = (key + (key << 31)) & mask;
    return key;
}

std::uint64_t splitMix64(std::uint64_t& state) {
    std::uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

std::uint64_t hashBytes(const char* data, std::size_t length, std::uint64_t seed) {
    std::uint64_t h = 1469598103934665603ULL ^ seed;
    for (std::size_t i = 0; i < length; ++i) {
        h ^= static_cast<unsigned char>(data[i]);
        h *= 1099511628211ULL;
    }
    return splitMix64(h);
}

namespace {
inline std::uint64_t rotl(std::uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
}

Rng::Rng(std::uint64_t seed) {
    std::uint64_t s = seed;
    for (auto& word : state_) word = splitMix64(s);
}

std::uint64_t Rng::next() {
    const std::uint64_t result = rotl(state_[1] * 5, 7) * 9;
    const std::uint64_t t = state_[1] << 17;
    state_[2] ^= state_[0];
    state_[3] ^= state_[1];
    state_[1] ^= state_[2];
    state_[0] ^= state_[3];
    state_[2] ^= t;
    state_[3] = rotl(state_[3], 45);
    return result;
}

std::uint64_t Rng::below(std::uint64_t bound) {
    if (bound <= 1) return 0;
    // Refuzim i vlerave të tepërta: rezultati është saktësisht uniform.
    const std::uint64_t bucket = UINT64_MAX / bound;
    const std::uint64_t limit = bucket * bound;
    for (;;) {
        const std::uint64_t r = next();
        if (r < limit) return r / bucket;
    }
}

double Rng::uniform() {
    return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0);
}

bool Rng::chance(double probability) {
    if (probability <= 0.0) return false;
    if (probability >= 1.0) return true;
    return uniform() < probability;
}

double Rng::normal() {
    if (hasSpare_) {
        hasSpare_ = false;
        return spare_;
    }
    double u = 0.0;
    do { u = uniform(); } while (u <= 1e-300);
    const double v = uniform();
    const double radius = std::sqrt(-2.0 * std::log(u));
    const double angle = 6.283185307179586 * v;
    spare_ = radius * std::sin(angle);
    hasSpare_ = true;
    return radius * std::cos(angle);
}

int resolveThreadCount(int requested) {
    if (requested > 0) return std::min(requested, 256);
    const unsigned hardware = std::thread::hardware_concurrency();
    return hardware == 0 ? 1 : static_cast<int>(std::min(hardware, 256u));
}

void parallelFor(std::size_t count, int threads,
                 const std::function<void(std::size_t, int)>& body) {
    if (count == 0) return;
    threads = std::max(1, threads);
    if (static_cast<std::size_t>(threads) > count) threads = static_cast<int>(count);
    if (threads == 1) {
        for (std::size_t i = 0; i < count; ++i) body(i, 0);
        return;
    }
    std::atomic<std::size_t> nextIndex(0);
    std::exception_ptr failure;
    std::mutex failureMutex;
    auto worker = [&](int thread) {
        try {
            for (;;) {
                const std::size_t i = nextIndex.fetch_add(1);
                if (i >= count) break;
                body(i, thread);
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(failureMutex);
            if (!failure) failure = std::current_exception();
            nextIndex.store(count);
        }
    };
    std::vector<std::thread> pool;
    pool.reserve(static_cast<std::size_t>(threads - 1));
    for (int t = 1; t < threads; ++t) pool.emplace_back(worker, t);
    worker(0);
    for (auto& thread : pool) thread.join();
    if (failure) std::rethrow_exception(failure);
}
