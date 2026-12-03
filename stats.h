#ifndef STATS_H
#define STATS_H

// Matja e kohës dhe e memories, dhe një shkrues i thjeshtë JSON për raportet.

#include <chrono>
#include <cstddef>
#include <ostream>
#include <string>
#include <type_traits>
#include <vector>

class Timer {
public:
    Timer() : start_(std::chrono::steady_clock::now()) {}
    void reset() { start_ = std::chrono::steady_clock::now(); }
    double seconds() const {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
    }
private:
    std::chrono::steady_clock::time_point start_;
};

// Memoria maksimale e procesit (peak RSS / PeakWorkingSet) në bajte; 0 nëse s'dihet.
std::size_t peakMemoryBytes();
// Memoria aktuale (RSS / WorkingSet) në bajte; 0 nëse s'dihet.
std::size_t currentMemoryBytes();

std::string formatBytes(std::size_t bytes);

struct StageTime {
    std::string name;
    double seconds = 0.0;
    std::size_t memoryAfter = 0;   // RSS pas fazës
};

class JsonWriter {
public:
    explicit JsonWriter(std::ostream& out) : out_(out) {}
    JsonWriter& key(const std::string& name);
    JsonWriter& beginObject();
    JsonWriter& endObject();
    JsonWriter& beginArray();
    JsonWriter& endArray();
    JsonWriter& value(const std::string& text);
    JsonWriter& value(const char* text) { return value(std::string(text)); }
    JsonWriter& value(bool flag);
    JsonWriter& value(double number);
    template <class T,
              typename std::enable_if<std::is_integral<T>::value && !std::is_same<T, bool>::value,
                                      int>::type = 0>
    JsonWriter& value(T number) {
        prefix();
        out_ << std::to_string(number);
        return *this;
    }
    template <class T>
    JsonWriter& field(const std::string& name, const T& v) {
        key(name);
        return value(v);
    }
private:
    void prefix();
    void newline();
    std::ostream& out_;
    std::vector<bool> first_;
    bool afterKey_ = false;
};

std::string jsonEscape(const std::string& text);

#endif
