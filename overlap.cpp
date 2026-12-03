#include "overlap.h"

#include <algorithm>
#include <climits>

namespace {

constexpr int kNegative = INT_MIN / 4;
constexpr int kInfinity = INT_MAX / 4;

struct OverlapCell {
    int score;
    int errors;
    int start;   // >= 0: fillon te (start, 0); < 0: fillon te (0, -start)
};

inline bool sameBase(char a, char b) { return a == b && a != 'N'; }

// Zgjedh qelizën më të mirë: rezultat më i lartë, pastaj më pak gabime.
inline bool betterCell(int score, int errors, const OverlapCell& current) {
    return score > current.score || (score == current.score && errors < current.errors);
}

}  // namespace

OverlapAlignment overlapAlign(const std::string& q, const std::string& t, int diagLo, int diagHi,
                              int maxErrors) {
    OverlapAlignment best;
    const int m = static_cast<int>(q.size());
    const int n = static_cast<int>(t.size());
    if (m == 0 || n == 0) return best;
    diagLo = std::max(diagLo, -m);
    diagHi = std::min(diagHi, n);
    if (diagLo > diagHi) return best;

    const int width = diagHi - diagLo + 1;
    static thread_local std::vector<OverlapCell> previous;
    static thread_local std::vector<OverlapCell> current;
    if (static_cast<int>(previous.size()) < width) {
        previous.resize(static_cast<std::size_t>(width));
        current.resize(static_cast<std::size_t>(width));
    }

    const int firstRow = std::max(0, -diagHi);
    const int lastRow = std::min(m, n - diagLo);
    int previousLo = 1;
    int previousHi = 0;
    int bestScore = kNegative;
    int bestErrors = 0;
    int bestLength = -1;

    for (int i = firstRow; i <= lastRow; ++i) {
        const int lo = std::max(diagLo, -i);
        const int hi = std::min(diagHi, n - i);
        if (lo > hi) break;
        int rowMinErrors = INT_MAX;
        for (int d = lo; d <= hi; ++d) {
            const int j = i + d;
            OverlapCell cell;
            if (i == 0 || j == 0) {
                cell.score = 0;      // fillimi falas në kufirin e parë
                cell.errors = 0;
                cell.start = (j == 0) ? i : -j;
            } else {
                cell.score = kNegative;
                cell.errors = 0;
                cell.start = 0;
                if (d >= previousLo && d <= previousHi) {
                    const OverlapCell& p = previous[static_cast<std::size_t>(d - diagLo)];
                    if (p.score > kNegative) {
                        const bool match = sameBase(q[static_cast<std::size_t>(i - 1)],
                                                    t[static_cast<std::size_t>(j - 1)]);
                        cell.score = p.score + (match ? 1 : -1);
                        cell.errors = p.errors + (match ? 0 : 1);
                        cell.start = p.start;
                    }
                }
                if (d + 1 >= previousLo && d + 1 <= previousHi) {
                    const OverlapCell& p = previous[static_cast<std::size_t>(d + 1 - diagLo)];
                    if (p.score > kNegative && betterCell(p.score - 1, p.errors + 1, cell)) {
                        cell.score = p.score - 1;
                        cell.errors = p.errors + 1;
                        cell.start = p.start;
                    }
                }
                if (d - 1 >= lo) {
                    const OverlapCell& p = current[static_cast<std::size_t>(d - 1 - diagLo)];
                    if (p.score > kNegative && betterCell(p.score - 1, p.errors + 1, cell)) {
                        cell.score = p.score - 1;
                        cell.errors = p.errors + 1;
                        cell.start = p.start;
                    }
                }
            }
            current[static_cast<std::size_t>(d - diagLo)] = cell;
            ++best.cells;
            if (cell.score <= kNegative) continue;
            rowMinErrors = std::min(rowMinErrors, cell.errors);
            if (i == m || j == n) {
                const int qStart = cell.start >= 0 ? cell.start : 0;
                const int tStart = cell.start >= 0 ? 0 : -cell.start;
                const int length = ((i - qStart) + (j - tStart)) / 2;
                if (cell.score > bestScore ||
                    (cell.score == bestScore &&
                     (cell.errors < bestErrors || (cell.errors == bestErrors && length > bestLength)))) {
                    bestScore = cell.score;
                    bestErrors = cell.errors;
                    bestLength = length;
                    best.found = true;
                    best.qStart = qStart;
                    best.tStart = tStart;
                    best.qEnd = i;
                    best.tEnd = j;
                    best.errors = cell.errors;
                    best.score = cell.score;
                }
            }
        }
        std::swap(previous, current);
        previousLo = lo;
        previousHi = hi;
        // Ndalim i hershëm: asnjë rrugë në këtë rresht nuk ka më pak gabime se kufiri.
        if (maxErrors >= 0 && rowMinErrors > maxErrors) break;
    }
    return best;
}

int Alignment::matches() const {
    return static_cast<int>(std::count(ops.begin(), ops.end(), 'M'));
}

Alignment alignBanded(const char* query, int m, const char* ref, int n, int diagLo, int diagHi,
                      bool freeRefStart, bool freeRefEnd) {
    Alignment result;
    if (m < 0 || n < 0) return result;
    diagLo = std::max(diagLo, -m);
    diagHi = std::min(diagHi, n);
    if (diagLo > diagHi) return result;
    if (!freeRefStart && (diagLo > 0 || diagHi < 0)) return result;
    if (!freeRefEnd && (n - m < diagLo || n - m > diagHi)) return result;

    const int width = diagHi - diagLo + 1;
    static thread_local std::vector<std::uint8_t> directions;   // 0 diag, 1 lart (I), 2 majtas (D), 3 fillim
    static thread_local std::vector<int> previous;
    static thread_local std::vector<int> current;
    const std::size_t cellsNeeded = static_cast<std::size_t>(m + 1) * static_cast<std::size_t>(width);
    if (directions.size() < cellsNeeded) directions.resize(cellsNeeded);
    if (static_cast<int>(previous.size()) < width) {
        previous.resize(static_cast<std::size_t>(width));
        current.resize(static_cast<std::size_t>(width));
    }

    int previousLo = 1;
    int previousHi = 0;
    for (int i = 0; i <= m; ++i) {
        const int lo = std::max(diagLo, -i);
        const int hi = std::min(diagHi, n - i);
        if (lo > hi) return result;   // brezi doli jashtë matricës: s'ka rrugë
        std::uint8_t* rowDirections = directions.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(width);
        for (int d = lo; d <= hi; ++d) {
            const int j = i + d;
            int cost = kInfinity;
            std::uint8_t direction = 3;
            if (i == 0 && (j == 0 || freeRefStart)) {
                cost = 0;
                direction = 3;
            } else {
                if (i > 0 && j > 0 && d >= previousLo && d <= previousHi) {
                    const int p = previous[static_cast<std::size_t>(d - diagLo)];
                    if (p < kInfinity) {
                        const char a = query[i - 1];
                        const char b = ref[j - 1];
                        cost = p + (sameBase(a, b) ? 0 : 1);
                        direction = 0;
                    }
                }
                if (i > 0 && d + 1 >= previousLo && d + 1 <= previousHi) {
                    const int p = previous[static_cast<std::size_t>(d + 1 - diagLo)];
                    if (p < kInfinity && p + 1 < cost) {
                        cost = p + 1;
                        direction = 1;
                    }
                }
                if (j > 0 && d - 1 >= lo) {
                    const int p = current[static_cast<std::size_t>(d - 1 - diagLo)];
                    if (p < kInfinity && p + 1 < cost) {
                        cost = p + 1;
                        direction = 2;
                    }
                }
            }
            current[static_cast<std::size_t>(d - diagLo)] = cost;
            rowDirections[d - diagLo] = direction;
            ++result.cells;
        }
        std::swap(previous, current);
        previousLo = lo;
        previousHi = hi;
    }

    // Qeliza fundore në rreshtin e fundit.
    int endD = 0;
    int endCost = kInfinity;
    if (freeRefEnd) {
        for (int d = previousLo; d <= previousHi; ++d) {
            const int c = previous[static_cast<std::size_t>(d - diagLo)];
            if (c < endCost) {
                endCost = c;
                endD = d;
            }
        }
    } else {
        endD = n - m;
        if (endD >= previousLo && endD <= previousHi) endCost = previous[static_cast<std::size_t>(endD - diagLo)];
    }
    if (endCost >= kInfinity) return result;

    // Traceback.
    int i = m;
    int j = m + endD;
    result.refEnd = j;
    result.ops.clear();
    result.ops.reserve(static_cast<std::size_t>(m + 16));
    for (;;) {
        const int d = j - i;
        const std::uint8_t direction =
            directions[static_cast<std::size_t>(i) * static_cast<std::size_t>(width) + static_cast<std::size_t>(d - diagLo)];
        if (direction == 3) break;
        if (direction == 0) {
            result.ops.push_back(sameBase(query[i - 1], ref[j - 1]) ? 'M' : 'X');
            --i;
            --j;
        } else if (direction == 1) {
            result.ops.push_back('I');
            --i;
        } else {
            result.ops.push_back('D');
            --j;
        }
    }
    std::reverse(result.ops.begin(), result.ops.end());
    result.refStart = j;
    result.cost = endCost;
    result.ok = true;
    return result;
}

Alignment alignGlobal(const std::string& a, const std::string& b, int extraBand) {
    const int m = static_cast<int>(a.size());
    const int n = static_cast<int>(b.size());
    int band = std::max(8, extraBand);
    Alignment result;
    std::uint64_t cells = 0;
    for (;;) {
        const int lo = std::min(0, n - m) - band;
        const int hi = std::max(0, n - m) + band;
        result = alignBanded(a, b, lo, hi, false, false);
        cells += result.cells;
        // Nëse kosto <= gjerësia shtesë e brezit, rruga optimale nuk mund të dalë jashtë tij.
        if (result.ok && result.cost <= band) break;
        if (lo <= -m && hi >= n) break;
        band *= 2;
    }
    result.cells = cells;
    return result;
}

namespace {

constexpr int kMismatchCost = 4;
constexpr int kGapOpenCost = 4;
constexpr int kGapExtendCost = 2;

// Gotoh në brez: H = kosto më e mirë në qelizë, E = gap horizontal ('D', konsumon b),
// F = gap vertikal ('I', konsumon a). Bitët e drejtimit: 0-1 burimi i H (0 diag, 1 E, 2 F),
// 2 = E u hap nga H, 3 = F u hap nga H.
bool affineBanded(const std::string& a, const std::string& b, int diagLo, int diagHi, Alignment& result) {
    const int m = static_cast<int>(a.size());
    const int n = static_cast<int>(b.size());
    const int width = diagHi - diagLo + 1;
    std::vector<std::uint8_t> directions(static_cast<std::size_t>(m + 1) * static_cast<std::size_t>(width), 0);
    std::vector<int> previousH(static_cast<std::size_t>(width), kInfinity), previousF(static_cast<std::size_t>(width), kInfinity);
    std::vector<int> currentH(static_cast<std::size_t>(width), kInfinity), currentF(static_cast<std::size_t>(width), kInfinity);
    std::vector<int> currentE(static_cast<std::size_t>(width), kInfinity);
    int previousLo = 1, previousHi = 0;
    for (int i = 0; i <= m; ++i) {
        const int lo = std::max(diagLo, -i);
        const int hi = std::min(diagHi, n - i);
        if (lo > hi) return false;
        std::uint8_t* row = directions.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(width);
        for (int d = lo; d <= hi; ++d) {
            const int j = i + d;
            const std::size_t idx = static_cast<std::size_t>(d - diagLo);
            std::uint8_t dir = 0;
            int e = kInfinity;
            int f = kInfinity;
            int h = kInfinity;
            if (i == 0 && j == 0) {
                h = 0;
            } else {
                if (j > 0 && d - 1 >= lo) {   // E nga (i, j-1)
                    const std::size_t left = static_cast<std::size_t>(d - 1 - diagLo);
                    const int open = currentH[left] < kInfinity ? currentH[left] + kGapOpenCost + kGapExtendCost : kInfinity;
                    const int extend = currentE[left] < kInfinity ? currentE[left] + kGapExtendCost : kInfinity;
                    if (open < extend) {
                        e = open;
                        dir |= 4;
                    } else {
                        e = extend;
                    }
                }
                if (i > 0 && d + 1 >= previousLo && d + 1 <= previousHi) {   // F nga (i-1, j)
                    const std::size_t up = static_cast<std::size_t>(d + 1 - diagLo);
                    const int open = previousH[up] < kInfinity ? previousH[up] + kGapOpenCost + kGapExtendCost : kInfinity;
                    const int extend = previousF[up] < kInfinity ? previousF[up] + kGapExtendCost : kInfinity;
                    if (open < extend) {
                        f = open;
                        dir |= 8;
                    } else {
                        f = extend;
                    }
                }
                if (i > 0 && j > 0 && d >= previousLo && d <= previousHi && previousH[idx] < kInfinity) {
                    const bool same = a[static_cast<std::size_t>(i - 1)] == b[static_cast<std::size_t>(j - 1)] &&
                                      a[static_cast<std::size_t>(i - 1)] != 'N';
                    h = previousH[idx] + (same ? 0 : kMismatchCost);
                }
                // Diagonalja preferohet në barazim: gap-et shtyhen majtas në traceback.
                if (e < h) {
                    h = e;
                    dir = static_cast<std::uint8_t>((dir & ~3u) | 1u);
                }
                if (f < h) {
                    h = f;
                    dir = static_cast<std::uint8_t>((dir & ~3u) | 2u);
                }
            }
            currentH[idx] = h;
            currentE[idx] = e;
            currentF[idx] = f;
            row[d - diagLo] = dir;
            ++result.cells;
        }
        std::swap(previousH, currentH);
        std::swap(previousF, currentF);
        std::fill(currentE.begin(), currentE.end(), kInfinity);
        previousLo = lo;
        previousHi = hi;
    }
    const int endD = n - m;
    if (endD < previousLo || endD > previousHi) return false;
    const int total = previousH[static_cast<std::size_t>(endD - diagLo)];
    if (total >= kInfinity) return false;

    // Traceback me gjendje (H, E, F).
    int i = m;
    int j = n;
    int state = 0;   // 0 = H, 1 = E, 2 = F
    result.ops.clear();
    while (i > 0 || j > 0) {
        const std::uint8_t dir =
            directions[static_cast<std::size_t>(i) * static_cast<std::size_t>(width) + static_cast<std::size_t>(j - i - diagLo)];
        if (state == 0) {
            const int source = dir & 3;
            if (i == 0) {
                state = 1;
                continue;
            }
            if (j == 0) {
                state = 2;
                continue;
            }
            if (source == 0) {
                const bool same = a[static_cast<std::size_t>(i - 1)] == b[static_cast<std::size_t>(j - 1)] &&
                                  a[static_cast<std::size_t>(i - 1)] != 'N';
                result.ops.push_back(same ? 'M' : 'X');
                --i;
                --j;
                continue;
            }
            state = source;
            continue;
        }
        if (state == 1) {
            result.ops.push_back('D');
            const bool opened = (dir & 4) != 0 || i == 0;
            --j;
            if (opened && i > 0) state = 0;
            if (j == 0 && i > 0) state = 2;
            continue;
        }
        result.ops.push_back('I');
        const bool opened = (dir & 8) != 0 || j == 0;
        --i;
        if (opened && j > 0) state = 0;
        if (i == 0 && j > 0) state = 1;
    }
    std::reverse(result.ops.begin(), result.ops.end());
    result.refStart = 0;
    result.refEnd = n;
    result.cost = 0;
    for (char op : result.ops)
        if (op != 'M') ++result.cost;
    result.ok = true;
    return true;
}

int affineCost(const std::string& ops) {
    int cost = 0;
    char previous = 'M';
    for (char op : ops) {
        if (op == 'X') cost += kMismatchCost;
        else if (op == 'I' || op == 'D') cost += (op == previous ? 0 : kGapOpenCost) + kGapExtendCost;
        previous = op;
    }
    return cost;
}

}  // namespace

Alignment alignGlobalAffine(const std::string& a, const std::string& b, int extraBand) {
    const int m = static_cast<int>(a.size());
    const int n = static_cast<int>(b.size());
    Alignment result;
    if (m == 0 || n == 0) {
        result.ok = true;
        result.ops.assign(static_cast<std::size_t>(m), 'I');
        result.ops.append(static_cast<std::size_t>(n), 'D');
        result.cost = m + n;
        result.refEnd = n;
        return result;
    }
    int band = std::max(8, extraBand);
    std::uint64_t cells = 0;
    for (;;) {
        const int lo = std::max(-m, std::min(0, n - m) - band);
        const int hi = std::min(n, std::max(0, n - m) + band);
        Alignment attempt;
        const bool ok = affineBanded(a, b, lo, hi, attempt);
        cells += attempt.cells;
        const bool full = lo <= -m && hi >= n;
        // Një rrugë jashtë brezit kërkon >= band baza gap shtesë, pra kosto >= band * zgjatja.
        if (ok && (full || affineCost(attempt.ops) <= band * kGapExtendCost)) {
            result = attempt;
            break;
        }
        if (full) {
            result = attempt;
            break;
        }
        band *= 2;
    }
    result.cells = cells;
    return result;
}

ScoredAlignment alignScored(const char* q, int m, const char* t, int n, int diagLo, int diagHi,
                            EndMode mode, int xDrop, int mismatchPenalty, int gapPenalty) {
    ScoredAlignment result;
    if (m <= 0 || n <= 0) return result;
    diagLo = std::max(diagLo, -m);
    diagHi = std::min(diagHi, n);
    if (mode == EndMode::Extension) {
        diagLo = std::min(diagLo, 0);
        diagHi = std::max(diagHi, 0);
    }
    if (diagLo > diagHi) return result;
    const int width = diagHi - diagLo + 1;
    static thread_local std::vector<std::uint8_t> directions;   // 0 diag, 1 lart (I), 2 majtas (D), 3 fillim
    static thread_local std::vector<int> previous;
    static thread_local std::vector<int> current;
    const std::size_t cellsNeeded = static_cast<std::size_t>(m + 1) * static_cast<std::size_t>(width);
    if (directions.size() < cellsNeeded) directions.resize(cellsNeeded);
    if (static_cast<int>(previous.size()) < width) {
        previous.resize(static_cast<std::size_t>(width));
        current.resize(static_cast<std::size_t>(width));
    }
    const int firstRow = std::max(0, -diagHi);
    const int lastRow = std::min(m, n - diagLo);
    int previousLo = 1;
    int previousHi = 0;
    int bestScore = kNegative;
    int bestI = -1;
    int bestD = 0;
    for (int i = firstRow; i <= lastRow; ++i) {
        const int lo = std::max(diagLo, -i);
        const int hi = std::min(diagHi, n - i);
        if (lo > hi) break;
        std::uint8_t* rowDirections = directions.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(width);
        int rowBest = kNegative;
        for (int d = lo; d <= hi; ++d) {
            const int j = i + d;
            int score = kNegative;
            std::uint8_t direction = 8;   // bitët: 1 diag, 2 lart (I), 4 majtas (D), 8 fillim
            const bool startCell = (mode == EndMode::Overlap) ? (i == 0 || j == 0) : (i == 0 && j == 0);
            if (startCell) {
                score = 0;
            } else {
                int diagScore = kNegative;
                int upScore = kNegative;
                int leftScore = kNegative;
                if (i > 0 && j > 0 && d >= previousLo && d <= previousHi) {
                    const int p = previous[static_cast<std::size_t>(d - diagLo)];
                    if (p > kNegative) diagScore = p + (sameBase(q[i - 1], t[j - 1]) ? 1 : -mismatchPenalty);
                }
                if (i > 0 && d + 1 >= previousLo && d + 1 <= previousHi) {
                    const int p = previous[static_cast<std::size_t>(d + 1 - diagLo)];
                    if (p > kNegative) upScore = p - gapPenalty;
                }
                if (j > 0 && d - 1 >= lo) {
                    const int p = current[static_cast<std::size_t>(d - 1 - diagLo)];
                    if (p > kNegative) leftScore = p - gapPenalty;
                }
                score = std::max(diagScore, std::max(upScore, leftScore));
                direction = 0;
                if (score > kNegative) {
                    // Ruhen të gjitha lëvizjet optimale, që traceback-u të zgjedhë gap-e të vazhduara.
                    if (diagScore == score) direction |= 1;
                    if (upScore == score) direction |= 2;
                    if (leftScore == score) direction |= 4;
                }
            }
            // X-drop: qelizat shumë më të dobëta se më e mira deri tani nuk vazhdohen.
            if (mode == EndMode::Extension && score > kNegative && bestScore > kNegative && score < bestScore - xDrop)
                score = kNegative;
            current[static_cast<std::size_t>(d - diagLo)] = score;
            rowDirections[d - diagLo] = direction;
            ++result.cells;
            if (score <= kNegative) continue;
            rowBest = std::max(rowBest, score);
            const bool endCell = (mode == EndMode::Overlap) ? (i == m || j == n) : true;
            if (endCell && (score > bestScore || (score == bestScore && mode == EndMode::Extension && i > bestI))) {
                bestScore = score;
                bestI = i;
                bestD = d;
            }
        }
        std::swap(previous, current);
        previousLo = lo;
        previousHi = hi;
        if (rowBest <= kNegative) break;   // asnjë qelizë e gjallë: s'ka vazhdim
    }
    if (bestI < 0) return result;

    int i = bestI;
    int j = bestI + bestD;
    result.qEnd = i;
    result.tEnd = j;
    result.score = bestScore;
    result.ops.reserve(static_cast<std::size_t>(i + 16));
    char last = 'M';
    for (;;) {
        const int d = j - i;
        const std::uint8_t direction =
            directions[static_cast<std::size_t>(i) * static_cast<std::size_t>(width) + static_cast<std::size_t>(d - diagLo)];
        if (direction & 8) break;
        // Preferenca: vazhdo gap-in aktual; pastaj diagonalja (gap-et shtyhen majtas).
        char move = 'D';
        if (last == 'I' && (direction & 2)) move = 'I';
        else if (last == 'D' && (direction & 4)) move = 'D';
        else if (direction & 1) move = 'M';
        else if (direction & 2) move = 'I';
        if (move == 'M') {
            const bool match = sameBase(q[i - 1], t[j - 1]);
            result.ops.push_back(match ? 'M' : 'X');
            if (!match) ++result.errors;
            --i;
            --j;
            last = 'M';
        } else if (move == 'I') {
            result.ops.push_back('I');
            ++result.errors;
            --i;
            last = 'I';
        } else {
            result.ops.push_back('D');
            ++result.errors;
            --j;
            last = 'D';
        }
    }
    std::reverse(result.ops.begin(), result.ops.end());
    result.qStart = i;
    result.tStart = j;
    result.ok = true;
    return result;
}

long long editDistanceLV(const std::string& a, const std::string& b, long long maxDistance) {
    const long long n = static_cast<long long>(a.size());
    const long long m = static_cast<long long>(b.size());
    const long long target = m - n;   // diagonalja e qelizës fundore (k = j - i)
    if (maxDistance < 0) maxDistance = n + m;
    if ((target < 0 ? -target : target) > maxDistance) return -1;
    maxDistance = std::min(maxDistance, std::max(n, m));
    const long long offset = maxDistance + 1;
    const std::size_t size = static_cast<std::size_t>(2 * maxDistance + 3);
    std::vector<long long> previous(size, -1);
    std::vector<long long> current(size, -1);
    const char* pa = a.data();
    const char* pb = b.data();

    auto slide = [&](long long i, long long k) {
        while (i < n && i + k < m && pa[i] == pb[i + k]) ++i;
        return i;
    };

    // d = 0
    previous[static_cast<std::size_t>(offset)] = slide(0, 0);
    if (target == 0 && previous[static_cast<std::size_t>(offset)] >= n) return 0;
    long long previousLo = 0;
    long long previousHi = 0;
    for (long long d = 1; d <= maxDistance; ++d) {
        const long long lo = std::max(-d, -n);
        const long long hi = std::min(d, m);
        for (long long k = lo; k <= hi; ++k) {
            long long best = -1;
            if (k >= previousLo && k <= previousHi) {   // zëvendësim
                const long long v = previous[static_cast<std::size_t>(k + offset)];
                if (v >= 0) best = std::max(best, v + 1);
            }
            if (k - 1 >= previousLo && k - 1 <= previousHi) {   // inserim në b (j + 1)
                const long long v = previous[static_cast<std::size_t>(k - 1 + offset)];
                if (v >= 0) best = std::max(best, v);
            }
            if (k + 1 >= previousLo && k + 1 <= previousHi) {   // fshirje nga a (i + 1)
                const long long v = previous[static_cast<std::size_t>(k + 1 + offset)];
                if (v >= 0) best = std::max(best, v + 1);
            }
            if (best < 0) {
                current[static_cast<std::size_t>(k + offset)] = -1;
                continue;
            }
            best = std::min(best, n);
            best = std::min(best, m - k);
            if (best < std::max(0LL, -k)) {
                current[static_cast<std::size_t>(k + offset)] = -1;
                continue;
            }
            best = slide(best, k);
            current[static_cast<std::size_t>(k + offset)] = best;
            if (k == target && best >= n) return d;
        }
        std::swap(previous, current);
        previousLo = lo;
        previousHi = hi;
    }
    return -1;
}

int editDistance(const std::string& first, const std::string& second) {
    std::vector<int> previous(second.size() + 1);
    std::vector<int> current(second.size() + 1);
    for (std::size_t j = 0; j <= second.size(); ++j) previous[j] = static_cast<int>(j);
    for (std::size_t i = 1; i <= first.size(); ++i) {
        current[0] = static_cast<int>(i);
        for (std::size_t j = 1; j <= second.size(); ++j) {
            const int substitution = previous[j - 1] + (first[i - 1] != second[j - 1] ? 1 : 0);
            current[j] = std::min({previous[j] + 1, current[j - 1] + 1, substitution});
        }
        previous.swap(current);
    }
    return previous[second.size()];
}
