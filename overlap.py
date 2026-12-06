"""Mbivendosjet e reads: edit distance, indeksi i k-mer-ave dhe kontrolli i çifteve."""

from collections import Counter, namedtuple

from algorithms import median

# Brinja e grafit: fundi i read-it `source` përputhet me fillimin e read-it `target`.
# target_end = ku mbaron mbivendosja në `target` (pjesa e re e target-it fillon aty).
Edge = namedtuple('Edge', 'source target length errors target_end')


def edit_distance(a, b):
    """Edit distance (Levenshtein): sa zëvendësime, inserime dhe fshirje duhen që a të bëhet b.

    Relacioni i rekurencës (programim dinamik):
        D[i][0] = i,   D[0][j] = j
        D[i][j] = min( D[i-1][j] + 1,                         # fshirje
                       D[i][j-1] + 1,                         # inserim
                       D[i-1][j-1] + (0 nëse a[i-1] == b[j-1], përndryshe 1) )
    Koha O(len(a) · len(b)). Hapësira O(len(b)), sepse ruhen vetëm dy rreshta të tabelës.
    """
    previous = list(range(len(b) + 1))
    for i in range(1, len(a) + 1):
        current = [i] + [0] * len(b)
        for j in range(1, len(b) + 1):
            cost = 0 if a[i - 1] == b[j - 1] else 1
            current[j] = min(previous[j] + 1, current[j - 1] + 1, previous[j - 1] + cost)
        previous = current
    return previous[len(b)]


def align(a, b, shift, band, mode='overlap'):
    """Rreshtimi i a me b me programim dinamik, vetëm brenda një brezi diagonalesh.

    shift: zhvendosja e pritur, a[x] përputhet afërsisht me b[x - shift].
    Pikët: +1 për përputhje, -1 për çdo gabim:
        S[i][j] = max( S[i-1][j-1] + (+1 ose -1),   # diagonale: përputhje ose zëvendësim
                       S[i-1][j]   - 1,              # baza a[i-1] mungon në b  ('I')
                       S[i][j-1]   - 1 )             # baza b[j-1] mungon në a  ('D')
    mode='overlap': rreshtimi fillon në rreshtin ose kolonën e parë dhe mbaron në rreshtin ose
                    kolonën e fundit pa kosto (gjen mbivendosjet dhe përmbajtjet);
    mode='prefix':  fillon te a[0] dhe b[0] dhe mbaron kur mbaron a (fundi i b është i lirë).
    Llogariten vetëm qelizat me j - i në [-shift - band, -shift + band], prandaj koha është
    O(len(a) · band) në vend të O(len(a) · len(b)).
    Kthen (a_start, a_end, b_start, b_end, errors, ops) ose None;
    ops: 'M' përputhje, 'X' zëvendësim, 'I' bazë vetëm në a, 'D' bazë vetëm në b.
    """
    m, n = len(a), len(b)
    free_ends = mode == 'overlap'
    lo = -shift - band               # diagonalja e parë e brezit
    width = 2 * band + 1
    NEG = -10 ** 9                   # qelizë e paarritshme
    moves = bytearray((m + 1) * width)   # nga erdhi çdo qelizë: 0 fillim, 1 diag, 2 lart, 3 majtas
    previous = [NEG] * width
    best_score, best_i, best_j = NEG, -1, -1
    for i in range(m + 1):
        current = [NEG] * width
        # Brenda brezit merren vetëm qelizat që janë brenda tabelës: 0 <= j <= n.
        x_first = max(0, -i - lo)
        x_last = min(width - 1, n - i - lo)
        a_char = a[i - 1] if i > 0 else ''
        for x in range(x_first, x_last + 1):
            j = i + lo + x           # kolona e qelizës (i, j); x = (j - i) - lo
            if i == 0 or j == 0:
                if free_ends or j == i:          # qeliza e fillimit (pikët 0)
                    current[x] = 0
                    continue
            score, move = NEG, 0
            if i > 0 and j > 0 and previous[x] > NEG:                    # nga (i-1, j-1)
                score = previous[x] + (1 if a_char == b[j - 1] else -1)
                move = 1
            if i > 0 and x + 1 < width and previous[x + 1] - 1 > score:  # nga (i-1, j)
                score, move = previous[x + 1] - 1, 2
            if x > 0 and current[x - 1] - 1 > score:                     # nga (i, j-1)
                score, move = current[x - 1] - 1, 3
            current[x] = score
            moves[i * width + x] = move
        # Qelizat ku rreshtimi mund të mbarojë: rreshti i fundit (i = m), dhe me skaje të lira
        # edhe kolona e fundit (j = n).
        if i == m:
            for x in range(x_first, x_last + 1):
                if current[x] > best_score:
                    best_score, best_i, best_j = current[x], i, i + lo + x
        elif free_ends and 0 <= n - i - lo < width and current[n - i - lo] > best_score:
            best_score, best_i, best_j = current[n - i - lo], i, n
        previous = current
    if best_i < 0:
        return None
    # Kthimi mbrapsht (traceback): nga qeliza më e mirë ndjekim drejtimet deri te fillimi.
    i, j = best_i, best_j
    ops = []
    while True:
        move = moves[i * width + (j - i - lo)]
        if move == 0:
            break
        if move == 1:
            ops.append('M' if a[i - 1] == b[j - 1] else 'X')
            i, j = i - 1, j - 1
        elif move == 2:
            ops.append('I')
            i -= 1
        else:
            ops.append('D')
            j -= 1
    ops.reverse()
    errors = sum(1 for op in ops if op != 'M')
    return i, best_i, j, best_j, errors, ''.join(ops)


def build_index(sequences, k, step):
    """Indeksi i k-mer-ave (fjalor): k-mer -> lista me (sekuenca, pozicioni).

    Ruhet vetëm çdo k-mer i `step`-të i çdo sekuence (pozicionet 0, step, 2·step, ...);
    sekuenca që kërkohet përdor të gjithë k-mer-at e saj. Koha O(N), N = numri i bazave.
    """
    index = {}
    for s, seq in enumerate(sequences):
        for pos in range(0, len(seq) - k + 1, step):
            kmer = seq[pos:pos + k]
            if 'N' not in kmer:
                index.setdefault(kmer, []).append((s, pos))
    return index


def remove_repeats(index):
    """Heq k-mer-at që shfaqen shumë herë (vijnë nga rajonet e përsëritura dhe japin kandidatë
    të rremë). Pragu = 10 × mediana e numrit të shfaqjeve, të paktën 20. Kthen k-mer-at e hequr."""
    counts = [len(hits) for hits in index.values() if len(hits) >= 2]
    limit = max(20, 10 * median(counts)) if counts else 20
    removed = set(kmer for kmer, hits in index.items() if len(hits) > limit)
    for kmer in removed:
        del index[kmer]
    return removed


def count_shifts(query, k, index, step=1):
    """Për çdo k-mer të query-t (çdo të `step`-tin) që gjendet në indeks voton për
    (sekuencën, zhvendosjen), ku zhvendosja = pozicioni në query - pozicioni në sekuencën tjetër."""
    votes = Counter()
    for pos in range(0, len(query) - k + 1, step):
        for target, target_pos in index.get(query[pos:pos + k], ()):
            votes[(target, pos - target_pos)] += 1
    return votes


def best_shifts(votes, min_shared, min_target=0):
    """Për çdo sekuencë merr zhvendosjen me më shumë vota (moda). Kthen listën
    (sekuenca, zhvendosja, votat) për sekuencat me indeks >= min_target dhe votat >= min_shared."""
    best = {}
    for (target, shift), count in votes.items():
        if target >= min_target and count > best.get(target, (0, 0))[0]:
            best[target] = (count, shift)
    return [(t, shift, count) for t, (count, shift) in sorted(best.items()) if count >= min_shared]


def overlap_region(len_a, len_b, shift):
    """Pjesët që mbivendosen kur a[x] përputhet me b[x - shift]: (a_start, a_end, b_start, b_end)."""
    a_start = max(0, shift)
    a_end = min(len_a, shift + len_b)
    return a_start, a_end, a_start - shift, a_end - shift


def compare_reads(a, b, shift, max_error_rate, band=6):
    """Krahason dy reads në zhvendosjen e dhënë nga indeksi.

    1. Krahasim i shpejtë bazë për bazë. Mjafton kur nuk ka inserime ose fshirje.
    2. Nëse ka shumë ndryshime (shenjë për një inserim ose fshirje), përdoret programimi dinamik.
    Kthen (a_start, a_end, b_start, b_end, errors) ose None.
    """
    a_start, a_end, b_start, b_end = overlap_region(len(a), len(b), shift)
    if a_end <= a_start:
        return None
    mismatches = sum(1 for x, y in zip(a[a_start:a_end], b[b_start:b_end]) if x != y)
    if mismatches <= max_error_rate / 2 * (a_end - a_start):
        return a_start, a_end, b_start, b_end, mismatches
    result = align(a, b, shift, band)
    if result is None:
        return None
    return result[:5]


def find_overlaps(reads, k, step, min_overlap, max_error_rate, min_shared=2, naive=False):
    """Gjen mbivendosjet mes reads (të gjitha në të njëjtin drejtim).

    Me indeks: për çdo read gjenden vetëm reads me k-mer-a të përbashkët (kandidatët).
    Naive: çdo çift reads krahasohet (n(n-1)/2 çifte). Të dyja japin të njëjtin rezultat.
    Kthen (edges, contained, stats). contained[r] = True kur read-i r është i tëri brenda një
    read-i tjetër: ai nuk shton sekuencë të re, prandaj nuk hyn në graf.
    """
    n = len(reads)
    index = build_index(reads, k, step)
    removed = remove_repeats(index)
    per_read = []                       # vetëm për metodën naive: k-mer-at e çdo read-i veç e veç
    if naive:
        per_read = [build_index([seq], k, step) for seq in reads]
        for lookup in per_read:
            for kmer in removed & set(lookup):
                del lookup[kmer]
    edges, contained = [], [False] * n
    stats = {'pairs_compared': 0, 'verified': 0, 'dovetails': 0, 'containments': 0,
             'length_sum': 0, 'identity_sum': 0.0}
    for i in range(n):
        a = reads[i]
        if naive:
            candidates = []
            for j in range(i + 1, n):   # çdo çift: krahasohen k-mer-at e të dy reads
                stats['pairs_compared'] += 1
                votes = count_shifts(a, k, per_read[j])   # indeksi i vetëm read-it j (sekuenca 0)
                for _, shift, count in best_shifts(votes, min_shared):
                    candidates.append((j, shift, count))
        else:
            if contained[i]:
                continue
            candidates = best_shifts(count_shifts(a, k, index), min_shared, i + 1)
            stats['pairs_compared'] += len(candidates)
        for j, shift, votes in candidates:
            if contained[i]:
                break
            if contained[j]:
                continue
            b = reads[j]
            stats['verified'] += 1
            result = compare_reads(a, b, shift, max_error_rate)
            if result is None:
                continue
            a_start, a_end, b_start, b_end, errors = result
            length = max(a_end - a_start, b_end - b_start)
            if length < min_overlap or errors > max_error_rate * length:
                continue
            stats['length_sum'] += length
            stats['identity_sum'] += 1 - errors / length
            a_inside = a_start == 0 and a_end == len(a)   # a rreshtohet i tëri
            b_inside = b_start == 0 and b_end == len(b)
            if a_inside and (not b_inside or len(a) < len(b)):
                contained[i] = True
                stats['containments'] += 1
            elif b_inside:
                contained[j] = True
                stats['containments'] += 1
            elif b_start == 0 and a_end == len(a):        # fundi i a = fillimi i b
                edges.append(Edge(i, j, length, errors, b_end))
                stats['dovetails'] += 1
            elif a_start == 0 and b_end == len(b):        # fundi i b = fillimi i a
                edges.append(Edge(j, i, length, errors, a_end))
                stats['dovetails'] += 1
    edges = [e for e in edges if not contained[e.source] and not contained[e.target]]
    found = stats['dovetails'] + stats['containments']
    stats['overlaps'] = found
    stats['mean_length'] = stats['length_sum'] / found if found else 0.0
    stats['mean_identity'] = stats['identity_sum'] / found if found else 0.0
    stats['all_pairs'] = n * (n - 1) // 2
    return edges, contained, stats
