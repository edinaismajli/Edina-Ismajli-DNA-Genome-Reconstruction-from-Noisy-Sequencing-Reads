"""Korrigjimi i gabimeve me votim të shumicës (konsensus).

Çdo read vendoset në contig, dhe për çdo pozicion numërohen "votat" e reads: A, C, G, T ose
fshirje ('-'). Fiton aleli me më shumë vota. Gabimet e sekuencimit janë të rastësishme dhe të
rralla në çdo read, prandaj humbasin votimin; një mutacion i vërtetë gjendet në të gjitha reads.
"""

from collections import Counter

from dna_utils import reverse_complement
from overlap import align, best_shifts, build_index, count_shifts, overlap_region

ALLELES = 'ACGT-'


def place_read(seq, index, contigs, k, max_error_rate):
    """Gjen ku ndodhet read-i në contigs (provohen të dy drejtimet) dhe e rreshton.

    Kthen (contig, reverse, query, read_start, contig_start, ops) ose None.
    """
    best = None
    for reverse in (False, True):
        query = reverse_complement(seq) if reverse else seq
        # Mjafton çdo k-mer i dytë i read-it, sepse indeksi i contigs ka të gjitha pozicionet.
        for c, shift, votes in best_shifts(count_shifts(query, k, index, 2), 2):
            if best is None or votes > best[0]:
                best = (votes, c, shift, reverse, query)
        if best is not None and best[0] >= 10:   # vendi u gjet qartë: drejtimi tjetër s'provohet
            break
    if best is None:
        return None
    votes, c, shift, reverse, query = best
    contig = contigs[c]
    minimum = min(30, len(query))
    a_start, a_end, b_start, b_end = overlap_region(len(query), len(contig), shift)
    if a_end - a_start < minimum:
        return None
    pairs = list(zip(query[a_start:a_end], contig[b_start:b_end]))
    mismatches = sum(1 for x, y in pairs if x != y)
    if mismatches <= max_error_rate / 2 * len(pairs):       # i shpejtë: pa inserime/fshirje
        ops = ''.join('M' if x == y else 'X' for x, y in pairs)
    else:                                                    # programim dinamik në brez
        result = align(query, contig, shift, 8)
        if result is None:
            return None
        a_start, a_end, b_start, b_end, errors, ops = result
        if a_end - a_start < minimum or errors > max_error_rate * max(a_end - a_start, b_end - b_start):
            return None
    return c, reverse, query, a_start, b_start, ops


def add_votes(column_votes, insertions, c, query, weights, read_start, contig_start, ops):
    """Shton votat e një read-i: çdo bazë voton për pozicionin e saj në contig."""
    i, j, p = read_start, contig_start, 0
    while p < len(ops):
        op = ops[p]
        if op in 'MX':
            if query[i] in 'ACGT':
                column_votes[c][j][ALLELES.index(query[i])] += weights[i]
            i, j, p = i + 1, j + 1, p + 1
        elif op == 'D':                     # baza e contig-ut mungon në read: votë për fshirje
            column_votes[c][j][4] += weights[max(0, i - 1)]
            j, p = j + 1, p + 1
        else:                               # 'I': read-i ka baza që contig-u nuk i ka
            start = i
            while p < len(ops) and ops[p] == 'I':
                i, p = i + 1, p + 1
            bases = query[start:i]
            insertions[(c, j, bases)] += sum(weights[start:i]) / len(bases)


def build_consensus(contig, votes, best_insertion):
    """Contig-u i ri: për çdo pozicion aleli me më shumë vota (në barazim mbetet baza e vjetër).
    Një inserim pranohet kur e kanë më shumë se gjysma e reads që e kalojnë vendin."""
    new, changes = [], 0
    for p, base in enumerate(contig):
        if p in best_insertion:
            bases, weight = best_insertion[p]
            spanning = min(sum(votes[p - 1]), sum(votes[p])) if p > 0 else sum(votes[p])
            if weight > spanning / 2:
                new.append(bases)
                changes += len(bases)
        column = votes[p]
        if sum(column) == 0:                # asnjë read këtu: mbetet baza e vjetër
            new.append(base)
            continue
        best = ALLELES.index(base) if base in 'ACGT' else 0
        for allele in range(5):
            if column[allele] > column[best]:
                best = allele
        if ALLELES[best] != base:
            changes += 1
        if best != 4:                       # 4 = fshirje: baza hiqet
            new.append(ALLELES[best])
    return ''.join(new), changes


def polish(contigs, reads, rounds=2, k=15, max_error_rate=0.15, use_qualities=True, skip=None):
    """Përmirëson contigs me `rounds` raunde votimi; një kalim i fundit vetëm numëron votat.

    reads: lista me (emri, sekuenca, cilësitë). skip: reads që nuk votojnë (p.sh. dublikatat).
    Pesha e votës: Q / 10 kur ka cilësi (baza e sigurt peshon më shumë), përndryshe 1.
    Kthen (contigs, support): support ka për çdo contig listat 'depth' (sa reads e mbulojnë
    pozicionin), 'agree' (sa reads kanë bazën e contig-ut) dhe 'insertions' (sa reads kanë baza
    shtesë para pozicionit), si dhe numrat e korrigjimeve, të reads të vendosura dhe vendet e përziera.
    """
    skip = skip or set()
    support = {'corrections': 0}
    for round_number in range(rounds + 1):
        last = round_number == rounds
        index = build_index(contigs, k, 1)
        votes = [[[0.0] * 5 for _ in contig] for contig in contigs]
        insertions = Counter()
        mapped = incorporated = 0
        for r, (name, seq, qual) in enumerate(reads):
            if r in skip and not last:
                continue
            placed = place_read(seq, index, contigs, k, max_error_rate)
            if placed is None:
                continue
            c, reverse, query, read_start, contig_start, ops = placed
            if last:
                mapped += 1
                aligned = sum(1 for op in ops if op != 'D')
                if aligned >= len(seq) / 2:
                    incorporated += 1
            if r in skip:
                continue
            if last or not (use_qualities and qual):
                weights = [1.0] * len(query)          # kalimi i fundit numëron reads
            else:
                weights = [max(0.1, q / 10.0) for q in (qual[::-1] if reverse else qual)]
            add_votes(votes, insertions, c, query, weights, read_start, contig_start, ops)
        best_insertion = [{} for _ in contigs]          # për çdo pozicion inserimi me më shumë vota
        for (c, p, bases), weight in insertions.items():
            if p < len(contigs[c]) and weight > best_insertion[c].get(p, ('', 0.0))[1]:
                best_insertion[c][p] = (bases, weight)
        if not last:
            polished = []
            for c, contig in enumerate(contigs):
                new_contig, changes = build_consensus(contig, votes[c], best_insertion[c])
                polished.append(new_contig)
                support['corrections'] += changes
            contigs = polished
            continue
        # Kalimi i fundit: mbështetja për çdo pozicion (përdoret nga variantet) dhe vendet e përziera.
        support['depth'], support['agree'], support['insertions'] = [], [], []
        support['mixed'] = []
        for c, contig in enumerate(contigs):
            depth = [int(sum(column)) for column in votes[c]]
            agree = [int(votes[c][p][ALLELES.index(b)]) if b in 'ACGT' else 0 for p, b in enumerate(contig)]
            inserted = [0] * len(contig)
            for (cc, p, bases), count in insertions.items():
                if cc == c and p < len(contig):
                    inserted[p] += int(count)
            support['depth'].append(depth)
            support['agree'].append(agree)
            support['insertions'].append(inserted)
            for p, base in enumerate(contig):   # aleli i dytë i fortë: p.sh. SNP heterozigot
                others = [(votes[c][p][a], ALLELES[a]) for a in range(5) if ALLELES[a] != base]
                count, allele = max(others)
                if count >= 3 and count >= 0.25 * depth[p]:
                    support['mixed'].append((c, p, base, allele, depth[p], int(count)))
        support['mapped'] = mapped
        support['incorporated'] = incorporated
        total_depth = sum(sum(d) for d in support['depth'])
        total_bases = sum(len(contig) for contig in contigs)
        support['mean_depth'] = total_depth / total_bases if total_bases else 0.0
    return contigs, support
