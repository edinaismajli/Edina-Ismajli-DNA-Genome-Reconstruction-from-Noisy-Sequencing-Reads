"""Testet: çdo algoritëm krahasohet me një version të thjeshtë ose me një rezultat të njohur.

Përdorimi:  python3 tests.py        (rreth 1 minutë)
"""

import os
import random
import shutil
import sys
import tempfile
import time

from algorithms import least_squares_slope, median, merge_sort, phred_to_error
from consensus import polish
from debruijn import debruijn_assemble
from dna_utils import clean, read_sequences, reverse_complement, write_fasta, write_fastq
from evaluate import compare_mutations, evaluate, n50
from graph import exact_path, greedy_paths, orient_reads, spell
from main import assemble
from overlap import Edge, align, best_shifts, build_index, count_shifts, edit_distance, find_overlaps
from simulate import add_mutations, make_reads, random_dna
from variants import call_mutations

HERE = os.path.dirname(os.path.abspath(__file__))
SAMPLE_RESULT = ('ATGCCCCAACTAAATACTACCGTATGGCCCACCATAATTACCCCCATACTCCTTACACTATTCCTCATCACCCAACTAAA'
                 'AATATTAAACACAAACTACCACCTACCTCCCTCACCAAAGCCCATAAAAATAAAAAATTATAACAAACCCTGAGAACCAA'
                 'AATGAACGAAAATCTGTTCGCTTCATTCATTGCCCCCACAATCCTAG')


def mutate(rng, seq, edits):
    """Bën `edits` ndryshime të rastësishme (zëvendësim, inserim ose fshirje)."""
    seq = list(seq)
    for _ in range(edits):
        if not seq:
            break
        p = rng.randrange(len(seq))
        kind = rng.randrange(3)
        if kind == 0:
            seq[p] = rng.choice('ACGT')
        elif kind == 1:
            seq.insert(p, rng.choice('ACGT'))
        else:
            del seq[p]
    return ''.join(seq)


def tiled_reads(rng, genome, length, step):
    """Reads pa gabime çdo `step` baza; gjysma në vargun tjetër (reverse-complement)."""
    reads = []
    for start in range(0, len(genome) - length + 1, step):
        read = genome[start:start + length]
        reads.append(reverse_complement(read) if rng.random() < 0.5 else read)
    return reads


def edit_distance_recursive(a, b):
    """Rekurenca e edit distance pa programim dinamik (shumë e ngadaltë: vetëm për fjalë të shkurtra)."""
    if not a:
        return len(b)
    if not b:
        return len(a)
    cost = 0 if a[-1] == b[-1] else 1
    return min(edit_distance_recursive(a[:-1], b) + 1, edit_distance_recursive(a, b[:-1]) + 1,
               edit_distance_recursive(a[:-1], b[:-1]) + cost)


def align_brute(a, b, mode):
    """E gjithë tabela e programimit dinamik, pa brez (për krahasim me align)."""
    m, n, NEG = len(a), len(b), -10 ** 9
    S = [[NEG] * (n + 1) for _ in range(m + 1)]
    best = NEG
    for i in range(m + 1):
        for j in range(n + 1):
            if (i == 0 and j == 0) or (mode == 'overlap' and (i == 0 or j == 0)):
                s = 0
            else:
                s = NEG
                if i and j:
                    s = max(s, S[i - 1][j - 1] + (1 if a[i - 1] == b[j - 1] else -1))
                if i:
                    s = max(s, S[i - 1][j] - 1)
                if j:
                    s = max(s, S[i][j - 1] - 1)
            S[i][j] = s
            if (i == m or j == n) if mode == 'overlap' else i == m:
                best = max(best, s)
    return best


# --------------------------------------------------------------------------- testet

def test_sorting_and_numbers():
    rng = random.Random(1)
    for _ in range(100):
        values = [rng.randrange(50) for _ in range(rng.randrange(60))]
        assert merge_sort(values) == sorted(values)
    pairs = [(rng.randrange(3), i) for i in range(50)]           # e qëndrueshme
    ordered = merge_sort(pairs, key=lambda p: p[0])
    assert all(x[1] < y[1] for x, y in zip(ordered, ordered[1:]) if x[0] == y[0])
    assert median([5, 1, 3]) == 3 and median([4, 1, 3, 2]) == 2.5
    assert abs(least_squares_slope([1, 2, 3, 4], [5, 7, 9, 11]) - 2) < 1e-9
    assert abs(phred_to_error(20) - 0.01) < 1e-12


def test_dna_utils():
    assert reverse_complement('ACGTT') == 'AACGT'
    assert reverse_complement(reverse_complement('ACCGTAN')) == 'ACCGTAN'
    assert clean('acg tu-x N') == 'ACGTTN'


def test_edit_distance():
    rng = random.Random(2)
    for _ in range(200):
        a = random_dna(rng, rng.randrange(7))
        b = mutate(rng, a, 2) if rng.random() < 0.5 else random_dna(rng, rng.randrange(7))
        assert edit_distance(a, b) == edit_distance_recursive(a, b)
    assert edit_distance('ACGT', 'AGTT') == 2


def test_align():
    rng = random.Random(3)
    for _ in range(400):
        a = random_dna(rng, rng.randint(1, 30))
        b = mutate(rng, a[rng.randrange(len(a)):], 2) + random_dna(rng, rng.randrange(8)) if rng.random() < 0.6 \
            else random_dna(rng, rng.randint(1, 30))
        b = b or 'A'
        mode = rng.choice(['overlap', 'prefix'])
        a_start, a_end, b_start, b_end, errors, ops = align(a, b, 0, len(a) + len(b), mode)
        score = sum(1 if op == 'M' else -1 for op in ops)
        assert score == align_brute(a, b, mode)
        assert errors == sum(1 for op in ops if op != 'M')
        assert a_end - a_start == sum(1 for op in ops if op != 'D')
        assert b_end - b_start == sum(1 for op in ops if op != 'I')


def test_index_and_candidates():
    rng = random.Random(4)
    sequences = [random_dna(rng, 200) for _ in range(30)]
    index = build_index(sequences, 13, 3)
    query = list(sequences[7][50:170])
    query[30] = 'A' if query[30] != 'A' else 'C'                 # dy gabime
    query[90] = 'A' if query[90] != 'A' else 'C'
    found = best_shifts(count_shifts(''.join(query), 13, index), 2)
    assert (7, -50) in [(target, shift) for target, shift, votes in found]


def test_overlaps_index_equals_naive():
    rng = random.Random(5)
    genome = random_dna(rng, 2000)
    reads = [genome[s:s + 120] for s in sorted(rng.randrange(1880) for _ in range(150))]
    reads = [mutate(rng, r, 1) for r in reads]
    edges1, contained1, stats1 = find_overlaps(reads, 15, 4, 30, 0.15)
    edges2, contained2, stats2 = find_overlaps(reads, 15, 4, 30, 0.15, naive=True)
    assert edges1 == edges2 and contained1 == contained2
    assert stats2['pairs_compared'] == 150 * 149 // 2
    assert stats1['pairs_compared'] * 3 < stats2['pairs_compared']


def test_orientation_and_paths():
    rng = random.Random(6)
    genome = random_dna(rng, 1500)
    reads = tiled_reads(rng, genome, 150, 70)
    oriented, flipped, conflicts = orient_reads(reads, 15, 4)
    assert conflicts == 0
    first_forward = oriented[0] in genome
    assert all((r in genome) == first_forward for r in oriented)  # të gjitha në të njëjtin drejtim
    edges, contained, stats = find_overlaps(oriented, 15, 4, 30, 0.10)
    paths = greedy_paths(len(oriented), edges, [True] * len(oriented))
    assert len(paths) == 1
    result = spell(paths[0], oriented)
    assert result in (genome[:len(result)], reverse_complement(genome[:len(result)]))
    few = oriented[:7]                                            # rruga e saktë: 7! = 5040 renditje
    e2, c2, s2 = find_overlaps(few, 15, 4, 30, 0.10)
    path, total, tried = exact_path(list(range(7)), e2)
    assert tried == 5040 and spell(path, few) == spell(greedy_paths(7, e2, [True] * 7)[0], few)


def test_greedy_is_not_always_optimal():
    # Brinjët: a->b 10, b->c 3, a->c 9, c->b 9. Greedy merr a->b dhe pastaj b->c (13);
    # zgjidhja optimale është a->c->b (18).
    edges = [Edge(0, 1, 10, 0, 0), Edge(1, 2, 3, 0, 0), Edge(0, 2, 9, 0, 0), Edge(2, 1, 9, 0, 0)]
    greedy = greedy_paths(3, edges, [True] * 3)
    assert sum(e.length for path in greedy for r, e in path[1:]) == 13
    path, total, tried = exact_path([0, 1, 2], edges)
    assert total == 18 and [r for r, e in path] == [0, 2, 1]


def test_debruijn_euler():
    rng = random.Random(7)
    genome = random_dna(rng, 3000)
    reads = [genome[s:s + 100] for s in range(0, 2901, 10)]
    contigs, stats = debruijn_assemble(reads, 25, min_count=1)
    assert contigs == [genome]                                     # një rrugë Euleri = gjenomi
    assert stats['branching'] == 0 and stats['unbalanced'] == 2


def test_consensus_corrects_errors():
    rng = random.Random(8)
    genome = random_dna(rng, 3000)
    reads = []
    for r in range(400):
        start = rng.randrange(2850)
        read = ''.join(b if rng.random() > 0.01 else rng.choice('ACGT') for b in genome[start:start + 150])
        reads.append(('r%d' % r, reverse_complement(read) if r % 2 else read, None))
    draft = list(genome)
    for p in (300, 900, 1500, 2100):                              # 4 zëvendësime
        draft[p] = 'A' if draft[p] != 'A' else 'C'
    draft.insert(1200, 'G')                                       # 1 inserim
    del draft[2500]                                               # 1 fshirje
    contigs, support = polish([''.join(draft)], reads)
    assert contigs[0] == genome
    assert support['mapped'] == 400 and not support['mixed']


def test_mutations_against_reference():
    rng = random.Random(9)
    reference = random_dna(rng, 3000)
    contig = reference[:500] + ('A' if reference[500] != 'A' else 'C') + reference[501:1500] + 'GGT' + \
        reference[1500:2500] + reference[2504:]                  # SNP, INS (3 baza), DEL (4 baza)
    mutations, covered = call_mutations([reverse_complement(contig)], reference, None)
    kinds = sorted((m['type'], len(m['ref']), len(m['alt'])) for m in mutations)
    assert kinds == [('DEL', 4, 0), ('INS', 0, 3), ('SNP', 1, 1)]
    assert covered == len(reference)


def test_evaluation():
    rng = random.Random(10)
    genome = random_dna(rng, 10000)
    assert evaluate([genome], genome)['edit_distance'] == 0
    edited = genome[:2000] + 'T' + genome[2000:6000] + genome[6002:]
    result = evaluate([reverse_complement(edited)], genome)
    assert result['edit_distance'] == 3 and result['misassemblies'] == 0
    chimera = genome[:3000] + genome[6000:9000]                    # dy pjesë larg njëra-tjetrës
    assert evaluate([chimera], genome)['misassemblies'] == 1
    assert n50([100, 50, 30, 20]) == 100 and n50([40, 30, 20, 10]) == 30
    truth = [(100, 'SNP', 'A', 'C', 'PASS'), (500, 'DEL', 'AA', '', 'PASS')]
    called = [(100, 'SNP', 'A', 'C', 'PASS'), (502, 'DEL', 'AA', '', 'PASS'), (700, 'SNP', 'G', 'T', 'PASS')]
    m = compare_mutations(truth, called)
    assert m['correct'] == 2 and abs(m['precision'] - 2 / 3) < 1e-9 and m['recall'] == 1.0


def test_simulator():
    rng = random.Random(11)
    reference = random_dna(rng, 20000)
    genome, mutations = add_mutations(rng, reference, 0.002, 0.001)
    assert len(genome) == len(reference) + sum(len(alt) - len(ref) for pos, kind, ref, alt in mutations)
    reads, truth = make_reads(rng, genome, coverage=10, error_rate=0.03)
    expected = sum(phred_to_error(q) for name, seq, qual in reads for q in qual) / sum(len(s) for _, s, _ in reads)
    assert abs(expected - 0.03) < 0.006                            # cilësitë janë të kalibruara


def test_read_files():
    folder = tempfile.mkdtemp()
    try:
        path = os.path.join(folder, 'a.fasta')
        with open(path, 'w') as f:
            f.write('>r1 tekst\nACGT\nacgu\n>r2\nGGNN\n')
        assert [(n, s) for n, s, q in read_sequences(path)] == [('r1', 'ACGTACGT'), ('r2', 'GGNN')]
        path = os.path.join(folder, 'b.fastq')
        write_fastq(path, [('q1', 'ACGTA', [40, 30, 2, 20, 10])])
        assert read_sequences(path) == [('q1', 'ACGTA', [40, 30, 2, 20, 10])]
        path = os.path.join(folder, 'c.txt')
        with open(path, 'w') as f:
            f.write('sequence\tclass\nATGCCC\t4\nTTGA\t1\n')
        assert [s for n, s, q in read_sequences(path)] == ['ATGCCC', 'TTGA']
        path = os.path.join(folder, 'd.fasta')
        write_fasta(path, ['x'], ['A' * 200])
        assert read_sequences(path)[0][1] == 'A' * 200
    finally:
        shutil.rmtree(folder)


def test_sample_reads():
    reads = read_sequences(os.path.join(HERE, 'examples', 'sample_reads.fasta'))
    for k, method in ((15, 'greedy'), (5, 'greedy'), (15, 'exact'), (15, 'greedy-naive')):
        contigs, report = assemble(reads, 30, k, 0.15, method.split('-')[0], naive=method.endswith('naive'))
        assert len(contigs) == 1 and contigs[0] in (SAMPLE_RESULT, reverse_complement(SAMPLE_RESULT))


def test_end_to_end():
    rng = random.Random(12)
    reference = random_dna(rng, 8000)
    genome, mutations = add_mutations(rng, reference, 0.002, 0.0005)
    reads, truth = make_reads(rng, genome, coverage=25, error_rate=0.01)
    contigs, report = assemble(reads, reference=reference)
    result = evaluate(contigs, genome)
    assert result['contigs'] == 1 and result['genome_fraction'] > 0.99 and result['edit_distance'] < 30
    called = [(m['pos'], m['type'], m['ref'], m['alt'], m['filter']) for m in report['mutations']]
    truth_list = [(pos, kind, ref, alt, 'PASS') for pos, kind, ref, alt in mutations]
    assert compare_mutations(truth_list, called)['f1'] >= 0.9
    assert report['overlaps']['pairs_compared'] * 20 < report['overlaps']['all_pairs']


def main():
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith('test_')]
    failed = 0
    started = time.time()
    for name, f in tests:
        t = time.time()
        try:
            f()
            print('[ OK ] %s (%.1f s)' % (name, time.time() - t))
        except AssertionError:
            failed += 1
            print('[DESHTOI] %s' % name)
    print('\n%d teste, %d deshtuan (%.0f s)' % (len(tests), failed, time.time() - started))
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
