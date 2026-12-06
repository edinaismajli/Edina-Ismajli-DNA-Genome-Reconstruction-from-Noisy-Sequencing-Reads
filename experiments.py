"""Eksperimentet: shkallëzueshmëria dhe ndikimi i parametrave.

Çdo eksperiment krijon të dhëna me të vërtetën e njohur, i rindërton dhe i vlerëson.
Rezultatet shkruhen në experiments/*.csv dhe experiments/results.md.

Përdorimi:  python3 experiments.py           (rreth 15 minuta)
            python3 experiments.py --quick   (rreth 3 minuta)
"""

import math
import os
import random
import sys
import time

from evaluate import compare_mutations, evaluate
from graph import exact_path, greedy_paths, spell
from main import assemble
from overlap import find_overlaps
from algorithms import least_squares_slope
from dna_utils import make_dir, peak_memory_mb
from simulate import add_mutations, make_reads, make_reference, random_dna

QUICK = '--quick' in sys.argv
SCALABILITY_ONLY = '--scalability-only' in sys.argv
LARGE = '--large' in sys.argv or SCALABILITY_ONLY
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'experiments')


def run(length, seq_error=0.01, seed=1, coverage=30, repeats=0, **options):
    """Simulim -> rindërtim -> vlerësim. seq_error = norma e gabimeve të sekuencimit;
    options shkojnë te assemble (p.sh. k, error_rate = pragu, method, naive). Kthen metrikat."""
    label = options.pop('label', '%d bp, %.0f%%' % (length, 100 * seq_error))
    rng = random.Random(seed)
    reference = make_reference(rng, length, repeats)
    genome, mutations = add_mutations(rng, reference)
    reads, truth = make_reads(rng, genome, coverage, error_rate=seq_error)
    started = time.time()
    contigs, report = assemble(reads, reference=reference, **options)
    seconds = time.time() - started
    result = evaluate(contigs, genome)
    truth_list = [(pos, kind, ref, alt, 'PASS') for pos, kind, ref, alt in mutations]
    called = [(m['pos'], m['type'], m['ref'], m['alt'], m['filter']) for m in report['mutations']]
    result.update(compare_mutations(truth_list, called))
    result['reads'] = len(reads)
    result['seconds'] = seconds
    result['memory_mb'] = peak_memory_mb()
    result['overlap_seconds'] = dict(report['times']).get('mbivendosjet', 0.0)
    result['k'] = report['k']
    result['threshold'] = report['error_rate']
    if 'overlaps' in report:
        result['pairs'] = report['overlaps']['pairs_compared']
        result['all_pairs'] = report['overlaps']['all_pairs']
        result['overlaps'] = report['overlaps']['overlaps']
    print('  %-28s %6.1f s  contigs=%-4d ED=%-6d F1=%.3f' % (
        label, seconds, result['contigs'], result['edit_distance'], result['f1']))
    sys.stdout.flush()
    return result


class Table:
    def __init__(self, name, title, columns, note=''):
        self.name, self.title, self.columns, self.note = name, title, columns, note
        self.rows = []

    def add(self, *values):
        self.rows.append([str(v) for v in values])

    def markdown(self):
        text = ['## ' + self.title, '', '| ' + ' | '.join(self.columns) + ' |',
                '|' + '---|' * len(self.columns)]
        text += ['| ' + ' | '.join(row) + ' |' for row in self.rows]
        if self.note:
            text += ['', self.note]
        return '\n'.join(text) + '\n\n'

    def csv(self):
        return '\n'.join([','.join(self.columns)] + [','.join(row) for row in self.rows]) + '\n'


def exponent(sizes, seconds):
    """Eksponenti b te koha ≈ c · n^b: pjerrësia e drejtëzës log(koha) = a + b·log(n)."""
    return least_squares_slope([math.log(n) for n in sizes], [math.log(t) for t in seconds])


def scalability():
    t = Table('scalability', 'Shkallëzueshmëria (mbulim 30x, gabim 1%)',
              ['Reads', 'Gjenomi', 'Çifte të krahasuara', 'Të gjitha çiftet', 'Koha (s)', 'Memoria (MB)',
               'Contigs', 'Edit distance', 'F1 mutacionet'])
    if LARGE:
        # 30x, reads ~150 bp: 1,000,000 bp produces about 200,000 reads.
        sizes = [2500, 5000, 10000, 20000, 40000, 80000, 200000, 500000, 1000000]
    else:
        sizes = [2500, 5000, 10000] if QUICK else [2500, 5000, 10000, 20000, 40000, 80000]
    reads, seconds = [], []
    for i, length in enumerate(sizes):
        r = run(length, seed=100 + i, label='%d bp' % length)
        t.add(r['reads'], length, r['pairs'], r['all_pairs'], '%.1f' % r['seconds'],
              '%.0f' % r['memory_mb'] if r['memory_mb'] else '-', r['contigs'], r['edit_distance'], '%.3f' % r['f1'])
        reads.append(r['reads'])
        seconds.append(r['seconds'])
    t.note = ('Eksponenti i kohës (katrorët më të vegjël mbi log-log): %.2f (1 = linear, 2 = kuadratik). '
              'Memoria është maksimumi i programit deri në atë rresht.' % exponent(reads, seconds))
    return t


def naive_comparison():
    t = Table('naive', 'Indeksi i k-mer-ave kundrejt krahasimit të të gjitha çifteve',
              ['Reads', 'Metoda', 'Çifte të krahasuara', 'Koha e mbivendosjeve (s)', 'Contigs', 'Edit distance'])
    sizes = [1000, 2000] if QUICK else [1000, 2000, 4000, 8000]
    times = {False: [], True: []}
    counts = []
    for i, length in enumerate(sizes):
        for naive in (False, True):
            r = run(length, seed=200 + i, naive=naive, label='%d bp %s' % (length, 'naive' if naive else 'indeks'))
            t.add(r['reads'], 'naive' if naive else 'indeks', r['pairs'], '%.2f' % r['overlap_seconds'],
                  r['contigs'], r['edit_distance'])
            times[naive].append(r['overlap_seconds'])
        counts.append(r['reads'])
    t.note = ('Eksponenti i kohës: naive %.2f, me indeks %.2f.' % (exponent(counts, times[True]),
                                                                 exponent(counts, times[False])))
    return t


def hamilton():
    """Reads pa gabime çdo 10 baza (graf i dendur) në rend të përzier: greedy kundrejt kërkimit
    të të gjitha renditjeve."""
    t = Table('hamilton', 'Rruga e Hamiltonit: greedy kundrejt provimit të të gjitha renditjeve',
              ['Reads', 'Renditje të provuara', 'Koha e plotë (s)', 'Koha greedy (s)', 'Mbivendosja (e plotë / greedy)'])
    for n in ([4, 6, 8] if QUICK else [4, 5, 6, 7, 8, 9]):
        rng = random.Random(300 + n)
        genome = random_dna(rng, 150 + 10 * (n - 1))
        reads = [genome[10 * i:10 * i + 150] for i in range(n)]
        rng.shuffle(reads)
        edges, contained, stats = find_overlaps(reads, 15, 4, 30, 0.10)
        started = time.time()
        paths = greedy_paths(n, edges, [True] * n)
        greedy_seconds = time.time() - started
        greedy_total = sum(e.length for path in paths for r, e in path[1:])
        started = time.time()
        path, total, tried = exact_path(list(range(n)), edges)
        t.add(n, tried, '%.3f' % (time.time() - started), '%.4f' % greedy_seconds, '%d / %d' % (total, greedy_total))
        print('  hamilton %d reads: %d renditje' % (n, tried))
    t.note = 'Renditjet rriten si n! (faktoriel): çdo read shtesë i shumëzon me n.'
    return t


def methods():
    t = Table('methods', 'Rruga e Hamiltonit (greedy) kundrejt rrugës së Eulerit (De Bruijn), 10 kb',
              ['Gabimi', 'Metoda', 'Contigs', 'Gjenomi %', 'Edit distance', 'F1', 'Koha (s)'])
    for i, error in enumerate([0.0, 0.01] if QUICK else [0.0, 0.01, 0.03]):
        for method in ('greedy', 'debruijn'):
            r = run(10000, error, seed=400 + i, method=method, label='%.0f%% %s' % (100 * error, method))
            t.add('%.0f%%' % (100 * error), method, r['contigs'], '%.2f' % (100 * r['genome_fraction']),
                  r['edit_distance'], '%.3f' % r['f1'], '%.1f' % r['seconds'])
    return t


def errors():
    t = Table('errors', 'Gabimet e sekuencimit: parametra automatikë kundrejt k = 15 dhe pragut 0.10, 10 kb',
              ['Gabimi', 'Parametrat', 'k', 'Pragu', 'Contigs', 'Edit distance', 'F1'])
    for i, error in enumerate([0.01, 0.05] if QUICK else [0.0, 0.01, 0.03, 0.05, 0.08]):
        for fixed in (False, True):
            options = {'k': 15, 'error_rate': 0.10} if fixed else {}
            r = run(10000, error, seed=500 + i, label='%.0f%% %s' % (100 * error, 'fiks' if fixed else 'auto'), **options)
            t.add('%.0f%%' % (100 * error), 'fiks' if fixed else 'auto', r['k'], '%.2f' % r['threshold'],
                  r['contigs'], r['edit_distance'], '%.3f' % r['f1'])
    return t


def coverage():
    t = Table('coverage', 'Mbulimi (10 kb, gabim 1%)', ['Mbulimi', 'Reads', 'Contigs', 'Gjenomi %', 'Edit distance', 'Recall'])
    for i, value in enumerate([5, 15, 30] if QUICK else [5, 8, 10, 15, 20, 30]):
        r = run(10000, seed=600 + i, coverage=value, label='%dx' % value)
        t.add('%dx' % value, r['reads'], r['contigs'], '%.2f' % (100 * r['genome_fraction']), r['edit_distance'],
              '%.3f' % r['recall'])
    return t


def repeats():
    t = Table('repeats', 'Rajonet e përsëritura (20 kb, sekuenca me 1000 baza e kopjuar disa herë)',
              ['Kopjet', 'Contigs', 'Gjenomi %', 'Bashkime të gabuara', 'F1'])
    for copies in ([0, 5] if QUICK else [0, 3, 5]):
        r = run(20000, seed=700, repeats=copies, label='%d kopje' % copies)
        t.add(copies, r['contigs'], '%.2f' % (100 * r['genome_fraction']), r['misassemblies'], '%.3f' % r['f1'])
    return t


def kmer_size():
    t = Table('kmer', 'Gjatësia e k-mer-it (10 kb, gabim 3%, pragu 0.15)',
              ['k', 'Çifte të krahasuara', 'Contigs', 'Edit distance', 'Koha (s)'])
    for k in ([11, 15, 23] if QUICK else [11, 13, 15, 19, 23]):
        r = run(10000, 0.03, seed=800, k=k, error_rate=0.15, label='k=%d' % k)
        t.add(k, r['pairs'], r['contigs'], r['edit_distance'], '%.1f' % r['seconds'])
    return t


def min_overlap():
    t = Table('minoverlap', 'Mbivendosja minimale (10 kb, mbulim 10x, gabim 1%)',
              ['min_overlap', 'Mbivendosje', 'Contigs', 'Gjenomi %', 'Edit distance'])
    for value in ([20, 60, 100] if QUICK else [20, 30, 60, 100]):
        r = run(10000, seed=900, coverage=10, min_overlap=value, label='min_overlap=%d' % value)
        t.add(value, r['overlaps'], r['contigs'], '%.2f' % (100 * r['genome_fraction']), r['edit_distance'])
    return t


def main():
    make_dir(OUT)
    started = time.time()
    tables = []
    experiments = (scalability,) if SCALABILITY_ONLY else (scalability, naive_comparison, hamilton, methods,
                                                               errors, coverage, repeats, kmer_size, min_overlap)
    for experiment in experiments:
        print('== ' + experiment.__name__)
        tables.append(experiment())
    large_only = SCALABILITY_ONLY
    md_name = 'scalability_large_results.md' if large_only else 'results.md'
    with open(os.path.join(OUT, md_name), 'w') as f:
        f.write('# Rezultatet e eksperimenteve\n\n')
        f.write('Gjeneruar me `python3 experiments.py%s` (%.0f s). Të dhënat janë të simuluara: gjenom i '
                'rastësishëm me mutacione, reads rreth 150 baza me gabime sekuencimi, gjysma në vargun tjetër, '
                '2%% dublikata dhe mbulim që ndryshon. Kohët varen nga kompjuteri.\n\n' % (
                    ' --scalability-only' if large_only else ' --quick' if QUICK else '', time.time() - started))
        for table in tables:
            f.write(table.markdown())
    for table in tables:
        csv_name = 'scalability_large.csv' if large_only else table.name + '.csv'
        with open(os.path.join(OUT, csv_name), 'w') as f:
            f.write(table.csv())
    print('Rezultatet: experiments/%s (%.0f s)' % (md_name, time.time() - started))


if __name__ == '__main__':
    main()
