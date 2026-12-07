"""Rindërtimi i ADN-së nga reads me zhurmë: programi kryesor.

Përdorimi:
    python3 main.py READS [--min-overlap 30] [-k 15] [--error-rate 0.10] [-r REFERENCE] [-o DIR]
                          [--method greedy|exact|debruijn] [--naive]

Shembull:
    python3 main.py examples/sample_reads.fasta --min-overlap 30
"""

import argparse
import time

from algorithms import mean, merge_sort, phred_to_error
from consensus import polish
from debruijn import debruijn_assemble
from dna_utils import make_dir, peak_memory_mb, read_sequences, reverse_complement, write_fasta
from graph import exact_path, greedy_paths, orient_reads, spell
from overlap import find_overlaps
from variants import call_mutations, mutations_to_tsv


def choose_parameters(reads, k, error_rate):
    """Kur skedari ka cilësi (FASTQ), norma e gabimit vlerësohet si mesatarja e 10^(−Q/10).

    Në mbivendosjen e dy reads, ku secili ka gabime me normë e, dalin mesatarisht rreth 2e
    ndryshime; disa mbivendosje kanë më shumë, prandaj pragu merret 5e (me rezervë), por jo më
    pak se 0.10 dhe jo më shumë se 0.30.
    Me më shumë gabime duhen k-mer-a më të shkurtra, që të ketë k-mer-a pa gabim.
    Parametrat që i jep përdoruesi nuk ndryshohen. Kthen (k, step, error_rate, e).
    """
    qualities = [q for name, seq, qual in reads[:5000] if qual for q in qual]
    e = mean([phred_to_error(q) for q in qualities]) if qualities else None
    if error_rate is None:
        error_rate = min(0.30, max(0.10, 5 * e)) if e is not None else 0.15
    if k is None:
        k = 15 if e is None or e < 0.02 else 13 if e < 0.04 else 11
    step = 4 if k >= 13 else 2 if k >= 9 else 1
    return k, step, error_rate, e


def assemble(reads, min_overlap=30, k=None, error_rate=None, method='greedy', reference=None,
             naive=False, rounds=2):
    """E gjithë rrjedha. reads: lista me (emri, sekuenca, cilësitë). Kthen (contigs, raporti)."""
    started = time.time()
    times = []

    def stage(name, since):
        times.append((name, time.time() - since))
        return time.time()

    report = {'reads_input': len(reads), 'bases_input': sum(len(s) for _, s, _ in reads)}
    k, step, error_rate, estimated = choose_parameters(reads, k, error_rate)
    report.update({'k': k, 'step': step, 'error_rate': error_rate, 'estimated_error': estimated,
                   'method': method, 'min_overlap': min_overlap, 'naive': naive})
    t = time.time()


    seen, unique, duplicates = set(), [], set()
    reads_too_short = 0
    for r, (name, seq, qual) in enumerate(reads):
        if len(seq) < max(min_overlap, k + step):
            reads_too_short += 1
            continue
        canonical = min(seq, reverse_complement(seq))
        if canonical in seen:
            duplicates.add(r)
        else:
            seen.add(canonical)
            unique.append(seq)
    report['duplicates'] = len(duplicates)
    report['reads_too_short'] = reads_too_short
    report['reads_unique'] = len(unique)
    if not unique:
        raise ValueError('Asnje read nuk eshte mjaft i gjate.')
    t = stage('dublikatat', t)


    oriented, flipped, conflicts = orient_reads(unique, k, step)
    report['flipped'], report['conflicts'] = flipped, conflicts
    t = stage('orientimi', t)


    if method == 'debruijn':
        drafts, db_stats = debruijn_assemble(oriented, k, min_length=max(50, int(mean([len(s) for s in oriented]))))
        report['debruijn'] = db_stats
        report['reads_in_paths'] = 0
        t = stage('mbivendosjet', t)
    else:
        edges, contained, overlap_stats = find_overlaps(oriented, k, step, min_overlap, error_rate, naive=naive)
        report['overlaps'] = overlap_stats
        report['contained'] = sum(contained)
        report['edges'] = len(edges)
        t = stage('mbivendosjet', t)
        active = [not c for c in contained]
        nodes = [r for r in range(len(oriented)) if active[r]]
        paths = None
        if method == 'exact':
            if len(nodes) <= 16:
                path, total, tried = exact_path(nodes, edges)
                report['dp_states'] = tried
                if path is not None:
                    paths = [path]
                else:
                    report['exact_fallback'] = 'Nuk u gjet rrugë e plotë; u përdor greedy.'
            else:
                report['exact_fallback'] = ('U kërkuan %d reads; metoda exact kufizohet në 16. '
                                            'U përdor greedy.' % len(nodes))
        if paths is None:
            paths = greedy_paths(len(oriented), edges, active)
        if len(nodes) > 1:
            paths = [p for p in paths if len(p) >= 2]
        report['reads_in_paths'] = sum(len(p) for p in paths)
        report['path_edges'] = [e for p in paths for r, e in p[1:]]
        drafts = [spell(p, oriented) for p in paths]
    drafts = merge_sort(drafts, key=lambda s: -len(s))
    if not drafts:
        raise ValueError('Nuk u ndertua asnje contig: reads nuk mbivendosen.')
    t = stage('rindertimi', t)


    contigs, support = polish(drafts, reads, rounds, k, min(0.30, max(0.15, 1.5 * error_rate)),
                              skip=duplicates)
    report['support'] = support
    t = stage('konsensusi', t)


    if reference:
        mutations, covered = call_mutations(contigs, reference, support, k=k)
        report['mutations'] = mutations
        report['reference_length'] = len(reference)
        report['reference_covered'] = covered
        t = stage('mutacionet', t)
    report['times'] = times
    report['seconds'] = time.time() - started
    report['memory_mb'] = peak_memory_mb()
    return contigs, report


def format_report(contigs, report):
    """Raporti i statistikave (shqip, pa diakritikë për konsolën)."""
    lines = ['=== Raporti i rindertimit te ADN-se ===']
    lines.append('Metoda: %s%s' % (report['method'], ', krahasim naiv i te gjitha cifteve' if report['naive'] else ''))
    lines.append('Parametrat: k=%d, min_overlap=%d, error_rate=%.3f' % (report['k'], report['min_overlap'],
                                                                         report['error_rate']))
    if report['estimated_error'] is not None:
        lines.append('Norma e gabimit nga cilesite: %.2f%%' % (100 * report['estimated_error']))
    lines.append('')
    lines.append('Reads te lexuara:                %d (%d baza)' % (report['reads_input'], report['bases_input']))
    lines.append('Dublikata:                       %d' % report['duplicates'])
    lines.append('Reads shume te shkurtra:         %d' % report['reads_too_short'])
    lines.append('Reads unike / te kthyera (RC):   %d / %d' % (report['reads_unique'], report['flipped']))
    if 'overlaps' in report:
        o = report['overlaps']
        lines.append('Reads brenda te tjerave:         %d' % report['contained'])
        lines.append('Reads ne rrugen e rindertimit:   %d' % report['reads_in_paths'])
        lines.append('Cifte kandidate reads:           %d nga %d te mundshme (%.2f%%)' % (
            o['pairs_compared'], o['all_pairs'], 100.0 * o['pairs_compared'] / max(1, o['all_pairs'])))
        lines.append('K-mer kerkime / goditje (mbivendosje): %d / %d' % (o['kmer_lookups'], o['kmer_hits']))
        lines.append('Mbivendosje te gjetura:          %d (fundore %d, permbajtje %d)' % (
            o['overlaps'], o['dovetails'], o['containments']))
        lines.append('Gjatesia / cilesia mesatare:     %.1f baza / identitet %.2f%%' % (
            o['mean_length'], 100 * o['mean_identity']))
        if report['path_edges']:
            lines.append('Mbivendosje ne rruge:            %d (gjatesia mesatare %.1f)' % (
                len(report['path_edges']), mean([e.length for e in report['path_edges']])))
        if 'dp_states' in report:
            lines.append('Kalime DP te shqyrtuara (exact): %d' % report['dp_states'])
        if 'exact_fallback' in report:
            lines.append('Paralajmerim exact:               %s' % report['exact_fallback'])
    else:
        d = report['debruijn']
        lines.append('K-mer-a / pragu / brinje:        %d / %d / %d' % (d['kmers'], d['min_count'], d['edges']))
        lines.append('Kopje brinjësh / mbulim tipik:   %d / %.1f' % (d['edge_copies'], d['estimated_coverage']))
        lines.append('Rruge te Eulerit (pjese):        %d' % d['trails'])
        lines.append('Mbivendosje / cilesi:            N/A (metoda De Bruijn)')
    s = report['support']
    lines.append('Reads te perfshira (>= 50%%):     %d (%.2f%%)' % (
        s['incorporated'], 100.0 * s['incorporated'] / report['reads_input']))
    lines.append('')
    lengths = [len(c) for c in contigs]
    lines.append('Contigs:                         %d' % len(contigs))
    lines.append('Gjatesia totale / me e gjata:    %d / %d' % (sum(lengths), max(lengths)))
    lines.append('Korrigjime nga votimi:           %d' % s['corrections'])
    lines.append('Mbulimi mesatar:                 %.1f' % s['mean_depth'])
    lines.append('Vende me dy alele:               %d' % len(s['mixed']))
    if 'mutations' in report:
        passed = sum(1 for m in report['mutations'] if m['filter'] == 'PASS')
        lines.append('Reference e mbuluar:             %d / %d' % (report['reference_covered'], report['reference_length']))
        lines.append('Mutacione:                       %d (PASS %d)' % (len(report['mutations']), passed))
    lines.append('')
    for name, seconds in report['times']:
        lines.append('  %-14s %.2f s' % (name, seconds))
    lines.append('Koha totale:                     %.2f s' % report['seconds'])
    if report['memory_mb'] is not None:
        lines.append('Memoria maksimale:               %.1f MB' % report['memory_mb'])
    return '\n'.join(lines) + '\n'


def main():
    parser = argparse.ArgumentParser(description='Rindertimi i ADN-se nga reads me zhurme')
    parser.add_argument('reads', help='FASTA, FASTQ, tekst ose tabele me kolonen sequence')
    parser.add_argument('--min-overlap', type=int, default=30)
    parser.add_argument('-k', type=int, default=None, help='gjatesia e k-mer-it (parazgjedhur automatik, 15)')
    parser.add_argument('--error-rate', type=float, default=None, help='norma maksimale e gabimit (automatik)')
    parser.add_argument('-r', '--reference', help='sekuenca reference per mutacionet')
    parser.add_argument('-o', '--out', default='output')
    parser.add_argument('--method', choices=['greedy', 'exact', 'debruijn'], default='greedy')
    parser.add_argument('--naive', action='store_true', help='krahaso te gjitha ciftet (per krahasim)')
    args = parser.parse_args()
    reads = read_sequences(args.reads)
    reference = read_sequences(args.reference)[0][1] if args.reference else None
    contigs, report = assemble(reads, args.min_overlap, args.k, args.error_rate, args.method, reference, args.naive)
    text = format_report(contigs, report)
    print(text)
    make_dir(args.out)
    write_fasta(args.out + '/contigs.fasta',
                ['contig_%d length=%d' % (i + 1, len(c)) for i, c in enumerate(contigs)], contigs)
    with open(args.out + '/report.txt', 'w') as f:
        f.write(text)
    with open(args.out + '/mixed_sites.tsv', 'w') as f:
        f.write('#contig\tpos\tbase\talt\tdepth\talt_count\n')
        for c, p, base, alt, depth, count in report['support']['mixed']:
            f.write('contig_%d\t%d\t%s\t%s\t%d\t%d\n' % (c + 1, p + 1, base, alt, depth, count))
    written = ['contigs.fasta', 'report.txt', 'mixed_sites.tsv']
    if reference:
        with open(args.out + '/mutations.tsv', 'w') as f:
            f.write(mutations_to_tsv(report['mutations']))
        written.append('mutations.tsv')
    print('Rezultatet u ruajten te %s/: %s' % (args.out, ', '.join(written)))


if __name__ == '__main__':
    main()
