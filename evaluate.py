"""Vlerësimi i rindërtimit ndaj sekuencës origjinale të njohur (metrikat e detyrës).

Përdorimi:  python3 evaluate.py GENOMI.fasta CONTIGS.fasta [MUTACIONET_E_VERTETA.tsv MUTACIONET.tsv]
"""

import sys

from algorithms import merge_sort
from dna_utils import read_sequences
from overlap import build_index
from variants import align_to_reference, read_mutations


def n50(lengths):
    """N50: gjatësia L e tillë që contigs me gjatësi >= L mbulojnë të paktën gjysmën e totalit."""
    total, running = sum(lengths), 0
    for length in merge_sort(lengths, key=lambda x: -x):
        running += length
        if 2 * running >= total:
            return length
    return 0


def evaluate(contigs, genome, k=15):
    """Krahason contigs me gjenomin origjinal. Kthen një fjalor me metrikat."""
    index = build_index([genome], k, 1)
    matches = mismatches = insertions = deletions = unaligned = misassemblies = 0
    intervals = []
    for contig in contigs:
        forward, pieces = align_to_reference(contig, genome, index, k)
        aligned = 0
        for number, (c_start, c_end, r_start, r_end, ops) in enumerate(pieces):
            intervals.append((r_start, r_end))
            aligned += c_end - c_start
            matches += ops.count('M')
            mismatches += ops.count('X')
            insertions += ops.count('I')
            deletions += ops.count('D')
            if number > 0:
                # Kërcim mes dy pjesëve të njëpasnjëshme të të njëjtit contig: bashkim i gabuar.
                previous = pieces[number - 1]
                if abs((r_start - previous[3]) - (c_start - previous[1])) > 1000:
                    misassemblies += 1
        unaligned += len(contig) - aligned
    covered, end = 0, -1                    # gjatësia e bashkimit të intervaleve
    for start, stop in sorted(intervals):
        if stop > end:
            covered += stop - max(start, end)
            end = stop
    overlap_twice = sum(stop - start for start, stop in intervals) - covered
    columns = matches + mismatches + insertions + deletions
    # Edit distance sipas rreshtimit: gabimet brenda rreshtimit + bazat e origjinalit që mungojnë
    # + bazat e contigs pa vend + bazat e origjinalit që dalin dy herë (contigs që mbivendosen).
    distance = mismatches + insertions + deletions + (len(genome) - covered) + unaligned + overlap_twice
    lengths = [len(c) for c in contigs]
    return {
        'genome_length': len(genome), 'assembly_length': sum(lengths), 'contigs': len(contigs),
        'longest': max(lengths) if lengths else 0, 'n50': n50(lengths),
        'genome_fraction': covered / len(genome), 'identity': matches / columns if columns else 0.0,
        'mismatches': mismatches, 'insertions': insertions, 'deletions': deletions,
        'edit_distance': distance, 'accuracy': max(0.0, 1 - distance / len(genome)),
        'misassemblies': misassemblies,
    }


def compare_mutations(truth, called, tolerance=5):
    """Sa mutacione u gjetën saktë.

    Një thirrje (me filtër PASS ose Mixed) është e saktë kur ka një mutacion të vërtetë me të
    njëjtin tip: SNP në të njëjtin pozicion dhe me të njëjtën bazë të re; INS/DEL me të njëjtën
    gjatësi dhe pozicion që ndryshon më së shumti `tolerance` baza (në një seri bazash të njëjta,
    p.sh. AAAA, një fshirje mund të shkruhet në disa pozicione).
    precision = të sakta / thirrje,  recall = të sakta / të vërteta,  F1 = mesatarja harmonike.
    """
    called = [m for m in called if m[4] in ('PASS', 'Mixed')]
    used = set()
    correct = 0
    for pos, kind, ref, alt, status in called:
        for t, (tpos, tkind, tref, talt, tstatus) in enumerate(truth):
            if t in used or tkind != kind:
                continue
            if kind == 'SNP':
                same = tpos == pos and talt == alt
            else:
                same = abs(tpos - pos) <= tolerance and len(tref) == len(ref) and len(talt) == len(alt)
            if same:
                used.add(t)
                correct += 1
                break
    precision = correct / len(called) if called else 0.0
    recall = correct / len(truth) if truth else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return {'truth': len(truth), 'called': len(called), 'correct': correct,
            'precision': precision, 'recall': recall, 'f1': f1}


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    genome = read_sequences(sys.argv[1])[0][1]
    contigs = [seq for name, seq, qual in read_sequences(sys.argv[2])]
    result = evaluate(contigs, genome)
    print('Gjatesia e origjinalit / rindertimit: %d / %d' % (result['genome_length'], result['assembly_length']))
    print('Contigs / me i gjati / N50:           %d / %d / %d' % (result['contigs'], result['longest'], result['n50']))
    print('Pjesa e gjenomit e rindertuar:        %.2f%%' % (100 * result['genome_fraction']))
    print('Identiteti:                           %.4f%%' % (100 * result['identity']))
    print('Edit distance (sipas rreshtimit):     %d' % result['edit_distance'])
    print('Saktesia:                             %.4f%%' % (100 * result['accuracy']))
    print('Bashkime te gabuara:                  %d' % result['misassemblies'])
    if len(sys.argv) >= 5:
        m = compare_mutations(read_mutations(sys.argv[3]), read_mutations(sys.argv[4]))
        print('Mutacione: te verteta %d, te thirrura %d, te sakta %d, precision %.3f, recall %.3f, F1 %.3f' % (
            m['truth'], m['called'], m['correct'], m['precision'], m['recall'], m['f1']))


if __name__ == '__main__':
    main()
