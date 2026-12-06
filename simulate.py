"""Krijimi i të dhënave të provës me të vërtetën e njohur.

Përdorimi:  python3 simulate.py DIR [--length 20000] [--coverage 30] [--error-rate 0.01] [--seed 1]
                                   [--reference human_data.txt] [--repeats 0]

reference (e rastësishme ose nga një skedar) -> gjenomi "origjinal" = reference + mutacione
(SNP, inserime, fshirje) -> reads me gabime sekuencimi, inserime/fshirje, reverse-complement,
dublikata, mbulim të ndryshueshëm dhe cilësi Phred. E vërteta ruhet që rezultati të vlerësohet.
"""

import argparse
import random

from algorithms import phred_to_error
from dna_utils import read_sequences, reverse_complement, write_fasta, write_fastq, make_dir

BASES = 'ACGT'


def random_dna(rng, length):
    return ''.join(rng.choice(BASES) for _ in range(length))


def other_base(rng, base):
    return rng.choice([b for b in BASES if b != base])


def make_reference(rng, length, repeats=0, repeat_length=1000):
    """Gjenom i rastësishëm; me repeats > 0 e njëjta sekuencë (me repeat_length baza) vendoset
    në `repeats` vende, një në çdo pjesë të gjenomit."""
    reference = random_dna(rng, length)
    if repeats > 0:
        unit = random_dna(rng, repeat_length)
        slot = length // repeats
        for r in range(repeats):
            start = r * slot + rng.randrange(slot - repeat_length)
            reference = reference[:start] + unit + reference[start + repeat_length:]
    return reference


def add_mutations(rng, reference, snp_rate=0.001, indel_rate=0.0002, max_indel=5):
    """Mutacione në vende të rastësishme, të paktën 20 baza larg njëri-tjetrit.
    Kthen (gjenomi, mutacionet); çdo mutacion është (pozicioni, tipi, ref, alt), pozicioni
    0-based në reference."""
    count = int(round((snp_rate + indel_rate) * len(reference)))
    positions = sorted(rng.sample(range(20, len(reference) - 20 - max_indel), count))
    mutations, last = [], -100
    for pos in positions:
        if pos - last < 20:
            continue
        if rng.random() < snp_rate / (snp_rate + indel_rate):
            mutations.append((pos, 'SNP', reference[pos], other_base(rng, reference[pos])))
        elif rng.random() < 0.5:
            mutations.append((pos, 'INS', '', random_dna(rng, rng.randint(1, max_indel))))
        else:
            length = rng.randint(1, max_indel)
            mutations.append((pos, 'DEL', reference[pos:pos + length], ''))
        last = pos + max_indel
    genome, cursor = [], 0
    for pos, kind, ref, alt in mutations:
        genome.append(reference[cursor:pos])
        genome.append(alt)
        cursor = pos + len(ref)
    genome.append(reference[cursor:])
    return ''.join(genome), mutations


def make_reads(rng, genome, coverage=30, read_length=150, error_rate=0.01, rc_fraction=0.5,
               duplicate_rate=0.02, coverage_variation=0.5):
    """Reads me gabime dhe cilësi Phred.

    Cilësitë: shumica e bazave kanë Q 30–40 (gabim rreth 1 në 4000), disa Q 5–10 (gabim rreth 1
    në 5). Baza me cilësi Q është gabim me probabilitet 10^(−Q/10). Pjesa e bazave të dobëta
    zgjidhet që norma mesatare e gabimit të jetë error_rate. 30% e gabimeve janë inserime ose
    fshirje, pjesa tjetër zëvendësime.
    """
    good = sum(phred_to_error(q) for q in range(30, 41)) / 11
    bad = sum(phred_to_error(q) for q in range(5, 11)) / 6
    bad_fraction = min(1.0, max(0.0, (error_rate - good) / (bad - good)))
    segment = 2000                      # mbulimi ndryshon ±50% për segmente me 2000 baza
    weights = [1 + coverage_variation * (2 * rng.random() - 1) for _ in range(len(genome) // segment + 1)]
    reads, truth = [], []
    count = int(round(coverage * len(genome) / read_length))
    for number in range(1, count + 1):
        length = max(60, min(3 * read_length, int(round(rng.gauss(read_length, read_length / 5)))))
        while True:                     # fillimi i read-it, sipas peshave të mbulimit
            start = rng.randrange(len(genome) - length + 1)
            if rng.random() * max(weights) <= weights[start // segment]:
                break
        fragment = genome[start:start + length]
        reverse = rng.random() < rc_fraction
        if reverse:
            fragment = reverse_complement(fragment)
        seq, qual = [], []
        for base in fragment:
            q = rng.randint(5, 10) if rng.random() < bad_fraction else rng.randint(30, 40)
            if rng.random() >= phred_to_error(q):
                seq.append(base)
                qual.append(q)
                continue
            kind = rng.random()
            if kind < 0.15:                 # fshirje: baza humbet
                continue
            if kind < 0.30:                 # inserim: një bazë e tepërt para bazës së vërtetë
                seq.append(rng.choice(BASES))
                qual.append(q)
                seq.append(base)
                qual.append(rng.randint(30, 40))
            else:                           # zëvendësim
                seq.append(other_base(rng, base))
                qual.append(q)
        name = 'read_%06d' % number
        reads.append((name, ''.join(seq), qual))
        truth.append((name, start, start + length, '-' if reverse else '+'))
        if rng.random() < duplicate_rate:   # dublikatë (p.sh. nga PCR): e njëjta kopje
            reads.append((name + '_dup', ''.join(seq), list(qual)))
            truth.append((name + '_dup', start, start + length, '-' if reverse else '+'))
    return reads, truth


def mutations_to_tsv(mutations, chrom='reference'):
    lines = ['#chrom\tpos\ttype\tref\talt']
    for pos, kind, ref, alt in mutations:
        lines.append('%s\t%d\t%s\t%s\t%s' % (chrom, pos + 1, kind, ref or '-', alt or '-'))
    return '\n'.join(lines) + '\n'


def simulate(out_dir, genome_length=20000, coverage=30, error_rate=0.01, seed=1, reference_file=None,
             repeats=0, repeat_length=1000, snp_rate=0.001, indel_rate=0.0002):
    """Krijon reference.fasta, genome.fasta, reads.fastq, mutations_truth.tsv dhe reads_truth.tsv."""
    rng = random.Random(seed)
    if reference_file:
        reference = ''.join(seq for name, seq, qual in read_sequences(reference_file))[:genome_length]
        reference = ''.join(b if b in BASES else rng.choice(BASES) for b in reference)
    else:
        reference = make_reference(rng, genome_length, repeats, repeat_length)
    genome, mutations = add_mutations(rng, reference, snp_rate, indel_rate)
    reads, truth = make_reads(rng, genome, coverage, error_rate=error_rate)
    make_dir(out_dir)
    write_fasta(out_dir + '/reference.fasta', ['reference'], [reference])
    write_fasta(out_dir + '/genome.fasta', ['genome'], [genome])
    write_fastq(out_dir + '/reads.fastq', reads)
    with open(out_dir + '/mutations_truth.tsv', 'w') as f:
        f.write(mutations_to_tsv(mutations))
    with open(out_dir + '/reads_truth.tsv', 'w') as f:
        f.write('#read\tstart\tend\tstrand\n')
        for name, start, end, strand in truth:
            f.write('%s\t%d\t%d\t%s\n' % (name, start, end, strand))
    bases = sum(len(s) for _, s, _ in reads)
    return {'reference': len(reference), 'genome': len(genome), 'mutations': len(mutations),
            'reads': len(reads), 'coverage': bases / len(genome)}


def main():
    parser = argparse.ArgumentParser(description='Krijon te dhena prove me te verteten e njohur')
    parser.add_argument('out_dir')
    parser.add_argument('--length', type=int, default=20000, help='gjatesia e gjenomit')
    parser.add_argument('--coverage', type=float, default=30)
    parser.add_argument('--error-rate', type=float, default=0.01)
    parser.add_argument('--seed', type=int, default=1)
    parser.add_argument('--reference', help='skedar me sekuenca (p.sh. human_data.txt) si reference')
    parser.add_argument('--repeats', type=int, default=0, help='kopje te nje sekuence me 1000 baza')
    args = parser.parse_args()
    info = simulate(args.out_dir, args.length, args.coverage, args.error_rate, args.seed, args.reference, args.repeats)
    print('Simulimi u ruajt te %s: gjenomi %d baza, %d mutacione, %d reads (mbulim %.1fx)' % (
        args.out_dir, info['genome'], info['mutations'], info['reads'], info['coverage']))


if __name__ == '__main__':
    main()
