

import os
import sys

COMPLEMENT = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}


def reverse_complement(seq):

    return ''.join(COMPLEMENT[base] for base in reversed(seq))


def clean(text):

    text = text.upper().replace('U', 'T')
    return ''.join(base for base in text if base in 'ACGTN')


def read_sequences(path):

    with open(path) as f:
        lines = [line.rstrip('\r\n') for line in f]
    lines = [line for line in lines if line.strip()]
    if not lines:
        return []
    records = []
    if lines[0].startswith('>'):
        name, parts = None, []
        for line in lines:
            if line.startswith('>'):
                if name is not None:
                    records.append((name, clean(''.join(parts)), None))
                words = line[1:].split()
                name = words[0] if words else 'read_%d' % (len(records) + 1)
                parts = []
            else:
                parts.append(line)
        records.append((name, clean(''.join(parts)), None))
    elif lines[0].startswith('@'):
        for i in range(0, len(lines) - 3, 4):
            name = lines[i][1:].split()[0]
            seq, qual = lines[i + 1].strip(), lines[i + 3].strip()
            if len(seq) != len(qual):
                continue

            kept = [(b, q) for b, q in zip(seq.upper().replace('U', 'T'), qual) if b in 'ACGTN']
            records.append((name, ''.join(b for b, q in kept), [ord(q) - 33 for b, q in kept]))
    elif '\t' in lines[0]:
        header = [h.strip().lower() for h in lines[0].split('\t')]
        column = header.index('sequence') if 'sequence' in header else 0
        rows = lines[1:] if 'sequence' in header else lines
        for number, line in enumerate(rows, 1):
            fields = line.split('\t')
            if column < len(fields):
                records.append(('row_%d' % number, clean(fields[column]), None))
    else:
        for number, line in enumerate(lines, 1):
            records.append(('line_%d' % number, clean(line), None))
    return [r for r in records if r[1]]


def write_fasta(path, names, sequences, width=80):
    with open(path, 'w') as f:
        for name, seq in zip(names, sequences):
            f.write('>' + name + '\n')
            for i in range(0, len(seq), width):
                f.write(seq[i:i + width] + '\n')


def write_fastq(path, reads):

    with open(path, 'w') as f:
        for name, seq, qual in reads:
            quality = ''.join(chr(q + 33) for q in qual) if qual else 'I' * len(seq)
            f.write('@%s\n%s\n+\n%s\n' % (name, seq, quality))


def peak_memory_mb():

    try:
        import resource
    except ImportError:
        return None
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / (1024.0 * 1024.0) if sys.platform == 'darwin' else peak / 1024.0


def make_dir(path):
    if path and not os.path.isdir(path):
        os.makedirs(path)
