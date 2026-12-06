"""Mutacionet: contigs krahasohen me sekuencën reference.

1. Çdo contig rreshtohet me reference-n në dritare me nga 1000 baza: dritarja e parë gjen
   vendin e saj me k-mer-a, dritaret pasuese vazhdojnë aty ku mbaroi e mëparshmja. Çdo dritare
   rreshtohet me programim dinamik në brez (funksioni align).
2. Çdo ndryshim në rreshtim (zëvendësim, inserim, fshirje) bëhet mutacion kandidat. Ndryshimet
   e ndara me më pak se 5 baza të njëjta bashkohen në një ngjarje.
3. Votat nga konsensusi tregojnë sa reads e mbështesin mutacionin: mutacion i vërtetë = pothuajse
   të gjitha reads; gabim leximi = pak reads.
"""

from dna_utils import reverse_complement
from overlap import align, best_shifts, build_index, count_shifts

WINDOW = 1000
SLACK = 40       # sa baza mund të zhvendoset dritarja (inserime/fshirje)


def choose_orientation(contig, index, k):
    """Drejtimi i contig-ut ndaj reference-s: ai me më shumë k-mer-a të përbashkët."""
    sample = contig[:2000]
    forward = sum(count_shifts(sample, k, index).values())
    backward = sum(count_shifts(reverse_complement(sample), k, index).values())
    if forward == 0 and backward == 0:
        return None
    return forward >= backward


def align_to_reference(contig, reference, index, k):
    """Rreshton contig-un me reference-n. Kthen (forward, pieces); çdo pjesë është
    [contig_start, contig_end, ref_start, ref_end, ops] (koordinatat në contig-un e orientuar)."""
    forward = choose_orientation(contig, index, k)
    if forward is None:
        return True, []
    query = contig if forward else reverse_complement(contig)
    pieces, piece = [], None
    for start in range(0, len(query), WINDOW):
        window = query[start:start + WINDOW]
        result = None
        if piece is not None:
            # Vazhdimi: dritarja fillon aty ku mbaroi e mëparshmja në reference.
            ref_part = reference[piece[3]:piece[3] + len(window) + SLACK]
            if ref_part:
                result = align(window, ref_part, 0, SLACK, mode='prefix')
            if result is not None and result[4] <= 5 + 0.15 * len(window):
                piece[1] = start + result[1]
                piece[3] = piece[3] + result[3]
                piece[4] += result[5]
                continue
            pieces.append(piece)            # vazhdimi dështoi: kërkojmë vend të ri
            piece = None
        # Ankorimi: k-mer-at e dritares gjejnë vendin e saj në reference.
        found = best_shifts(count_shifts(window, k, index), 3)
        if not found:
            continue
        target, shift, votes = max(found, key=lambda t: t[2])
        result = align(window, reference, shift, SLACK)
        if result is None or result[1] - result[0] < min(len(window), 100) or result[4] > 5 + 0.15 * len(window):
            continue
        a_start, a_end, b_start, b_end, errors, ops = result
        piece = [start + a_start, start + a_end, b_start, b_end, ops]
    if piece is not None:
        pieces.append(piece)
    return forward, pieces


def call_mutations(contigs, reference, support, k=15):
    """Mutacionet e të gjitha contigs ndaj reference-s.

    support: mbështetja nga konsensusi (polish), ose None. Kthen (mutations, covered_bases);
    çdo mutacion është fjalor me pos (0-based në reference), type, ref, alt, depth, support,
    filter, contig dhe contig_pos.
    """
    index = build_index([reference], k, 1)
    found, intervals = {}, []
    for c, contig in enumerate(contigs):
        forward, pieces = align_to_reference(contig, reference, index, k)
        query = contig if forward else reverse_complement(contig)
        L = len(contig)

        def original(i):                    # pozicioni në contig-un siç ruhet (votat janë aty)
            return i if forward else L - 1 - i

        def votes_at(i):
            if support is None:
                return 0, 0
            p = min(max(original(i), 0), L - 1)
            return support['depth'][c][p], support['agree'][c][p]

        for c_start, c_end, r_start, r_end, ops in pieces:
            intervals.append((r_start, r_end))
            i, j, p = c_start, r_start, 0
            while p < len(ops):
                if ops[p] == 'M':
                    i, j, p = i + 1, j + 1, p + 1
                    continue
                # Blloku i ndryshimeve: zgjatet sa kohë ndryshimi i radhës vjen pas < 5 përputhjesh.
                block_i, block_j, end_i, end_j = i, j, i, j
                while p < len(ops):
                    if ops[p] != 'M':
                        if ops[p] != 'D':
                            i += 1
                        if ops[p] != 'I':
                            j += 1
                        p += 1
                        end_i, end_j = i, j
                        continue
                    run = p
                    while run < len(ops) and ops[run] == 'M':
                        run += 1
                    if run < len(ops) and run - p < 5:
                        i, j, p = i + run - p, j + run - p, run
                        continue
                    break
                i, j = end_i, end_j
                ref_part, alt_part = reference[block_j:end_j], query[block_i:end_i]
                while ref_part and alt_part and ref_part[-1] == alt_part[-1]:   # bazat e njëjta në fund
                    ref_part, alt_part = ref_part[:-1], alt_part[:-1]
                trim = 0
                while trim < min(len(ref_part), len(alt_part)) and ref_part[trim] == alt_part[trim]:
                    trim += 1                                                  # ... dhe në fillim
                ref_part, alt_part = ref_part[trim:], alt_part[trim:]
                if not ref_part and not alt_part:
                    continue
                if len(ref_part) == 1 and len(alt_part) == 1:
                    kind = 'SNP'
                elif not ref_part:
                    kind = 'INS'
                elif not alt_part:
                    kind = 'DEL'
                else:
                    kind = 'COMPLEX'
                first = block_i + trim              # baza e parë e ndryshuar në contig
                if kind == 'DEL':
                    # Mbështetja e fshirjes: reads që kalojnë vendin pa bazat e fshira = thellësia
                    # minus reads që kanë baza shtesë aty (ato përputhen me reference-n).
                    depth = min(votes_at(first - 1)[0], votes_at(first)[0])
                    extra = 0
                    if support is not None:
                        gap = first if forward else L - first
                        for x in range(max(0, gap - 2), min(L, gap + 3)):
                            extra += support['insertions'][c][x]
                    agree = max(0, depth - extra)
                else:
                    depth = min(votes_at(x)[0] for x in range(first, first + len(alt_part)))
                    agree = min(votes_at(x)[1] for x in range(first, first + len(alt_part)))
                fraction = agree / depth if depth else 0.0
                if depth < 3:
                    status = 'LowDepth'
                elif fraction >= 0.7:
                    status = 'PASS'
                elif fraction >= 0.3:
                    status = 'Mixed'
                else:
                    status = 'LowSupport'
                key = (block_j + trim, kind, ref_part, alt_part)
                if key not in found or depth > found[key]['depth']:   # contigs që mbivendosen
                    found[key] = {'pos': block_j + trim, 'type': kind, 'ref': ref_part, 'alt': alt_part,
                                  'depth': depth, 'support': agree, 'filter': status,
                                  'contig': 'contig_%d' % (c + 1), 'contig_pos': original(first)}
    mutations = sorted(found.values(), key=lambda m: m['pos'])
    covered, end = 0, -1                     # bashkimi i intervaleve të mbuluara
    for start, stop in sorted(intervals):
        if stop > end:
            covered += stop - max(start, end)
            end = stop
    return mutations, covered


def mutations_to_tsv(mutations, chrom='reference'):
    lines = ['#chrom\tpos\ttype\tref\talt\tdepth\tsupport\tfraction\tfilter\tcontig\tcontig_pos']
    for m in mutations:
        fraction = m['support'] / m['depth'] if m['depth'] else 0.0
        lines.append('%s\t%d\t%s\t%s\t%s\t%d\t%d\t%.3f\t%s\t%s\t%d' % (
            chrom, m['pos'] + 1, m['type'], m['ref'] or '-', m['alt'] or '-', m['depth'], m['support'],
            fraction, m['filter'], m['contig'], m['contig_pos'] + 1))
    return '\n'.join(lines) + '\n'


def read_mutations(path):
    """Lexon një skedar TSV me mutacione (truth ose rezultat): lista me (pos, type, ref, alt, filter)."""
    result = []
    with open(path) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            ref = '' if fields[3] == '-' else fields[3]
            alt = '' if fields[4] == '-' else fields[4]
            status = fields[8] if len(fields) > 8 else 'PASS'
            result.append((int(fields[1]) - 1, fields[2], ref, alt, status))
    return result
