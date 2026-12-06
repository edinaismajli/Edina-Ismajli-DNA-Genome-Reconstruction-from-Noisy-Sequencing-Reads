"""Grafi i reads: orientimi me BFS, rruga e Hamiltonit (greedy dhe e plotë) dhe sekuenca."""

from collections import deque
from itertools import permutations

from algorithms import merge_sort
from dna_utils import reverse_complement
from overlap import best_shifts, build_index, count_shifts, remove_repeats


def orient_reads(reads, k, step, min_shared=3):
    """I kthen të gjitha reads në të njëjtin drejtim (vargun e njëjtë të ADN-së).

    1. Dy reads me të paktën `min_shared` k-mer-a të përbashkët lidhen me një brinjë:
       "i njëjti drejtim" (përputhen siç janë) ose "drejtim i kundërt" (njëri përputhet me
       reverse-complement-in e tjetrit).
    2. BFS (kërkim në gjerësi) jep ngjyrë 0 ose 1 çdo read-i: fqinji merr të njëjtën ngjyrë për
       "i njëjti drejtim" dhe ngjyrën tjetër për "drejtim i kundërt" (ngjyrosje me 2 ngjyra).
    3. Reads me ngjyrë 1 kthehen në reverse-complement.
    Kthen (reads_e_orientuara, numri_i_reads_te_kthyera, konfliktet).
    """
    n = len(reads)
    index = build_index(reads, k, step)
    remove_repeats(index)
    neighbours = [[] for _ in range(n)]          # lista e fqinjëve: (read-i, i_njëjti_drejtim)
    for i, seq in enumerate(reads):
        same = {j: votes for j, shift, votes in best_shifts(count_shifts(seq, k, index), min_shared, i + 1)}
        opposite = {j: votes for j, shift, votes in
                    best_shifts(count_shifts(reverse_complement(seq), k, index), min_shared, i + 1)}
        for j in sorted(set(same) | set(opposite)):
            is_same = same.get(j, 0) >= opposite.get(j, 0)
            neighbours[i].append((j, is_same))
            neighbours[j].append((i, is_same))
    color = [None] * n
    conflicts = 0
    for start in range(n):
        if color[start] is not None:
            continue
        color[start] = 0
        queue = deque([start])
        while queue:                             # BFS: koha O(n + E)
            u = queue.popleft()
            for v, is_same in neighbours[u]:
                wanted = color[u] if is_same else 1 - color[u]
                if color[v] is None:
                    color[v] = wanted
                    queue.append(v)
                elif color[v] != wanted:
                    conflicts += 1               # p.sh. nga një përputhje e rastësishme
    oriented = [reverse_complement(seq) if color[i] == 1 else seq for i, seq in enumerate(reads)]
    return oriented, color.count(1), conflicts // 2


def greedy_paths(n, edges, active):
    """Rruga e Hamiltonit me algoritmin greedy.

    Rruga e Hamiltonit kalon nga çdo read një herë; me mbivendosjen totale më të madhe jep
    sekuencën më të shkurtër që i përmban të gjitha reads. Gjetja e saj e saktë është problem
    NP-i vështirë, prandaj: brinjët renditen nga mbivendosja më e gjatë (merge sort) dhe pranohen
    me radhë kur burimi s'ka ende pasardhës, caku s'ka ende paraardhës dhe nuk krijohet cikël.
    Koha O(E log E). Kthen listën e rrugëve; çdo rrugë është listë me (read, brinja); brinja e
    read-it të parë është None.
    """
    ordered = merge_sort(edges, key=lambda e: -e.length)
    next_edge = {}                      # read -> brinja që del prej tij
    has_previous = set()                # reads që kanë tashmë një paraardhës
    chain_start = list(range(n))        # për fundin e çdo zinxhiri: ku fillon zinxhiri
    chain_end = list(range(n))          # për fillimin e çdo zinxhiri: ku mbaron
    for e in ordered:
        a, b = e.source, e.target
        if not active[a] or not active[b] or a in next_edge or b in has_previous:
            continue
        if chain_start[a] == b:         # b është fillimi i zinxhirit që mbaron te a: do të ishte cikël
            continue
        next_edge[a] = e
        has_previous.add(b)
        first, last = chain_start[a], chain_end[b]   # dy zinxhirët bashkohen në një
        chain_end[first] = last
        chain_start[last] = first
    paths = []
    for r in range(n):
        if active[r] and r not in has_previous:      # fillimi i një rruge
            path = [(r, None)]
            while path[-1][0] in next_edge:
                e = next_edge[path[-1][0]]
                path.append((e.target, e))
            paths.append(path)
    return paths


def exact_path(nodes, edges):
    """Rruga e Hamiltonit e saktë: provohen të gjitha renditjet e reads (forca brutale).

    Koha O(n! · n): për 9 reads 362 880 renditje, për 12 reads mbi 479 milionë; prandaj
    përdoret vetëm për pak reads. Kthen (rruga, mbivendosja_totale, renditjet_e_provuara)
    ose (None, 0, renditjet) kur nuk ka rrugë që kalon nga të gjitha reads.
    """
    weight = {}
    for e in edges:
        if (e.source, e.target) not in weight or e.length > weight[(e.source, e.target)].length:
            weight[(e.source, e.target)] = e
    best, best_total, tried = None, -1, 0
    for order in permutations(nodes):
        tried += 1
        total = 0
        for u, v in zip(order, order[1:]):
            e = weight.get((u, v))
            if e is None:
                break
            total += e.length
        else:
            if total > best_total:
                best, best_total = order, total
    if best is None:
        return None, 0, tried
    path = [(best[0], None)] + [(v, weight[(u, v)]) for u, v in zip(best, best[1:])]
    return path, best_total, tried


def spell(path, reads):
    """Sekuenca e një rruge: read-i i parë + pjesa e çdo read-i pasues pas mbivendosjes."""
    sequence = reads[path[0][0]]
    for r, e in path[1:]:
        sequence += reads[r][e.target_end:]
    return sequence
