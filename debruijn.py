"""Grafi De Bruijn dhe rruga e Eulerit: metoda e dytë e rindërtimit.

Çdo k-mer i reads është një brinjë nga prefiksi i tij (k-1 bazat e para) te sufiksi i tij
(k-1 bazat e fundit); nyjet janë (k-1)-mer-at. Numri i shfaqjeve vlerësohet ndaj mbulimit
tipik për të ruajtur kopjet e mundshme të përsëritjeve. Rindërtimi kalon nëpër brinjë me
rrugën e Eulerit. Ndryshe nga rruga e Hamiltonit (çdo nyje një
herë, problem NP-i vështirë), rruga e Eulerit gjendet në kohë lineare me algoritmin e Hierholzer-it.
Reads duhet të jenë të orientuara në të njëjtin drejtim (shih orient_reads).
"""

from collections import Counter

from algorithms import median, merge_sort


def count_kmers(reads, k):
    """Sa herë shfaqet çdo k-mer në të gjitha reads (pa ata me N)."""
    counts = Counter()
    for read in reads:
        for pos in range(len(read) - k + 1):
            kmer = read[pos:pos + k]
            if 'N' not in kmer:
                counts[kmer] += 1
    return counts


def choose_min_count(counts):
    """Pragu i frekuencës nga histogrami.

    K-mer-at me gabime leximi shfaqen rrallë (zakonisht 1 herë), ata të vërtetë afërsisht aq herë
    sa është mbulimi. Histogrami kërkohet për një luginë lokale para pikut kryesor.
    """
    if not counts:
        return 1
    histogram = Counter(counts.values())
    peak = max(counts.values())
    if peak <= 2:
        return 2

    valleys = [c for c in range(2, peak) if histogram[c] <= histogram[c - 1]
               and histogram[c] <= histogram[c + 1]]
    return min(valleys, key=lambda c: (histogram[c], c)) if valleys else 2


def hierholzer(graph, start):
    """Algoritmi i Hierholzer-it me një stivë.

    Ecim nga nyja në nyje me brinjë të papërdoruara dhe i fusim nyjet në stivë; kur një nyje
    nuk ka më brinjë, e heqim nga stiva dhe e shtojmë në rrugë. Rruga del në rend të kundërt.
    Çdo brinjë përdoret një herë, prandaj koha është O(E).
    """
    stack, path = [start], []
    while stack:
        node = stack[-1]
        if graph.get(node):
            stack.append(graph[node].pop())
        else:
            path.append(stack.pop())
    path.reverse()
    return path


def debruijn_assemble(reads, k, min_count=None, min_length=None):
    """Rindërtimi me De Bruijn. Kthen (contigs, stats)."""
    counts = count_kmers(reads, k)
    if min_count is None:
        min_count = choose_min_count(counts)
    solid = [kmer for kmer, c in counts.items() if c >= min_count]
    edges = set(solid)


    coverage = median([counts[kmer] for kmer in solid]) if solid else 1
    edge_copies = 0
    graph, in_degree, out_degree = {}, Counter(), Counter()
    for kmer in solid:
        u, v = kmer[:-1], kmer[1:]
        copies = max(1, int(round(counts[kmer] / max(1, coverage))))
        graph.setdefault(u, []).extend([v] * copies)
        out_degree[u] += copies
        in_degree[v] += copies
        edge_copies += copies
    nodes = list(graph) + [v for v in in_degree if v not in graph]


    starts = [u for u in nodes if out_degree[u] > in_degree[u]] + nodes
    trails = []
    for start in starts:
        while graph.get(start):
            path = hierholzer(graph, start)


            current = [path[0]]
            for u, v in zip(path, path[1:]):
                if u + v[-1] in edges:
                    current.append(v)
                else:
                    trails.append(current)
                    current = [v]
            trails.append(current)
    if min_length is None:
        min_length = 2 * k
    contigs = []
    for trail in trails:
        sequence = trail[0] + ''.join(node[-1] for node in trail[1:])
        if len(sequence) >= min_length:
            contigs.append(sequence)
    contigs = merge_sort(contigs, key=lambda s: -len(s))
    branching = sum(1 for u in nodes if out_degree[u] > 1 or in_degree[u] > 1)
    unbalanced = sum(1 for u in nodes if out_degree[u] != in_degree[u])
    stats = {'kmers': len(counts), 'min_count': min_count, 'edges': len(solid),
             'edge_copies': edge_copies, 'estimated_coverage': coverage, 'nodes': len(nodes),
             'branching': branching, 'unbalanced': unbalanced, 'trails': len(trails)}
    return contigs, stats
