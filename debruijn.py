

from collections import Counter

from algorithms import median, merge_sort


def count_kmers(reads, k):

    counts = Counter()
    for read in reads:
        for pos in range(len(read) - k + 1):
            kmer = read[pos:pos + k]
            if 'N' not in kmer:
                counts[kmer] += 1
    return counts


def choose_min_count(counts):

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
