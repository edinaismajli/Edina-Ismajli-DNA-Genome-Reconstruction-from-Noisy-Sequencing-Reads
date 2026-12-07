"""Grafi i reads: orientimi me pyll maksimal dhe rruga e Hamiltonit."""

from collections import deque

from algorithms import merge_sort
from dna_utils import reverse_complement
from overlap import best_shifts, build_index, count_shifts, remove_repeats


def orient_reads(reads, k, step, min_shared=3):
    """I kthen të gjitha reads në të njëjtin drejtim (vargun e njëjtë të ADN-së).

    1. Dy reads me të paktën `min_shared` k-mer-a të përbashkët lidhen me një brinjë:
       "i njëjti drejtim" (përputhen siç janë) ose "drejtim i kundërt" (njëri përputhet me
       reverse-complement-in e tjetrit).
    2. Ndërton një pyll shtrirës maksimal: lidhjet më të sigurta zgjidhen të parat dhe
       lidhjet që do të krijonin cikël kundërshtues anashkalohen.
    3. Reads me ngjyrë 1 kthehen në reverse-complement.
    Kthen (reads_e_orientuara, numri_i_reads_te_kthyera, konfliktet).
    """
    n = len(reads)
    index = build_index(reads, k, step)
    remove_repeats(index)
    relations = []
    for i, seq in enumerate(reads):
        same = {j: votes for j, shift, votes in best_shifts(count_shifts(seq, k, index), min_shared, i + 1)}
        opposite = {j: votes for j, shift, votes in
                    best_shifts(count_shifts(reverse_complement(seq), k, index), min_shared, i + 1)}
        for j in sorted(set(same) | set(opposite)):
            same_votes, opposite_votes = same.get(j, 0), opposite.get(j, 0)
            if same_votes == opposite_votes:
                continue
            is_same = same_votes > opposite_votes
            confidence = (abs(same_votes - opposite_votes), max(same_votes, opposite_votes))
            relations.append((confidence, i, j, is_same))



    relations.sort(key=lambda x: (-x[0][0], -x[0][1], x[1], x[2]))
    parent = list(range(n))
    rank = [0] * n

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    forest = [[] for _ in range(n)]
    for confidence, i, j, is_same in relations:
        root_i, root_j = find(i), find(j)
        if root_i == root_j:
            continue
        if rank[root_i] < rank[root_j]:
            root_i, root_j = root_j, root_i
        parent[root_j] = root_i
        if rank[root_i] == rank[root_j]:
            rank[root_i] += 1
        forest[i].append((j, is_same))
        forest[j].append((i, is_same))
    color = [None] * n
    for start in range(n):
        if color[start] is not None:
            continue
        color[start] = 0
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v, is_same in forest[u]:
                wanted = color[u] if is_same else 1 - color[u]
                if color[v] is None:
                    color[v] = wanted
                    queue.append(v)
    conflicts = sum((color[i] == color[j]) != is_same for _, i, j, is_same in relations)
    oriented = [reverse_complement(seq) if color[i] == 1 else seq for i, seq in enumerate(reads)]
    return oriented, color.count(1), conflicts


def greedy_paths(n, edges, active):
    """Rruga e Hamiltonit me algoritmin greedy.

    Rruga e Hamiltonit kalon nga çdo read një herë; me mbivendosjen totale më të madhe jep
    sekuencën më të shkurtër që i përmban të gjitha reads. Gjetja e saj e saktë është problem
    NP-i vështirë, prandaj: brinjët renditen nga mbivendosja më e gjatë (merge sort) dhe pranohen
    me radhë kur burimi s'ka ende pasardhës, caku s'ka ende paraardhës dhe nuk krijohet cikël.
    Koha O(E log E). Kthen listën e rrugëve; çdo rrugë është listë me (read, brinja); brinja e
    read-it të parë është None.
    """

    ordered = merge_sort(edges, key=lambda e: (-(e.length - 2 * e.errors), -e.length, e.errors))
    next_edge = {}
    has_previous = set()
    chain_start = list(range(n))
    chain_end = list(range(n))
    for e in ordered:
        a, b = e.source, e.target
        if not active[a] or not active[b] or a in next_edge or b in has_previous:
            continue
        if chain_start[a] == b:
            continue
        next_edge[a] = e
        has_previous.add(b)
        first, last = chain_start[a], chain_end[b]
        chain_end[first] = last
        chain_start[last] = first
    paths = []
    for r in range(n):
        if active[r] and r not in has_previous:
            path = [(r, None)]
            while path[-1][0] in next_edge:
                e = next_edge[path[-1][0]]
                path.append((e.target, e))
            paths.append(path)
    return paths


def exact_path(nodes, edges):
    """Rruga e Hamiltonit me programim dinamik Held–Karp (O(n²·2ⁿ)).

    `nodes` kufizohet nga main.py në 16 reads që memoria të mbetet praktike. Kthen rrugën,
    pikët e saj dhe numrin e kalimeve të shqyrtuara.
    """
    weight = {}
    for e in edges:
        current = weight.get((e.source, e.target))
        if current is None or (e.length - 2 * e.errors) > (current.length - 2 * current.errors):
            weight[(e.source, e.target)] = e
    n = len(nodes)
    if n == 0:
        return None, 0, 0
    dp = {}
    parent = {}
    for i in range(n):
        state = (1 << i, i)
        dp[state] = 0
        parent[state] = None
    tried = 0
    for mask in range(1 << n):
        for last in range(n):
            state = (mask, last)
            score = dp.get(state)
            if score is None:
                continue
            for nxt in range(n):
                bit = 1 << nxt
                if mask & bit:
                    continue
                edge = weight.get((nodes[last], nodes[nxt]))
                if edge is None:
                    continue
                tried += 1
                new_state = (mask | bit, nxt)
                new_score = score + edge.length - 2 * edge.errors
                if new_score > dp.get(new_state, -1):
                    dp[new_state] = new_score
                    parent[new_state] = state
    full = (1 << n) - 1
    endings = [(dp[(full, last)], last) for last in range(n) if (full, last) in dp]
    if not endings:
        return None, 0, tried
    best_total, last = max(endings)
    mask = full
    order = []
    while True:
        order.append(nodes[last])
        previous = parent[(mask, last)]
        if previous is None:
            break
        mask, last = previous
    order.reverse()
    path = [(order[0], None)] + [(v, weight[(u, v)]) for u, v in zip(order, order[1:])]
    return path, best_total, tried


def spell(path, reads):
    """Sekuenca e një rruge: read-i i parë + pjesa e çdo read-i pasues pas mbivendosjes."""
    sequence = reads[path[0][0]]
    for r, e in path[1:]:
        sequence += reads[r][e.target_end:]
    return sequence
