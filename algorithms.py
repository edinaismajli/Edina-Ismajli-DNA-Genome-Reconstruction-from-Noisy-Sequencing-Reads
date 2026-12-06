"""Algoritmet bazë të lëndës: renditja me merge sort dhe disa algoritme numerike."""


def merge_sort(items, key=lambda x: x):
    """Merge sort (renditje me bashkim).

    Relacioni i rekurencës: T(n) = 2 T(n/2) + O(n)
      - dy thirrje rekursive për dy gjysmat me n/2 elemente,
      - bashkimi (merge) i dy listave të renditura kushton O(n).
    Zgjidhja (teorema master): T(n) = O(n log n). Hapësira shtesë: O(n).
    Është i qëndrueshëm: elementet me çelës të barabartë mbajnë rendin fillestar.
    """
    if len(items) <= 1:
        return list(items)
    middle = len(items) // 2
    left = merge_sort(items[:middle], key)
    right = merge_sort(items[middle:], key)
    result = []
    i = j = 0
    while i < len(left) and j < len(right):
        if key(right[j]) < key(left[i]):
            result.append(right[j])
            j += 1
        else:                       # në barazim merret i majti: renditje e qëndrueshme
            result.append(left[i])
            i += 1
    result.extend(left[i:])
    result.extend(right[j:])
    return result


def mean(values):
    return sum(values) / len(values) if values else 0.0


def median(values):
    """Mediana: vlera në mes të listës së renditur."""
    if not values:
        return 0.0
    ordered = merge_sort(values)
    n = len(ordered)
    if n % 2 == 1:
        return ordered[n // 2]
    return (ordered[n // 2 - 1] + ordered[n // 2]) / 2.0


def least_squares_slope(x, y):
    """Pjerrësia b e drejtëzës y = a + b·x me katrorët më të vegjël:

        b = (n·Σxy − Σx·Σy) / (n·Σx² − (Σx)²)

    Me x = log(numri i reads) dhe y = log(koha), b është eksponenti i kompleksitetit:
    koha ≈ c · n^b  (b ≈ 1 rritje lineare, b ≈ 2 rritje kuadratike).
    """
    n = len(x)
    sx, sy = sum(x), sum(y)
    sxx = sum(v * v for v in x)
    sxy = sum(a * b for a, b in zip(x, y))
    return (n * sxy - sx * sy) / (n * sxx - sx * sx)


def phred_to_error(quality):
    """Cilësia Phred Q tregon probabilitetin e gabimit: p = 10^(−Q/10).

    Q = 10 -> 1 gabim në 10 baza, Q = 20 -> 1 në 100, Q = 30 -> 1 në 1000.
    """
    return 10 ** (-quality / 10.0)
