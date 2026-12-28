"""Exact checks of Gaussian matchings, repeated modes and batch amplification."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod


@cache
def matchings(k):
    return tuple(tuple(zip(left, right))
                 for size in range(k + 1)
                 for left in combinations(range(k), size)
                 for right in permutations(range(k), size))


@cache
def components(k, incoming, outgoing, flags):
    """Classify open chains and count cycles two ways, including parallel edges."""
    neighbors = [[None, None] for _ in range(2 * k)]
    for color, pairs in enumerate((incoming, outgoing)):
        for x, y in pairs:
            neighbors[x][color] = k + y
            neighbors[k + y][color] = x

    counts = Counter()
    unseen = set(range(2 * k))
    while unseen:
        stack = [next(iter(unseen))]
        ends = []
        size = 0
        while stack:
            v = stack.pop()
            if v not in unseen:
                continue
            unseen.remove(v)
            size += 1
            for color, w in enumerate(neighbors[v]):
                if w is None:
                    # An unmatched creation moves to the opposite vector.
                    ends.append((color, (v < k) ^ flags[color]))
                else:
                    stack.append(w)
        if not ends:
            counts["cycles"] += 1
            counts["long"] += size > 2
            continue
        (a, left), (b, right) = ends
        if size == 1:
            valid = (left == right) == (flags[a] == flags[b])
        elif size % 2 == 0:  # odd edge count
            valid = a == b and left != right
            counts["odd"] += 1
        else:
            valid = a != b and left == right and all(flags)
            counts["even"] += 1
        if not valid:
            raise AssertionError((neighbors, flags, ends))

    # Scan the second matching online. Each cycle must force its partner.
    label = list(range(2 * k))
    for x, y in incoming:
        label[x] = k + y
    available = set(range(k, 2 * k))
    forced = 0
    for x, y in outgoing:
        a, b = label[x], label[k + y]
        if a == b:
            if {v for v in available if label[v] == a} != {k + y}:
                raise AssertionError(("ambiguous closure", incoming, outgoing))
            forced += 1
        else:
            label = [b if c == a else c for c in label]
        available.remove(k + y)
    if forced != counts["cycles"]:
        raise AssertionError((incoming, outgoing, counts, forced))
    return counts


def check_graphs():
    # Splitting separates patterns. Stress a single class with all switch sets.
    totals = Counter()
    for k, s in ((2, 5), (3, 3), (4, 2)):
        for flags in product((False, True), repeat=s):
            histogram = Counter()
            choices = [matchings(k) if flag else ((),) for flag in flags]
            for layers in product(*choices):
                ell = sum(map(len, layers))
                touched = max(len({p[i] for layer in layers for p in layer})
                              for i in (0, 1))
                cycles = 0
                for h in range(s - 1):
                    part = components(k, layers[h], layers[h + 1], flags[h:h + 2])
                    cycles += part["cycles"]
                    totals.update(part)
                if ell - cycles < touched:
                    raise AssertionError((layers, ell, cycles, touched))
                histogram[ell, cycles] += 1
                totals["lists"] += 1
            for (ell, cycles), count in histogram.items():
                if count > 3 ** (s * k) * k ** (ell - cycles):
                    raise AssertionError((k, s, ell, cycles, count))
    if totals != dict(lists=119743, cycles=96550, long=14416, odd=268400, even=66664):
        raise AssertionError(totals)
    print("Matching lists and components:", dict(totals))


@cache
def one_mode(a, b):
    # Input coefficients 1,...,5 in the unnormalized basis with norm squared n!.
    direct = ordered = incomplete = 0
    for n in range(5):
        m = a + n - b
        if not 0 <= m < 5:
            continue
        weight = (n + 1) * (m + 1)
        direct += weight * factorial(a + n)
        for r in range(max(0, b - n), min(a, b) + 1):
            ways = comb(a, r) * comb(b, r) * factorial(r)
            term = weight * ways * factorial(n) * factorial(m) // factorial(n - b + r)
            ordered += term
            if r in (0, min(a, b)):
                incomplete += term
    if direct != ordered:
        raise AssertionError((a, b, direct, ordered))
    return direct, ordered, incomplete


def check_modes():
    cases = ((1, 3), (2, 2), (2, 4), (3, 2), (3, 3))
    pairs = 0
    for s, k in cases:
        occupations = Counter()
        for labels in product(range(2), repeat=s * k):
            counts = [0] * (4 * s)
            for i in range(0, s * k, s):
                path = (0,) + labels[i:i + s]
                for h in range(s):
                    counts[4 * h + 2 * path[h] + path[h + 1]] += 1
            occupations[tuple(counts)] += 1
        norms = [0, 0, 0]
        for (a, m), (b, n) in product(occupations.items(), repeat=2):
            factors = [one_mode(x, y) for x, y in zip(a, b)]
            for i, terms in enumerate(zip(*factors)):
                norms[i] += m * n * prod(terms)
            pairs += m * n
        # Omitting intermediate contractions must change each answer.
        if norms[0] != norms[1] or not 0 < norms[2] < norms[0]:
            raise AssertionError((s, k, norms))
    if pairs != sum(4 ** (s * k) for s, k in cases):
        raise AssertionError(pairs)
    print(f"Repeated-mode norms and negative controls: {len(cases)}, label pairs: {pairs}")


def amplified(a, b, r):
    """Exact success fraction for odd r and sin(theta)^2 = a/b."""
    if r == 1:
        return a, b
    if 2 * r * r * a >= 5 * b:  # r theta >= sqrt(5/2) > pi/2
        return 1, 1
    # Otherwise r theta <= (pi/2) r sin(theta) < pi. Its cosine detects
    # attenuation. Compute b^m cos((2m+1)theta)/cos(theta), m = (r-1)/2.
    value, following = 1, b - 4 * a
    for _ in range(r // 2):
        value, following = following, 2 * (b - 2 * a) * following - b * b * value
    if value <= 0:
        return 1, 1
    scale = b ** r
    return scale - (b - a) * value ** 2, scale


def check_amplification():
    batches = stages = 0
    for d in (1, 2, 5, 13, 64, 257, 1024):
        for k in sorted({1, max(1, d // 4), max(1, d // 2), d}):
            for t in sorted({k, (d + k) // 2, d}):
                for r in (1, 3, 19, 201, 10001):
                    batches += 1
                    for h in range(k):
                        p, q = amplified((t - h) * (h + 1), (d + t - h - 1) * (d + h), r)
                        # Replacing pi^2 by 9 strengthens the stage lower bound.
                        lower = (k - h) * (h + 1) * min(9 * d * d, r * r * t * k)
                        if not 0 < p <= q or p * k * k * 9 * d * d < q * lower:
                            raise AssertionError((d, k, t, r, h))
                        stages += 1
    if (batches, stages) != (255, 22200):
        raise AssertionError((batches, stages))
    print(f"Batch amplification: {batches} batches, {stages} stages")


if __name__ == "__main__":
    check_graphs()
    check_modes()
    check_amplification()
