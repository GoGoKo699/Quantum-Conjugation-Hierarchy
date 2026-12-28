"""Integer Wick and rewiring checks, followed by rational Haar interpolation."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import comb, prod


def components(n, edges):
    labels = list(range(n))
    for i, j in edges:
        a, b = labels[i], labels[j]
        if a != b:
            labels = [a if x == b else x for x in labels]
    return labels


def cycles(p):
    return len(set(components(len(p), enumerate(p))))


def pairings(ends):
    if not ends:
        yield ()
        return
    for i in range(1, len(ends)):
        for rest in pairings(ends[1:i] + ends[i + 1:]):
            yield ((ends[0], ends[i]),) + rest


def wick(j, k):
    # Count free row and column indices. The k open paths have fixed columns.
    n = 2 * j * k
    rows = tuple((i, i + 1) for i in range(0, n, 2))
    cols = tuple((i - 1, i) for i in range(2, n, 2) if (i // 2) % j)
    total = count = 0
    for pairs in pairings(tuple(range(n))):
        free_rows = len(set(components(n, rows + pairs)))
        free_cols = len(set(components(n, cols + pairs))) - k
        total += k ** (free_rows + free_cols)
        count += 1
    if count != prod(range(1, n, 2)):
        raise AssertionError((j, k, count))
    return total


def scalar_moment(j, k):
    """Expand (((G^T G)^j)[0, 0])^k directly in independent real Gaussians."""
    monomials = []
    for rows in product(range(k), repeat=j):
        for middle in product(range(k), repeat=j - 1):
            cols = (0,) + middle + (0,)
            monomials.append(tuple((row, c) for i, row in enumerate(rows)
                                   for c in cols[i:i + 2]))
    total = 0
    for terms in product(monomials, repeat=k):
        powers = Counter(entry for term in terms for entry in term)
        if all(n % 2 == 0 for n in powers.values()):
            total += prod(prod(range(1, n, 2)) for n in powers.values())
    return total


def rewire(j, k, signs, p):
    moved = [i for i, dest in enumerate(p) if dest != i]
    # The row and column ends of a conjugated slot exchange roles.
    links = [(2 * i + signs[i % j], 2 * p[i] + 1 - signs[p[i] % j]) for i in moved]
    inputs, outputs, inner = [], [], []
    for copy in range(k):
        cuts = [i for i in moved if i // j == copy]
        if cuts:
            inputs.append(2 * cuts[0])
            outputs.append(2 * cuts[-1] + 1)
            inner.extend((2 * a + 1, 2 * b) for a, b in zip(cuts, cuts[1:]))

    label = components(2 * j * k, links + inner)
    starts = Counter(label[i] for i in inputs)
    ends = Counter(label[i] for i in outputs)
    lengths = Counter(label[i] for i, _ in inner)
    loops = [n for c, n in lengths.items() if c not in starts and c not in ends]
    h = len(loops)
    short = loops.count(1)
    b = sum(n == 2 for n in starts.values())
    b0 = sum(n == 2 and lengths[c] == 0 for c, n in starts.items())
    t, r = len(inputs), len(moved)
    length = len(p) - cycles(p)
    if (b != sum(n == 2 for n in ends.values())
            or any(n != 2 for n in (starts + ends).values())
            or r - t != len(inner)
            or r - t < b - b0 + short + 2 * (h - short)
            or 2 * length < r
            or 2 * (length - h) + short - b + b0 < t):
        raise AssertionError((signs, p, starts, ends, lengths))
    return k ** (len(p) - length + h), b0


def check_wires():
    cases = 0
    for j, k in ((2, 2), (3, 2), (2, 3)):
        exact = wick(j, k)
        if exact != scalar_moment(j, k):
            raise AssertionError(("Wick expansion", j, k))
        if j == 2:
            # The scalar is A(A+B) with independent chi-squares of k and k-1 degrees.
            def chi_moment(d, m):
                return prod(range(d, d + 2 * m, 2))

            closed = sum(comb(k, i) * chi_moment(k, 2 * k - i) * chi_moment(k - 1, i)
                         for i in range(k + 1))
            if closed != exact:
                raise AssertionError(("chi-square expansion", j, k))
        largest = short_inputs = 0
        for signs in product(range(2), repeat=j):
            total = 0
            for p in permutations(range(j * k)):
                weight, b0 = rewire(j, k, signs, p)
                total += weight
                short_inputs += b0
                cases += 1
            if total > exact:
                raise AssertionError((j, k, signs, total, exact))
            largest = max(largest, total)
        if not short_inputs:
            raise AssertionError(("missing direct input pairs", j, k))
        print(f"j={j}, k={k}: max permutation sum {largest}, Wick moment {exact}")
    if cases != 8736:
        raise AssertionError(cases)
    print(f"Permutations across signs: {cases}")


def solve(gram, rhs):
    """Gauss-Jordan elimination over the rationals."""
    rows = [list(map(Fraction, row + [y])) for row, y in zip(gram, rhs)]
    for col, pivot in enumerate(rows):
        # All leading principal minors are positive when D >= j k.
        scale = pivot[col]
        pivot[:] = [x / scale for x in pivot]
        for i, row in enumerate(rows):
            if i != col and row[col]:
                factor = row[col]
                row[:] = [x - factor * y for x, y in zip(row, pivot)]
    return [row[-1] for row in rows]


def interpolation(j, k):
    n = j * k
    d_ambient = 4 * j * n + 7
    ranks = range(n, 2 * n + 1)
    group = list(permutations(range(n)))
    index = {p: i for i, p in enumerate(group)}
    powers = [cycles(p) for p in group]
    preserves = [all(i % j == x % j for i, x in enumerate(p)) for p in group]
    gram = []
    for p in group:
        inverse = [p.index(i) for i in range(n)]
        gram.append([d_ambient ** cycles(tuple(inverse[i] for i in q)) for q in group])

    # Extrapolate the traces in reciprocal rank, then recover the operator.
    moment = [Fraction(0)] * len(group)
    for d in ranks:
        weight = prod(Fraction(d, d - h) for h in ranks if h != d)
        for i, good in enumerate(preserves):
            if good:
                moment[i] += weight * Fraction(d_ambient, d) ** n * d ** powers[i]
    identity = [1] + [0] * (len(group) - 1)
    if moment != [d_ambient ** n * x for x in identity]:
        raise AssertionError(("extrapolation", j, k))
    coeff = solve(gram, moment)
    direct = [Fraction(1, d_ambient ** (n - c)) for c in powers]
    recovered = [Fraction(0)] * len(group)
    for p, x in zip(group, coeff):
        for q, y in zip(group, direct):
            recovered[index[tuple(p[i] for i in q)]] += x * y
    if recovered != identity or coeff == identity:
        raise AssertionError(("projector inversion", j, k))


if __name__ == "__main__":
    check_wires()
    cases = ((1, 3), (2, 2), (2, 1), (3, 1))
    for j, k in cases:
        interpolation(j, k)
    print(f"Rational projector inversions: {len(cases)}")
