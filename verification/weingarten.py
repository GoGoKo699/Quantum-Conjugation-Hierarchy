"""Compare every one-query moment to an independent Weingarten integral.

Run python3 verification/weingarten.py. This standard-library check uses finite.py
only to obtain the matrices to compare against.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import lcm

if __package__:
    from .finite import objective
else:
    from finite import objective


def cycle_type(p):
    lengths = []
    unseen = set(range(len(p)))
    while unseen:
        i = next(iter(unseen))
        size = 0
        while i in unseen:
            unseen.remove(i)
            i = p[i]
            size += 1
        lengths.append(size)
    return tuple(sorted(lengths))


def solve(A, b):
    """Find any rational solution of a consistent, possibly singular system."""
    rows = [list(map(Q, row + [x])) for row, x in zip(A, b)]
    pivots = []
    for col in range(len(A)):
        r = len(pivots)
        i = next((j for j in range(r, len(A)) if rows[j][col]), None)
        if i is None:
            continue
        rows[i], rows[r] = rows[r], rows[i]
        rows[r] = [x / rows[r][col] for x in rows[r]]
        for j, row in enumerate(rows):
            if j != r and row[col]:
                rows[j] = [x - row[col] * y for x, y in zip(row, rows[r])]
        pivots.append(col)
    if any(row[-1] for row in rows[len(pivots):]):
        raise ArithmeticError("inconsistent class system")
    x = [Q()] * len(A)
    for i, col in enumerate(pivots):
        x[col] = rows[i][-1]
    return x


def matmul(A, B):
    cols = list(zip(*B))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in A]


def weingarten(d, perms):
    """Return integer W and denominator L with W/L the Gram pseudoinverse."""
    kinds = {c: i for i, c in enumerate(dict.fromkeys(map(cycle_type, perms)))}
    class_id = {p: kinds[cycle_type(p)] for p in perms}
    pair = [[class_id[tuple(p.index(i) for i in q)] for q in perms] for p in perms]
    gram_values = [d**len(c) for c in kinds]
    K = [[gram_values[j] for j in row] for row in pair]

    # Restrict K to class functions with one coordinate per conjugacy class.
    # For symmetric K, solving K^3 z = K delta and setting w = K z selects
    # K^+ delta, even in the presence of zero eigenvalues. The identity is
    # first in perms, so its class also comes first in the restricted system.
    M = []
    for i, p in enumerate(perms):
        if class_id[p] == len(M):
            row = [0] * len(kinds)
            for q, x in zip(perms, K[i]):
                row[class_id[q]] += x
            M.append(row)
    z = solve(matmul(M, matmul(M, M)), gram_values)
    w = [sum(x*y for x, y in zip(row, z)) for row in M]
    L = lcm(*(x.denominator for x in w))
    values = [int(L*x) for x in w]
    W = [[values[j] for j in row] for row in pair]

    # Check all four Moore-Penrose conditions on the full permutation space.
    KW = matmul(K, W)
    WK = matmul(W, K)
    for A in (KW, WK):
        if A != list(map(list, zip(*A))):
            raise ArithmeticError("asymmetric projector")
    for P, A in ((KW, K), (WK, W)):
        if matmul(P, A) != [[L*x for x in row] for row in A]:
            raise ArithmeticError("failed reflexive identity")
    return W, L


def integrator(d, n):
    perms = list(permutations(range(n)))
    W, L = weingarten(d, perms)

    @cache
    def matchings(indices):
        groups = {}
        for j, p in enumerate(perms):
            reordered = tuple(indices[i] for i in p)
            groups.setdefault(reordered, []).append(j)
        return {key: tuple(group) for key, group in groups.items()}

    @cache
    def weight(rows, columns):
        return sum(W[i][j] for i in rows for j in columns)

    def entry(left, right):
        # left and right expand conjugate(v). Conjugate left for R[i,j].
        total = 0
        for x, y, u, v in left:
            for a, b, c, e in right:
                rows = matchings(x + c).get(u + a)
                if rows:
                    cols = matchings(y + e).get(v + b)
                    if cols:
                        total += weight(rows, cols)
        return Q(total, L)

    return entry


def expansion(d, k, signs, direction):
    """Expand conjugate(A_ia) times the target in ordered output coordinates."""
    basis = []
    for i, a, *out in product(range(d), repeat=k + 2):
        terms = []
        for path in product(range(d), repeat=k):
            # Each entry gives (row, column, is_conjugated).
            factors = [(i, a, True)] if direction == 0 else [(a, i, False)]
            for h, o in zip(path, out):
                factors.extend([(h, 0, signs[0] == "-"), (o, h, signs[1] == "-")])
            terms.append(tuple(
                tuple(f[axis] for f in factors if f[2] == conjugated)
                for conjugated in (False, True) for axis in (0, 1)
            ))
        basis.append(terms)
    return basis


def main():
    count = 0
    for d, k in ((3, 1), (2, 2), (3, 2)):
        entry = integrator(d, 2*k + 1)
        for signs, direction in product(("-+", "+-"), (0, 1)):
            R = objective(d, k, signs, direction)
            basis = expansion(d, k, signs, direction)
            for i, left in enumerate(basis):
                for j, right in enumerate(basis):
                    if entry(left, right) != R[i][j]:
                        raise AssertionError((d, k, signs, direction, i, j))
                    count += 1
        print(f"D={d} k={k} checked {4 * len(basis)**2:,} entries")
    if count != 30_184:
        raise AssertionError("wrong number of entries")
    print(f"All {count:,} one-query entries agree exactly.")


if __name__ == "__main__":
    main()
