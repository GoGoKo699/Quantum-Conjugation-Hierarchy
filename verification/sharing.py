"""Exact one-copy drift, unequal-batch optimization and Jacobi moments."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, prod

from branching import branches, couplings, shifts


def interlaces(v, b):
    return all(x >= z >= y for x, y, z in zip(v, v[1:], b))


def append_laws():
    counts = Counter()
    for d in range(2, 8):
        for v in combinations_with_replacement(range(2, -3, -1), d):
            t = [x-i for i, x in enumerate(v)]
            labels = set(branches(v))
            for b in tuple(labels):
                labels.update(c for _, c in shifts(b, 1))
            for b in labels:
                u = [x-i-1 for i, x in enumerate(b)]
                mass = couplings(t, u)
                assert min(mass) >= 0
                if not interlaces(v, b):
                    # Missing distinguished coordinate. There is one repair.
                    rows = [j for j, c in shifts(b, -1) if interlaces(v, c)]
                    cols = [i for i, w in shifts(v, 1) if interlaces(w, b)]
                    assert len(rows) == 1 and rows == cols
                    j = rows[0]
                    assert u[j] == t[j] and mass[j] == 0
                    counts["missing"] += 1
                    continue

                counts["labels"] += 1
                gain = [F(prod(a-x-1 for x in u if x != a),
                          prod(a-x for x in u if x != a)) for a in u]
                assert min(gain) >= 0 and sum(gain) == d-1
                for sign in (1, -1):
                    allowed = {i for i, w in shifts(v, sign) if interlaces(w, b)}
                    drift = [-x for x in mass]
                    total = moment = 0
                    for i, x in enumerate(t):
                        p = F(prod(x-y-(sign == -1) for y in u),
                              prod(x-y for y in t if y != x))
                        assert p >= 0 and bool(p) == (i in allowed)
                        if p:
                            updated = t.copy()
                            updated[i] += sign
                            drift = [a+p*b2 for a, b2 in zip(drift, couplings(updated, u))]
                            counts["edges"] += 1
                        total += p
                        moment += x*p
                    assert total == 1
                    assert moment == sum(v)-sum(b)-(d-1)*(sign == -1)
                    assert drift == ([0]*(d-1) if sign == 1 else gain)
    assert counts == dict(labels=4951, missing=7728, edges=23006)
    print("append laws:", dict(counts))


def cost_squared(d, m, n):
    if m <= n:
        return 4*d*n
    if m >= n+2*d:
        return 4*d*(m-d)
    return (m-n)**2 + 4*d*n


def optimize():
    cases = 0
    for d in range(2, 12):
        for m, n in product(range(5*d+1), range(2*d+1)):
            # Search all useful auxiliary counts, independently of the strip.
            best = min(max(0, m-b)**2 + 4*d*b for b in range(n, max(m, n)+1))
            assert cost_squared(d, m, n) == best
            cases += 1
    # On this lattice the continuum optima have integer counts.
    d = 64
    for q in range(0, 4*d+1, 16):
        pairs = [(m, n) for n in range(q*q//(4*d)+1)
                 for m in range(n+2*d+1) if cost_squared(d, m, n) <= q*q]
        count = max(m+n for m, n in pairs)
        assert count == (q if q <= d else F(q*q+d*d, 2*d))
        assert max(m for m, n in pairs) == (q if q <= 2*d else d+F(q*q, 4*d))
        assert {m-n for m, n in pairs if m+n == count} == {min(q, d)}
        if q == 2*d:
            assert (7*d//4, 3*d//4) in pairs and 4*count == 5*q
    print("auxiliary minima:", cases, "budget optima: 17")


def quadrature():
    # Diagonal similarity removes square roots. The first return moments
    # of the truncated matrix must first disagree at degree 2N.
    for d, size in product((4, 5, 9, 70, 1000), range(1, 13)):
        a = d-2
        z = [2*j+a for j in range(size)]
        diag = [(1-F(a*a, x*(x+2)))/2 for x in z]
        lower = [F(j*j*(j+a)**2, x*x*(x*x-1)) for j, x in enumerate(z)]
        state = [1]+[0]*(size-1)
        for power in range(2*size+1):
            moment = F(1, comb(d+power-1, power))
            if power == 2*size:
                assert state[0] < moment
                break
            assert state[0] == moment
            state = [diag[i]*state[i] + lower[i]*state[i-1]
                     + (state[i+1] if i+1 < size else 0) for i in range(size)]
    print("Jacobi truncations: 60, including the first omitted moment")


if __name__ == "__main__":
    append_laws()
    optimize()
    quadrature()
