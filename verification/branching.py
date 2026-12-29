"""Rational one-box couplings and progress estimates, with zero-based rows."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod


def partitions(n, cap):
    if not n:
        yield ()
    for i in range(min(n, cap), 0, -1):
        for rest in partitions(n-i, i):
            yield (i,) + rest


def signatures(limit, d):
    for n in range(limit+1):
        for p in range(n+1):
            for a in partitions(p, p):
                for b in partitions(n-p, n-p):
                    yield a + (0,)*(d-len(a)-len(b)) + tuple(-i for i in b[::-1])


def branches(v):
    return product(*(range(b, a+1) for a, b in zip(v, v[1:])))


def shifts(v, t):
    for i, u in enumerate(v):
        if t == 1 and (i == 0 or u < v[i-1]) or t == -1 and (i+1 == len(v) or u > v[i+1]):
            yield i, v[:i] + (u+t,) + v[i+1:]


def neg(v):
    return -sum(x for x in v if x < 0)


def positive(v):
    return tuple(max(x, 0) for x in v)


def casimir(v):
    return sum(x*(x+len(v)-1-2*i) for i, x in enumerate(v))


def progress(v, u):
    w = sum(v) - sum(u)
    return F(casimir(v)-casimir(u)-w*w+sum(u)-len(u)*w, 2)


def couplings(ts, rs):
    """Off-diagonal squares from the characteristic polynomial at each row."""
    return [F(-prod(r-t for t in ts), prod(r-r2 for r2 in rs if r2 != r)) for r in rs]


def arrow(ts, rs):
    # Recover all squared overlaps from the diagonal resolvent residues.
    assert len(set(ts)) == len(ts) == len(rs)+1
    assert len(set(rs)) == len(rs) and not set(ts).intersection(rs)
    x = [F(prod(t-r for r in rs), prod(t-t2 for t2 in ts if t2 != t)) for t in ts]
    b2 = couplings(ts, rs)
    assert min(x) > 0 and sum(x) == 1 and all(z > 0 for z in b2)
    m = [[z*b/(t-r)**2 for z, t in zip(x, ts)] for b, r in zip(b2, rs)]
    assert all(sum(row) == 1 for row in m)
    assert all(x[i] + sum(row[i] for row in m) == 1 for i in range(len(ts)))
    return x, b2, m


def cancellation(v, u, h, ts, rs, b2, low, counts):
    """Erase the negative signatures and compare the retained row residues."""
    d = len(v)
    high = [j for j in range(len(rs)) if j not in low]
    reduced = couplings([ts[0]] + [ts[j+1] for j in high], [rs[j] for j in high])
    a = progress(v, u)
    a_plus = progress(positive(v), positive(u))
    assert sum(b2) == a and sum(reduced) == a_plus
    assert sum(rs[i]-ts[i+1] for i in low) == h
    for j, c in zip(high, reduced):
        ratio = prod(F(rs[j]-ts[i+1], rs[j]-rs[i]) for i in low)
        assert b2[j] == ratio*c and ratio >= 1
    diff = a-a_plus-sum(b2[i] for i in low)
    assert diff == sum(b2[j] for j in high)-a_plus and diff >= 0
    assert (diff > 0) == bool(high and low)
    counts["mixed"] += int(diff > 0)

    # In each upper eigendirection, the lower row j has amplitude proportional
    # to b_j/(t-r_j). Divide out that nonzero amplitude in the column identity
    # to obtain a rational test of both remainder signs.
    w = sum(v)-sum(u)
    for j in low:
        for t in (ts[0], *(ts[i+1] for i in high)):
            leading = t-rs[j]
            right_shift, left_action = rs[j]-w+d, t-w
            assert d == leading + right_shift - left_action
            counts["reversed"] += int(d != leading - right_shift + left_action)
            counts["signs"] += 1


def check(limit=10, d=21):
    assert d > 2*limit
    counts = Counter()
    for v in signatures(limit, d):
        n = sum(map(abs, v))
        for direction in (1, -1):
            # Enumerate row and column labels independently.
            rows, cols = defaultdict(list), defaultdict(list)
            for b in branches(v):
                rows[b].append((-1, b))
                for j, u in shifts(b, direction):
                    rows[u].append((j, b))
            for i, target in shifts(v, direction):
                for u in branches(target):
                    cols[u].append((i, target))
            assert rows.keys() == cols.keys()
            for u, in_labels in rows.items():
                out_labels = sorted(cols[u])
                assert len(in_labels) == len(out_labels)
                counts["blocks"] += 1
                if all(j != -1 for j, _ in in_labels):
                    assert len(in_labels) == 1
                    if direction == 1:
                        (j, b), = in_labels
                        (i, target), = out_labels
                        assert j == i and u[j] == v[j]+1
                        assert neg(v)-neg(b) == neg(target)-neg(u)
                    counts["absent"] += 1
                    continue
                rows_v = sorted((j, b) for j, b in in_labels if j != -1)
                ts = [v[i]-i if direction == 1 else -v[i]-d+i+1 for i, _ in out_labels]
                rs = [b[j]-j if direction == 1 else -b[j]-d+j+2 for j, b in rows_v]
                assert sum(ts)-sum(rs) == direction*(sum(v)-sum(u))
                x, b2, m = arrow(ts, rs)
                assert sum(a*b for a, b in zip(ts, x)) == sum(ts)-sum(rs)
                if direction == -1:
                    stay = sum(x[i] for i, (j, _) in enumerate(out_labels) if v[j] > 0)
                    assert stay <= F(2*n, d)
                    if not any(u):
                        assert stay == F(v[0], d+v[0]-v[-1]-1)
                    continue

                assert [j for j, _ in rows_v] == [j for j, y in enumerate(u) if y > v[j+1]]
                assert [i for i, _ in out_labels] == [0] + [j+1 for j, _ in rows_v]
                h = neg(v)-neg(u)
                low = [i for i, (_, b) in enumerate(rows_v) if neg(v)-neg(b) < h]
                lower = [i for i, (_, target) in enumerate(out_labels) if neg(target)-neg(u) < h]
                assert lower == [i+1 for i in low]
                upper = [j for j in range(len(ts)) if j not in lower]
                assert all(ts[i]-ts[j] >= d-n+1 for i in upper for j in lower)
                crossing = sum(m[i][j] for i in low for j in upper)
                assert crossing <= F(h, d-n+1)
                cancellation(v, u, h, ts, rs, b2, low, counts)

    assert counts["mixed"] > 0 and 0 < counts["reversed"] < counts["signs"]
    print(f"Branching blocks: {counts['blocks']}, absent x: {counts['absent']}, "
          f"both row groups: {counts['mixed']}")
    print(f"Column identity: {counts['signs']} components, "
          f"reversing both signs ruled out in {counts['reversed']}")


if __name__ == "__main__":
    check()
