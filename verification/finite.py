"""Verify zero- and one-query mixed-word optima using only rational arithmetic.

Run with Python 3.10+ and the standard library. No input files are needed.
A minus sign means conjugation. Read the signs in application order.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import lcm, prod


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def ordered(entries):
    return tuple(sorted(entries))


def haar(d):
    """Integrate U^u times conjugate(U)^v for sorted tuples of (row, column)."""
    @cache
    def integrate(u, v):
        if not u and not v:
            return Q(1)
        if not u or not v or u[-1][0] != v[-1][0]:
            return Q()
        r = u[-1][0]
        a = [j for i, j in u if i == r]
        b = [j for i, j in v if i == r]
        if len(a) != len(b):
            return Q()
        rem_u, rem_v = u[:-len(a)], v[:-len(b)]

        # Conditional on earlier rows, row r is uniform on the unit sphere
        # of their orthogonal complement. In each projector factor use -1
        # for delta[j,k] and s >= 0 for -U[s,j] * conjugate(U[s,k]).
        total = Q()
        for perm in permutations(b):  # count repetitions
            factors = [range(-int(j == k), r) for j, k in zip(a, perm)]
            for indices in product(*factors):
                extra = [(s, j, k) for s, j, k in zip(indices, a, perm) if s >= 0]
                left = rem_u + tuple((s, j) for s, j, k in extra)
                right = rem_v + tuple((s, k) for s, j, k in extra)
                total += (-1)**len(extra) * integrate(ordered(left), ordered(right))
        return total / prod(range(d - r, d - r + len(a)))

    return integrate


def objective(d, k, signs, direction):
    """Full ordered-output moment E[v v*]. None denotes a zero-query strategy."""
    integrate = haar(d)
    legs = list(product(range(d), repeat=k))
    queries = [None] if direction is None else product(range(d), repeat=2)
    basis = []
    for query in queries:
        for output in legs:
            terms = []
            for hidden in legs:
                # Each term of v is the query entry times the conjugated target.
                u, v = [(h, 0) for h in hidden], list(zip(output, hidden))
                if signs == "+-":
                    u, v = v, u
                if direction == 0:
                    u.append(query)
                if direction == 1:
                    v.append(query[::-1])  # (U adjoint)[i,a] = conjugate(U[a,i])

                # Independent left and right diagonal phases must balance.
                charge = [0] * (2 * d)
                for entries, sign in ((u, 1), (v, -1)):
                    for i, j in entries:
                        charge[i] += sign
                        charge[d + j] += sign
                terms.append((tuple(u), tuple(v), charge))
            basis.append(terms)

    def integral(left, right):
        total = Q()
        for a, b, x in left:
            for c, e, y in right:
                if x == y:
                    total += integrate(ordered(a + e), ordered(b + c))
        return total

    R = [[integral(x, y) for y in basis] for x in basis]
    integrate.cache_clear()
    trace = sum(row[i] for i, row in enumerate(R))
    check(trace == (1 if direction is None else d), "wrong moment trace")
    check(R == list(map(list, zip(*R))), "asymmetric moment matrix")
    return R


def positive(M, nullity=0):
    """Test positivity and prescribed nullity by fraction-free elimination."""
    n = len(M)
    check(all(len(row) == n for row in M), "matrix is not square")
    check(M == list(map(list, zip(*M))), "matrix is not symmetric")
    scale = lcm(*(x.denominator for row in M for x in row))
    A = [[x.numerator * (scale // x.denominator) for x in row] for row in M]
    prev, null = 1, 0
    for k in range(n):
        pivot = A[k][k]
        if not pivot:
            # A PSD matrix with zero diagonal must vanish along that row.
            check(not any(A[k][k:]), "nonzero residual row at zero pivot")
            null += 1
            continue
        check(pivot > 0, "negative pivot")
        for i in range(k + 1, n):
            for j in range(i, n):
                num = pivot * A[i][j] - A[k][i] * A[k][j]
                A[i][j], rest = divmod(num, prev)
                check(rest == 0, "inexact division")
        prev = pivot
    check(null == nullity, "wrong multiplicity of zero")


def trace_output(X, d, t):
    return [[sum(X[i*t + o][j*t + o] for o in range(t))
             for j in range(d*d)] for i in range(d*d)]


def slack(B, R, t):
    return [[(i % t == j % t) * B[i // t][j // t] - x
             for j, x in enumerate(row)] for i, row in enumerate(R)]


def verify(d, k, R, X, B):
    """Check the raw primal and dual constraints and return objective bounds."""
    t, n = d**k, d**(k + 2)
    check(len(X) == len(R) == n and len(B) == d*d, "wrong dimensions")
    positive(X)
    T = trace_output(X, d, t)
    G = [row[:d] for row in T[:d]]
    check(sum(G[i][i] for i in range(d)) == 1, "wrong input trace")
    for i, j in product(range(d*d), repeat=2):
        expected = (i // d == j // d) * G[i % d][j % d]
        check(T[i][j] == expected, "wrong primal partial trace")

    hi = sum(B[i*d][i*d] for i in range(d))
    for a, b in product(range(d), repeat=2):
        total = sum(B[i*d + a][i*d + b] for i in range(d))
        check(total == (a == b) * hi, "wrong dual partial trace")
    positive(slack(B, R, t))
    lo = sum(R[i][j] * X[j][i] for i, j in product(range(n), repeat=2))
    check(0 <= lo <= hi <= 1, "invalid objective bounds")
    return lo, hi


# k, d, signs in application order, direction (0 forward, 1 adjoint).
# Each row gives five rational parameters with common denominator 10^25.
SEEDS = {
    "13-+0": [
        1786167304181595594167569, 1657839627313045937047194, 145042018507644096120479,
        1770909319168191710251193, -270909308734255260786977,
    ],
    "13-+1": [
        1605574085567989088144804, 1748601805594915468102317, -27830516357280069778355,
        1726982932508772494334693, -62336330111875942441401,
    ],
    "13+-0": [
        1502342345198116843454515, 1706520761429237043813111, 16772026061955784490002,
        1697400545006521042882121, 15898091159153338704826,
    ],
    "13+-1": [
        1861868338221890837147233, 1588846640167646705780215, 95381324753040695527146,
        1648548431110391984216861, -148548426053667356044050,
    ],
    "22-+0": [
        3556846198573109363648276, 3096947751236637125461596, 770695949417622262481643,
        2680265452076140320603835, 0,
    ],
    "22-+1": [
        2874043061354907709172748, 3500885613840494495317370, 691404522692058153631172,
        3293509225384947354232645, 0,
    ],
    "22+-0": [
        3096947751236637125461596, 3556846198573109363648276, 770695949417622262481643,
        3140163899412612558790514, 0,
    ],
    "22+-1": [
        3500885613840494495317370, 2874043061354907709172748, 691404522692058153631172,
        2666666672899360568088024, 0,
    ],
    "23-+0": [
        1130898402195770288312702, 992149389339272949511653, 128466345537888385572718,
        1056725694232363682218132, -131447430621676338147394,
    ],
    "23-+1": [
        968208119985626496462665, 1065281521089242402989941, 83687370438179058586173,
        1035389922899156940086606, 12210009589637568946949,
    ],
    "23+-0": [
        869119407645049457036535, 1035565857768665377700561, 72833656009014516038781,
        1047421139546189622188958, 27804954088690052246137,
    ],
    "23+-1": [
        1184279477885462852838359, 950195792533787519000454, 80087534994108419958332,
        985053075264603738045673, -64418141214841839419618,
    ],
}


def dual(d, seed):
    """Real symmetric blocks on 00, pairs 0j and j0, and the remaining sector."""
    a, b, c, e, f = (Q(x, 10**25) for x in seed)
    B = [[Q() for _ in range(d*d)] for _ in range(d*d)]
    B[0][0] = a + (d - 1) * (e - b) + f
    for j in range(1, d):
        B[j][j], B[j*d][j*d] = a, b
        B[j*d][j] = B[j][j*d] = c
        for i in range(1, d):
            B[i*d + j][i*d + j] += e
            B[i*d + j][j*d + i] += f
    return B


def inverse(S):
    """Gauss-Jordan inversion of a positive definite rational matrix."""
    n = len(S)
    M = [row[:] + [Q(i == j) for j in range(n)] for i, row in enumerate(S)]
    for i in range(n):
        p = M[i][i]
        check(p > 0, "nonpositive pivot in inverse")
        M[i] = [x / p for x in M[i]]
        for j in range(n):
            if j != i and M[j][i]:
                M[j] = [x - M[j][i] * y for x, y in zip(M[j], M[i])]
    return [row[n:] for row in M]


def primal(d, k, R, B):
    """Round 10^-10 times the inverse slack, then impose the trace constraints."""
    t = d**k
    W = inverse(slack(B, R, t))
    X = [[Q(round(x * 10**7), 10**17) for x in row] for row in W]
    T = trace_output(X, d, t)
    G = [[sum(T[i*d + a][i*d + b] for i in range(d)) / d
          for b in range(d)] for a in range(d)]
    adjust = (1 - sum(G[a][a] for a in range(d))) / d
    for a in range(d):
        G[a][a] += adjust
    for i, j in product(range(d*d), repeat=2):
        delta = ((i // d == j // d) * G[i % d][j % d] - T[i][j]) / t
        for o in range(t):
            X[i*t + o][j*t + o] += delta
    return X


# Endpoints in billionths, in the order forward, adjoint, best.
INTERVALS = {
    "13-+": ((505707660, 505707664), (499720359, 499720363), (505707660, 505707664)),
    "13+-": ((491304149, 491304153), (501041674, 501041678), (501041674, 501041678)),
    "22-+": ((623711163, 623711166), (616755227, 616755229), (623711163, 623711166)),
    "22+-": ((623711163, 623711166), (616755227, 616755229), (623711163, 623711166)),
    "23-+": ((311290227, 311290237), (305119789, 305119798), (311290227, 311290237)),
    "23+-": ((299176655, 299176665), (308996740, 308996749), (308996740, 308996749)),
}

GAPS = {
    1: (Q(83987698310488352833571, 18000000000000000000000000), Q("0.00466598")),
    2: (Q(1444891885856529040864519, 630000000000000000000000000), Q("0.00229347")),
}


def interval(bounds, expected):
    lo, hi = bounds
    a, b = (lo * 10**9) // 1, -((-hi * 10**9) // 1)
    check((a, b) == expected, "outward rounding disagrees with the table")
    return f"[0.{a:09d}, 0.{b:09d}]"


def main():
    for k, d, zero in [(1, 3, Q(5, 12)), (2, 2, Q(8, 15)), (2, 3, Q(11, 45))]:
        results = {}
        for signs in ("-+", "+-"):
            key = f"{k}{d}{signs}"
            R = objective(d, k, signs, None)
            shifted = [[(i == j) * zero - x for j, x in enumerate(row)]
                       for i, row in enumerate(R)]
            positive(shifted, nullity=1)
            print(f"D={d} k={k} {signs}  zero-query {zero} (multiplicity 1)")

            pairs = []
            for direction in (0, 1):
                R = objective(d, k, signs, direction)
                B = dual(d, SEEDS[key + str(direction)])
                X = primal(d, k, R, B)
                pairs.append(verify(d, k, R, X, B))

            best = tuple(map(max, zip(*pairs)))
            check(best[0] > zero, "no certified advantage over bypass")
            results[signs] = best
            for label, bounds, expected in zip(
                ("forward", "adjoint", "best"), pairs + [best], INTERVALS[key]
            ):
                print(f"  {label:7s} {interval(bounds, expected)}")

        if d == 3:
            gap = results["-+"][0] - results["+-"][1]
            exact, threshold = GAPS[k]
            check(gap == exact and gap > threshold, "wrong qutrit gap")
            print(f"Certified lower bound on the qutrit gap for k={k} is {gap}")


if __name__ == "__main__":
    main()
