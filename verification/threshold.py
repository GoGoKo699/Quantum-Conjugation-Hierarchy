"""Exact checks of the paired construction and the center of the critical profile."""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial


def weights(d, n, b):
    """Jacobi expansion at dimension d, smaller count n and excess b."""
    a = d - 2
    return [F((2*p+a+b+1) * comb(p+a+b, a) * comb(n, p)
              * factorial(n+b) * factorial(a+p), factorial(n+b+a+p+1))
            for p in range(n+1)]


def jacobi():
    # Check the full polynomial expansion at small degree, then the moments
    # even at large degree and for unequal counts of either orientation.
    cases = list(product((3, 4, 8, 23, 100), range(10), (0, 1, 3, 8)))
    cases.extend([(3, 80, 0), (4, 100, 5), (99, 72, 10), (511, 220, 0), (900, 100, 14)])
    polys = 0
    for d, n, b in cases:
        a = d - 2
        w = weights(d, n, b)
        assert min(w) > 0 and sum(w) == 1
        if n < 10:
            # Expand P_p^(a,b)(2s-1)/P_p^(a,b)(1) in powers of s.
            poly = [F(0)] * (n+1)
            for p, c in enumerate(w):
                for j in range(p+1):
                    pref = c * comb(p+a, j) * comb(p+b, p-j) / comb(p+a, p)
                    for u in range(p-j+1):
                        poly[j+u] += pref * comb(p-j, u) * (-1)**(p-j-u)
            assert poly == [0]*n + [1]
            polys += 1
        for diff, r in ((b, n), (-b, n+b)):
            start = max(0, -diff)
            data = [p * (p+d-1+diff) for p in range(start, start+n+1)]
            mu = r * (d-1)
            assert sum(q*x for q, x in zip(w, data)) == mu
            assert sum(q*(x-mu)**2 for q, x in zip(w, data)) == r*(r+diff)*(d-1)
    print(f"Jacobi distributions in both orientations: {len(cases)}, polynomial identities: {polys}")


def radial():
    # An independent tridiagonal calculation on k pairs, h of them outside x.
    # X = k(k+d-1)I - J*J where J annihilates one direct and one dual site.
    # A diagonal similarity makes one off-diagonal 1 without changing the
    # first diagonal entry of any spectral projector.
    cases = 0
    for d, k in product((3, 4, 8, 19, 79, 300), (1, 2, 3, 4, 7, 13, 21, 40)):
        grid = [h*(d+h-1) for h in range(k+1)]
        diag = [grid[k] - (k-h)**2 - h*(d+h-2) for h in range(k+1)]
        off = [(k-h)**2 * (h+1) * (h+d-1) for h in range(k)]

        def apply(v, x):
            return [(diag[h]-x)*v[h] + (0 if h == k else off[h]*v[h+1])
                    + (0 if h == 0 else v[h-1]) for h in range(k+1)]

        w = []
        for p in grid:
            v, den = [1] + [0]*k, 1
            for x in grid:
                if x != p:
                    v = apply(v, x)
                    den *= p-x
            assert apply(v, p) == [0]*(k+1)
            w.append(F(v[0], den))
        assert w == weights(d, k, 0)
        assert 1 - w[-1] <= F(k*k, d+2*k-2)
        cases += 1
    print(f"Radial projector distributions and top-level tail: {cases}")


def reflection():
    # Absorb sqrt(K) into the second basis vector, K=(h+1)(d+h-1).
    # The physical input (1, B sqrt(K)) and both output masses are then
    # exact rationals after squaring. The initial total mass need not be one.
    count = 0
    for d in (2, 3, 5, 13, 40, 97, 241, 499, 4001):
        for h in (0, 1, 2, 10, d, 3*d, 100*d):
            K = (h+1) * (d+h-1)
            c = F(d-2, d+2*h)
            s = F(2, d+2*h)
            assert c*c + K*s*s == 1
            cap = c / (K*s)
            for B in (0, cap/2, cap, cap+1, F(1, 10), F(11, 4)):
                active = min(B, cap)
                delta = 1 - (c-K*s*active)**2
                assert 0 < delta <= 1 and (delta == 1) == (B >= cap)
                for frac in (F(0), F(1, 100), F(3, 5), F(1)):
                    # Engage sqrt(frac) of (1,active), bypass the remaining
                    # masses and apply I - 2zz* followed by a known sign.
                    inner = F((h+1)*(1+(d+h-1)*active), d+2*h)
                    u, v = 1-2*inner, 2*inner/(h+1)-active
                    assert u >= 0 and v >= 0
                    assert 1-frac + frac*u*u == 1-frac*delta
                    assert K*(B*B-frac*active**2+frac*v*v) == K*B*B+frac*delta
                    count += 1
    print(f"Controlled reflection with idle shares: {count} exact transfers")


def center():
    """Bound the analytic one-rotation construction at a=3/5 from below."""
    a = F(3, 5)

    def sine(x):
        return sum((-1)**i * x**(2*i+1) / factorial(2*i+1) for i in range(12))

    def atan(x, n):
        return sum((-1)**i * x**(2*i+1) / (2*i+1) for i in range(n+1))

    # Alternating series ending with a negative term give lower bounds.
    # The integral of exp(-x^2/2) from 0 to a needs an upper bound instead.
    density = sum((-a*a/2)**i / factorial(i) for i in range(12))
    integral = sum(a * (-a*a/2)**i / (factorial(i)*(2*i+1)) for i in range(13))
    pi_upper = 16*atan(F(1, 5), 16) - 4*atan(F(1, 239), 7)
    assert sine(a) > 0 and sine(2*a) > 0 and density > 0
    extra = (sine(2*a) + a * sine(a)**2)*density - integral
    cut = F(6485748, 10_000_000)
    assert extra > 0 and extra**2 > (cut-F(1, 2))**2 * 2*pi_upper
    print("Machin formula and alternating series: G(0) > 0.6485748")


if __name__ == "__main__":
    jacobi()
    radial()
    reflection()
    center()
