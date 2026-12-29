"""Rational enclosures for the mixed-output memory rates and their crossing."""

from fractions import Fraction as F
from math import isqrt


def sqrt_bounds(x):
    scale = 1 << 72
    i = isqrt(x.numerator * scale**2 // x.denominator)
    lo, hi = F(i, scale), F(i+1, scale)
    assert lo*lo <= x < hi*hi
    return (lo, lo) if lo*lo == x else (lo, hi)


def ln_bounds(x):
    # ln x = 2 atanh(z). After 20 terms, bound the tail geometrically.
    x = F(x)
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    term, total = z, F(0)
    for j in range(1, 40, 2):
        total += 2*term/j
        term *= z*z
    return total, total + 2*term/(41*(1-z*z))


LN2_LO, LN2_HI = ln_bounds(2)


def bits(x):
    x = F(x)
    assert x > 0
    exponent = 0
    while x < 1:
        x *= 2
        exponent -= 1
    while x >= 2:
        x /= 2
        exponent += 1
    lo, hi = ln_bounds(x)
    return exponent + lo/LN2_HI, exponent + hi/LN2_LO


def entropy(x):
    if x == 0:
        return F(0), F(0)
    lo, hi = bits(1+x)
    left, right = bits(x)
    return (1+x)*lo - x*right, (1+x)*hi - x*left


def rate(c, a):
    """Enclose the rate in bits using the two loads 4a/C² and 4(1-a)/C²."""
    c, a = F(c), F(a)
    x, y = (sqrt_bounds(1-4*f/c**2) for f in (a, 1-a))

    def endpoint(i):
        # Each occupation decreases in both roots. Entropy increases.
        return sum(entropy((1-root[i])/(x[i]+y[i]))[1-i] for root in (x, y))

    lo, hi = endpoint(1), endpoint(0)
    assert 0 < lo <= hi
    return lo, hi


def crossing():
    # Two strict scalar inequalities used in the analytic uniqueness proof.
    assert 5**5 < 2**12
    assert 2*LN2_LO + ln_bounds(F(3, 2))[0] > F(5, 3)
    left, right = "2.0945016355", "2.0945016356"
    assert rate(left, "1/2")[1] < rate(left, 1)[0]
    assert rate(right, 1)[1] < rate(right, "1/2")[0]
    print(f"Balanced minus pure changes sign from negative to positive in ({left}, {right})")


def splits():
    # Intervals in units of 10^(-7) qubits per dimension.
    for a, lower in (("1", 14_282_297), ("9/10", 14_461_518), ("1/2", 14_343_373)):
        lo, hi = rate("2.10", a)
        assert lower < 10**7*lo <= 10**7*hi < lower+1
        if a == "9/10":
            assert lo > F("1.44")
        else:
            assert hi < F("1.44")
    print("At C=2.10, pure and balanced rates are below 1.44 and the 90/10 rate is above")

    assert rate("2.01", "1/2")[1] < F("1.7") < rate("2.01", 1)[0]
    assert rate("2.50", 1)[1] < 1 < rate("2.50", "1/2")[0]
    print("Opposite memory orderings at C=2.01 and C=2.50")

    for a, rounded in ((1, "2.386905"), ("1/2", "2.513392")):
        c, radius = F(rounded), F(1, 2_000_000)
        assert rate(c-radius, a)[0] > 1 > rate(c+radius, a)[1]
    print("One qubit per dimension, rounded query coefficients: 2.386905 and 2.513392")


if __name__ == "__main__":
    crossing()
    splits()
