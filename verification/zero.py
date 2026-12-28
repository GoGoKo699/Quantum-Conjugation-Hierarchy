"""Exact two-letter return moments, sector eigenvalues and crossover bounds."""

from fractions import Fraction
from functools import cache
from math import comb, factorial


def beta(a, b):
    return Fraction(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))


def moment(d, k):
    # h!/(d-1)_h is the inverse sector dimension.
    return (d - 1) * sum(
        comb(k, h) ** 2 * beta(2 * k - 2 * h + 1, 2 * h + d - 1) / comb(d + h - 2, h)
        for h in range(k + 1)
    )


@cache
def partial_row(n, k):
    return comb(n, k) + (partial_row(n, k - 1) if k else 0)


def check_spectrum():
    cases = 0
    for d in (2, 3, 4, 5, 8, 17, 64, 101):
        mu = [moment(d, k) for k in range(27)]
        if mu[0] != 1 or mu[1] != Fraction(d + 2, d * (d + 1)):
            raise AssertionError(("first moments", d))
        for k in range(1, 27):
            n = 2 * k + d - 1
            closed = Fraction(partial_row(n, k), comb(n, k) * comb(d + k - 1, k))
            if mu[k] != closed:
                raise AssertionError(("beta vs binomial", d, k, mu[k], closed))
            if d == 2 and mu[k] != Fraction(4 ** k, (2 * k + 1) * comb(2 * k, k)):
                raise AssertionError(("qubit formula", k))

            # Expand E[S^(k-h) (1-S)^h] for each orthogonal-particle count.
            values = []
            trace = 0
            for h in range(k + 1):
                dim = comb(d + h - 2, h)
                mean = sum((-1) ** i * comb(h, i) * mu[k - h + i] for i in range(h + 1))
                values.append(Fraction(comb(k, h), dim) * mean)
                trace += dim * values[-1]
            if (trace != 1 or values[0] != mu[k]
                    or not all(a > b > 0 for a, b in zip(values, values[1:]))):
                raise AssertionError(("sector spectrum", d, k, values, trace))
            cases += 1
    if cases != 208:
        raise AssertionError(cases)
    print(f"Beta vs binomial, unit trace and strictly decreasing spectra: {cases}")


def check_binomial():
    central = [comb(2 * h, h) for h in range(200)]
    cases = 0
    for d in range(2, 84):
        shifted = [comb(2 * h + d - 2, h) for h in range(200)]
        for k in range(200):
            n = 2 * k + d - 1
            convolution = sum(central[k - h] * shifted[h] for h in range(k + 1))
            if convolution != partial_row(n, k):
                raise AssertionError(("Pascal identity", d, k))
            # 0 <= 1 - d_k F/(1+k/d) <= 2k/d^2, with denominators cleared.
            scale = (d + k) * comb(n, k)
            if not 0 <= (scale - d * convolution) * d ** 2 <= 2 * k * scale:
                raise AssertionError(("relative error", d, k))
            cases += 1
    if cases != 16400:
        raise AssertionError(cases)
    print(f"Binomial convolution and relative error bound: {cases}")


def crossover_limit():
    """Enclose the integral of exp(-x^2-x) on the positive real axis."""
    # On [0,5], integrate the even and odd Taylor bounds term by term.
    total = 0
    for n in range(114):
        integral = sum(Fraction(comb(n, h) * 5 ** (n + h + 1), n + h + 1)
                       for h in range(n + 1))
        total += (-1) ** n * integral / factorial(n)
        if n == 112:
            upper = total
    # Beyond 5, x^2+x >= 30+11(x-5) and exp(-30) < 2^(-30).
    return total, upper + Fraction(1, 11 * 2 ** 30)


def scaled_return(d):
    """Enclose d_k F/sqrt(k) for k=d^2 by directed integer rounding."""
    k = d * d
    scale = 10 ** 32
    term = total = scale
    for s in range(k):
        term = term * (k - s) // (k + d + s)
        if term == 0:
            break
        total += term
    # Each ratio is below one. The s-th rounded term errs by at most s
    # units, also when every remaining rounded term is zero.
    return Fraction(total, scale * d), Fraction(total + k * (k + 1) // 2, scale * d)


def check_crossover():
    lower, upper = crossover_limit()
    if not Fraction(5456413, 10 ** 7) < lower < upper < Fraction(5456414, 10 ** 7):
        raise AssertionError("crossover integral")
    previous = 1
    sizes = (8, 16, 32, 64, 128, 256, 512, 1024)
    for d in sizes:
        lo, hi = scaled_return(d)
        if not upper < lo < hi < previous:
            raise AssertionError(("crossover ordering", d, lo, hi))
        previous = lo
    if hi - lower >= Fraction(3, 1000):
        raise AssertionError("crossover error")
    print(f"Crossover enclosures: {len(sizes)}, final error below 0.003 at D={d}")


if __name__ == "__main__":
    check_spectrum()
    check_binomial()
    check_crossover()
