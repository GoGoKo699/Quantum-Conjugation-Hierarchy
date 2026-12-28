"""Check transfer amplitudes in the full ordered basis with Gaussian integers."""

from fractions import Fraction
from itertools import product


def mul(z, w):
    a, b = z
    c, d = w
    return a*c - b*d, a*d + b*c


def conj(z):
    return z[0], -z[1]


def norm(z):
    return z[0]**2 + z[1]**2


# N = 9U is a scaled reflection times diag(1, i, 1).
N = (((7, 0), (0, -4), (-4, 0)),
     ((-4, 0), (0, 1), (-8, 0)),
     ((-4, 0), (0, -8), (1, 0)))
V = ((1, 0), (1, 1), (2, 0))
W = ((-5, 4), (-19, -1), (-10, 8))  # conjugate(N) V


def amplitudes(vector, length):
    """Product amplitude and insertion amplitudes with a free label.

    In a tuple of length m the latter sums over all m slots where the
    label could have been inserted into a product of length m-1.
    """
    for word in product(range(3), repeat=length):
        value = (1, 0)
        for letter in word:
            value = mul(value, vector[letter])
        inserts = [[0, 0] for _ in range(3)]
        for slot, label in enumerate(word):
            coeff = (1, 0)
            for i, letter in enumerate(word):
                if i != slot:
                    coeff = mul(coeff, vector[letter])
            inserts[label][0] += coeff[0]
            inserts[label][1] += coeff[1]
        yield value, inserts


def overlap(n, h):
    """Compare the two embedded product vectors with U adjoint on the label."""
    left = right = real = imag = 0
    for (v, a), (w, b) in product(amplitudes(V, n), amplitudes(W, h + 1)):
        # The two branches insert respectively on source and target.
        x = [mul(z, w) for z in a]
        y = [mul(v, z) for z in b]
        left += sum(map(norm, x))
        right += sum(map(norm, y))
        for i, j in product(range(3), repeat=2):
            re, im = mul(conj(mul(N[j][i], x[i])), y[j])
            real += re
            imag += im
    if left != n * (n + 2) * 7**(n - 1) * 567**(h + 1):
        raise AssertionError(("source embedding norm", n, h))
    if right != (h + 1) * (h + 3) * 7**n * 567**h:
        raise AssertionError(("target embedding norm", n, h))
    return Fraction(real**2 + imag**2, 81 * left * right)


def main():
    for i, j in product(range(3), repeat=2):
        terms = [mul(conj(row[i]), row[j]) for row in N]
        if tuple(map(sum, zip(*terms))) != (81 * (i == j), 0):
            raise AssertionError("nonunitary query")
    for row, target in zip(N, W):
        terms = [mul(conj(z), v) for z, v in zip(row, V)]
        if tuple(map(sum, zip(*terms))) != target:
            raise AssertionError("incorrect target")

    stages = 0
    for t in range(1, 6):
        for h in range(t):
            n = t - h
            value = overlap(n, h)
            if value != Fraction(n * (h + 1), (n + 2) * (h + 3)):
                raise AssertionError(("transfer overlap", n, h, value))
            stages += 1
    print(f"Ordered qutrit transfer amplitudes: {stages} stages")


if __name__ == "__main__":
    main()
