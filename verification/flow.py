"""Numerical checks of transport, rate integrals and tilted mass balance."""

from itertools import product
from math import asin, asinh, atan2, cos, cosh, erfc, exp, log, sin, sqrt, tanh

import numpy as np


NODES, WEIGHTS = np.polynomial.legendre.leggauss(16)


def integrate(f, left, right):
    mid = (left+right)/2
    scale = (right-left)/2
    return scale * sum(w*f(mid+scale*x) for x, w in zip(NODES, WEIGHTS))


def tilted():
    """Split all quadrature intervals at support boundaries and at the corner."""
    count = 0
    for L, a, x, step in product((5, 12), (0, .01, .6, 4),
                                 (0, .005, .5, .666, .999), (.005, .3, .5)):
        b = (1-1/L)**4*tanh(a)
        k = 2*L+2

        def mass(left, right):
            if left >= L:
                return mass(2*L-right, 2*L-left)
            if right > L:
                return mass(left, L) + mass(L, right)
            return (max(0, right)**5-max(0, left)**5)/5

        # Work in units exp(-2ah+2bx) at each site. This avoids discarding
        # tiny masses when a large tilt suppresses a whole end of the packet.
        values = [mass(h-x, h+1-x) for h in range(k+1)]
        for parity in (0, 1):
            for h in range(parity, k, 2):
                z = h+1-x
                cuts = [0] + [z-t for t in (2*L, L, 0) if 0 < z-t < step] + [step]

                def flux(u):
                    return exp(2*b*u)*max(0, min(z-u, 2*L-z+u))**4 / cosh(a)

                f = sum(integrate(flux, l, r) for l, r in zip(cuts, cuts[1:]))
                p, q = values[h:h+2]
                assert 0 <= exp(-a)*f <= p*(1+1e-10)
                pp, qq = max(0, p-exp(-a)*f), q+exp(a)*f
                values[h:h+2] = pp, qq
                before = atan2(exp(-a)*sqrt(q), sqrt(p))
                after = atan2(exp(-a)*sqrt(qq), sqrt(pp))
                bound = step*(L/(L-2))**4 * exp(2*b*step)/(2*(1-step)*cosh(a))
                assert -1e-12 <= after-before <= bound+1e-12

        for h, value in enumerate(values):
            target = exp(2*b*step)*mass(h-x-step, h+1-x-step)
            assert value >= target*(1-1e-8)
            if not a:
                assert abs(value-target) <= 1e-10*max(1, target)
        count += 1
    print(f"Tilted steps with both edge matchings, angle and final mass checks: {count}")


def packets():
    """Reconstruct each translated packet from all incident coin amplitudes."""
    steps = checks = 0
    for L, s, gaussian in [(24, .4, True), (35, .72, True), (42, .24, False), (61, .055, False)]:
        N, M = 3*L, 52

        def mass(a, b):
            a, b = max(0, a), min(2*L, b)
            if a >= b:
                return 0.
            if a >= L:
                return mass(2*L-b, 2*L-a)
            if b > L:
                return mass(a, L) + mass(L, b)
            if gaussian:
                scale = sqrt(M/(2*L))
                return (erfc(scale*(L-b)) - erfc(scale*(L-a)))/2
            if b <= L/2:
                return ((b/L)**7-(a/L)**7)/7
            if a < L/2:
                return mass(a, L/2) + mass(L/2, b)
            return ((b-a)/L + (1-b/L)**3 - (1-a/L)**3)/16

        for x in (0., .076, 1.777, L/2+.22, N+1-2*L-s):
            b = (1-s)/2
            left = np.array([mass(i-x, i+b-x) for i in range(N+1)])
            right = np.array([mass(i+b-x, i+1-x) for i in range(N+1)])
            for i in range(N):
                p, q = right[i], left[i+1]
                r = mass(i+b-x, i+1-x-s)
                t = mass(i+1-x-s, i+1+b-x)
                if p+q < 1e-80:
                    continue
                y = (sqrt(p*t)-sqrt(q*r))/(p+q)
                assert -1e-5 < y <= s*(1+4*M/L**2)+1e-6
                angle = asin(min(1., max(0., y)))
                u, v = sqrt(p), sqrt(q)
                right[i] = (u*cos(angle)-v*sin(angle))**2
                left[i+1] = (u*sin(angle)+v*cos(angle))**2
                checks += 1
            expected = [mass(i-x-s, i+1-x-s) for i in range(N+1)]
            assert np.linalg.norm(left+right-expected) < 2e-11 * mass(0, 2*L)
            steps += 1
    print(f"Gaussian and sixth-power packet translations: {steps}, active edges: {checks}")


def rates():
    # Substitute x=z^8 before quadrature to soften both endpoint singularities.
    def integral(f):
        return sum(integrate(lambda z: 8*z**7*f(z**8), j/16, (j+1)/16)
                   for j in range(16))

    for c in (.07, .28, .55, .9, 1, 1.5, 1.95, 1.99):
        b, r = 1/c-c/4, c*c/4
        I = integral(lambda x: asinh(b/sqrt(x)))
        t = integral(lambda x: 1/sqrt(x+b*b))
        assert abs(t-c) < 2e-11 and abs(2*(c*b-I)-(1+log(r)-r)) < 2e-11
    for x in (.02, .2, 1, 4, 30):
        cost = integral(lambda z: x*(1+2*x*z)/sqrt(x*z*(1+x*z)))
        assert abs(cost-2*sqrt(x*(x+1))) < 2e-11
    print("Independent quadrature: 8 optimal tilts and 5 radial costs")


if __name__ == "__main__":
    tilted()
    packets()
    rates()
