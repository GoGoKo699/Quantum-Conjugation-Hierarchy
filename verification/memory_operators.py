"""Finite checks of localization, squeezing and the coherent-state volume bound."""

from math import comb, log, sqrt

import numpy as np
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=1e-9, atol=1e-9)


def radial_basis(x, weights, charge):
    # On U(2), v_0 = sqrt(x) exp(i phi) and x is uniform. Orthogonalize
    # x^(charge/2+j) in order, leaving the common angular factor implicit.
    powers = charge/2 + np.arange(5)
    values = x[:, None]**powers
    slopes = values*powers/x[:, None]
    q, r = np.linalg.qr(np.sqrt(weights[:, None])*values)
    basis = q.T/np.sqrt(weights)
    derivative = np.linalg.solve(r.T, slopes.T)
    levels = charge+2*np.arange(5)
    spectrum = levels*(levels+2)-charge**2
    radial = 4*x*(1-x)
    angular = (1-x)/x
    energy = ((derivative*(weights*radial)) @ derivative.T
              + (basis*(weights*charge**2*angular)) @ basis.T)
    close(energy, np.diag(spectrum))
    return basis, derivative, spectrum


def projected_target(x, m, n, rng):
    """Project the target and its mixed replacement onto one fixed line."""
    # The line superposes pairs with equal transverse occupation j.
    k = m+n
    coeff = rng.uniform(0.25, 1.5, min(m, n)+1)
    coeff[1::2] *= -1
    coeff /= np.linalg.norm(coeff)
    z = Polynomial([0, 1])
    target = Polynomial([0])
    mixed = np.zeros_like(x)
    for j, weight in enumerate(coeff):
        term = weight*sqrt(comb(m, j)*comb(n, j))*z**(k//2-j)*(1-z)**j
        target += term
        # In a block of m, summing single replacements multiplies its
        # amplitude by (j-m(1-x))/sqrt(x(1-x)), up to a phase.
        mixed -= 4*term(x)*(j-m*(1-x))*(j-n*(1-x))/(k*x*(1-x))
    value, slope = target(x), target.deriv()(x)
    radial = -4*((1-2*x)*slope+x*(1-x)*target.deriv(2)(x))
    angular = (m-n)**2*(1-x)/x*value
    close((radial+angular)/k, 2*value+mixed)  # (8)
    return value, slope, mixed


def localized_energy():
    rng = np.random.default_rng(29122617)
    nodes, weights = leggauss(48)
    x, weights = (nodes+1)/2, weights/2
    radial, angular = 4*x*(1-x), (1-x)/x
    bases = {ell: radial_basis(x, weights, ell) for ell in (0, 1, 3)}
    cases = controls = 0
    for k in range(2, 13, 2):
        for m in range(k+1):
            n = k-m
            for ell, (basis, derivative, spectrum) in bases.items():
                t, dt, mixed = projected_target(x, m, n, rng)
                chi, dchi = (x*t)**2, 2*x*t*(t+x*dt)
                # Maximize the localized score in this invariant subspace.
                score = (basis*(weights*(chi*t)**2)) @ basis.T
                eig, vec = np.linalg.eigh(score)
                lam, v = eig[-1], vec[:, -1]
                assert lam > 1e-11
                energy = (v*v) @ spectrum / k
                f, df = v @ basis, v @ derivative
                u, du = t*f, dt*f+t*df
                y, dy = chi*u, dchi*u+chi*du
                close(weights @ (y*y), lam)

                # The target bra shifts the angular frequency from ell to g.
                g = ell+n-m
                modulus = weights @ (radial*dy**2)/(k*lam)
                phase = weights @ (g*g*angular*y*y)/(k*lam)
                comm = weights @ (2*g*(1-x)*y*dy)/(k*lam)
                close(comm, g/k)  # (12)
                assert comm**2 <= modulus*phase + 1e-9

                # Evaluate (10) after division by the maximizing score.
                w, dw = chi*y, dchi*y+chi*dy
                cross = radial*dt*dw - (m-n)*g*angular*t*w
                cutoff = weights @ (radial*u**2*dchi**2)/k
                without_pair = energy + (cutoff+2*(weights @ (f*cross))/k)/lam
                lhs = modulus+phase+2
                close(lhs, without_pair - weights @ (f*mixed*w)/lam)
                if m*n:
                    assert abs(lhs-without_pair) > 1e-6, (m, n, ell)
                    controls += 1
                cases += 1
    print(f"Localized U(2) energies: {cases}, missing mixed terms detected: {controls}")


def positive_blocks():
    rng = np.random.default_rng(169)

    def positive(size):
        z = rng.normal(size=(size, size)) + 1j*rng.normal(size=(size, size))
        return z @ z.conj().T

    def norm(matrix, p):
        return np.linalg.norm(np.linalg.eigvalsh(matrix), ord=p)

    cases = 0
    for _ in range(8):
        left = [positive(3) for _ in range(4)]
        right = [positive(2) for _ in left]
        for p in (1.05, 1.5, 2, 4):
            for common in (False, True):
                blocks = [right[0]]*len(left) if common else right
                lhs = norm(sum(np.kron(a, b) for a, b in zip(left, blocks)), p)
                rhs = norm(sum(a*norm(b, p) for a, b in zip(left, blocks)), p)
                if common:
                    close(lhs, rhs)  # A common second factor gives equality.
                else:
                    assert lhs < rhs
                cases += 1
    print(f"Positive block inequalities and equality cases: {cases}")


def occupations(a, s):
    delta = (2*a-1)*s
    w = np.sqrt(1+2*s+delta**2)
    return 2*a*s/(1+w-delta), 2*(1-a)*s/(1+w+delta)


def squeezing():
    cases = 0
    for a in (0, 0.001, 0.2, 0.5, 0.8, 0.999, 1):
        b = 1-a
        for margin in (0.0001, 0.01, 0.5, 5):
            c = 2*sqrt(max(a, b))+margin
            x, y = sqrt(c*c/4-a), sqrt(c*c/4-b)
            t = (x+y)**-2
            u, v = occupations(a, t)
            close(1/t+(a-b)**2*t, c*c-2)
            close([u, v], [(c/2-x)/(x+y), (c/2-y)/(x+y)])
            close([u*(1+v), v*(1+u)], [a*t, b*t])
            theta = np.arctanh(2*sqrt(a*b)*t/(1+t))/2
            ch, sh = np.cosh(theta), np.sinh(theta)
            direct = sh**2+(ch*sqrt(a)-sh*sqrt(b))**2*t
            conjugate = sh**2+(ch*sqrt(b)-sh*sqrt(a))**2*t
            close([direct, conjugate], [u, v])  # (4)
            cases += 1
    print(f"Query scale and squeezed occupations: {cases}")


def gaussian_bound():
    # Compute the entropy and slope by (19), removing log endpoint
    # singularities analytically for the two pure fractions.
    nodes, weights = leggauss(96)
    x, weights = (nodes+1)/2, weights/2
    cases = 0
    for a in (0, 0.2, 0.5, 0.8, 1):
        for s0 in (0.25, 1, 4):
            linear = s0*(a*(1-x)+(1-a)*x)
            kernel = x*(1-x)+linear
            lam = 1/(weights @ (linear/kernel))
            assert 1 < lam <= 1+1/s0
            if a in (0, 1):
                entropy = 1+weights @ np.log(x+s0)
            else:
                entropy = 2+weights @ np.log(kernel)
            close(entropy, sum((1+u)*log(1+u)-u*log(u)
                               for u in occupations(a, s0) if u > 0))

            s = s0*np.logspace(-2, 2, 17)
            for p in (1.001, 1.15, 2):
                eps = (1-1/p)/lam
                r = 1/(1-eps)
                # Use the thermal spectrum to evaluate log(||Tf_s||_p/||f_s||_r).
                output = -sum(np.log((1+u)**p-u**p) for u in occupations(a, s))/p
                source = ((1-r)*np.log(s)-log(r))/r
                bound = 1+log(s0)-lam*entropy+2*lam*(1-log(p)/(p-1))
                assert np.all((output-source)/eps <= bound+1e-9), (a, s0, p)
                cases += len(s)
    print(f"Gaussian tests of the volume bound (20): {cases}")


if __name__ == "__main__":
    localized_energy()
    positive_blocks()
    squeezing()
    gaussian_bound()
