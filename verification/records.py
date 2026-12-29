"""Check the classical-record proof using finite normalized laws and spectra."""

from math import comb, exp, pi

import numpy as np


def jacobi(d, size):
    a = d-2
    z = 2*np.arange(size+1, dtype=float) + a
    b = (1-a*a/(z[:-1]*(z[:-1]+2)))/2
    edge = (1-(a/z)**2)/(4*np.sqrt(1-1/z**2))
    return b, edge  # Includes the edge to the first omitted coordinate.


def nodes(d, size):
    b, edge = jacobi(d, size)
    upper = np.diag(edge[1:-1], 1)
    s = np.linalg.eigvalsh(np.diag(b)+upper+upper.T)
    assert 0 < s[0] < s[-1] < 1
    assert s[-1] <= max(b+edge[:-1]+edge[1:])+1e-13
    # The first coordinate of a normalized eigenvector can be tiny.
    # Compute its square by normalizing the polynomial recurrence instead.
    prev, cur = np.zeros(size), np.ones(size)
    norm = cur**2
    for j in range(size-1):
        prev, cur = cur, ((s-b[j])*cur-edge[j]*prev)/edge[j+1]
        norm += cur**2
    return s, 1/norm


def cap_tests():
    # Two quadratures of different orders must agree on the polynomial
    # integral, even though the larger rule can put nodes inside the cap.
    count = 0
    for d in (5, 16, 35):
        for q in (5, 12, 27, 40):
            for degree in (2, 6):
                size = (q+2*degree+2)//2
                x, weights = nodes(d, size)
                y, fine = nodes(d, 2*size)
                limit = x[-1]
                assert y[-1] > limit
                for s, mass in ((x, weights), (y, fine)):
                    # Posterior from q successful projections onto one ray.
                    posterior = mass*s**q*comb(q+d-1, q)
                    assert abs(sum(posterior)-1) < 1e-11
                    coeff = [0]*degree + [1]
                    p = np.polynomial.chebyshev.chebval(2*s/limit-1, coeff)
                    value = posterior @ (p*p)
                    if s is x:
                        bound = value
                        assert bound <= 1+1e-12
                    else:
                        assert abs(value-bound) < 1e-10
                        assert posterior[-1]*p[-1]**2 <= bound+1e-10
                count += 1
    print("Chebyshev cap tests:", count)


def posterior_tests():
    rng = np.random.default_rng(107)
    cases = 0
    for d in (2, 3, 4):
        for width in (0.04, 0.4, 1.0):
            rays = width*(rng.normal(size=(11, d))+1j*rng.normal(size=(11, d)))
            rays[:, 0] += 1
            rays /= np.linalg.norm(rays, axis=1)[:, None]
            prob = rng.dirichlet(np.ones(len(rays)))
            gram = rays @ rays.conj().T
            for m, n in ((3, 0), (1, 2), (2, 1), (0, 3), (1, 1)):
                target = np.stack([product_ray(v, m, n) for v in rays])
                h = (target.T*prob) @ target.conj()
                purity = prob @ (abs(gram)**(2*(m+n))) @ prob
                assert abs(np.trace(h @ h)-purity) < 1e-12
                assert np.linalg.eigvalsh(h)[-1]**2 <= purity+1e-12
                cases += 1

            # Recover the common cap around the leading eigenvector.
            c = rays[:5]
            eig, vec = np.linalg.eigh(c.T @ c.conj()/len(c))
            loss = 1-min(abs(gram[:5, :5]).ravel())**2
            defect = 1-np.mean(abs(gram[:5, :5])**2)
            assert 1-eig[-1] >= defect/2-1e-13
            for v in rays:
                radius = max(1-abs(c @ v.conj())**2)
                assert loss >= defect-1e-13
                assert (1-abs(np.vdot(v, vec[:, -1]))**2)*(eig[-1]-eig[-2]) <= (
                    radius-defect/2+1e-13)
    print("posterior purity tests:", cases)


def product_ray(v, m, n):
    tensor = np.ones(1)
    for site in [v]*m+[v.conj()]*n:
        tensor = np.kron(tensor, site)
    return tensor


def sine_packet(d, k, scale):
    # P is the last occupied level. Evaluate the k-th moment by an exact
    # finite truncation (up to roundoff), as well as its Jensen bound.
    p = int(scale*d*np.sqrt(k)/2)
    width = int(p/np.sqrt(d))
    b, edge = jacobi(d, p+k+1)
    u = np.zeros_like(b)
    u[p-width+1:p+1] = (np.sqrt(2/(width+1))
                        * np.sin(pi*np.arange(1, width+1)/(width+1)))
    assert abs(u @ u-1) < 1e-12
    deficit = 1-b-edge[:-1]-edge[1:]
    energy = deficit @ (u*u) + edge[1:-1] @ (np.diff(u)**2)
    state = u
    for step in range(k):
        v = b*state
        v[:-1] += edge[1:-1]*state[1:]
        v[1:] += edge[1:-1]*state[:-1]
        if step == 0:
            assert abs(1-u @ v-energy) < 1e-13
        state = v
    score = u @ state
    assert (1-energy)**k <= score+1e-12 <= 1+2e-12
    return score


def main():
    cap_tests()
    posterior_tests()
    # Finite errors need not decrease monotonically with either parameter.
    for scale, reference in ((0.75, 0.182786693089), (1.0, 0.377070810042),
                             (2.0, 0.777693343921)):
        limit = exp(-1/scale**2)
        scores = [sine_packet(d, k, scale) for d, k in
                  ((16, 64), (64, 128), (256, 512), (1024, 1024))]
        assert abs(scores[-1]-limit) < 0.04
        assert abs(scores[-1]-reference) < 1e-9
        print(f"level scale {scale}: last moment {scores[-1]:.6f}, limit {limit:.6f}")


if __name__ == "__main__":
    main()
