"""Exercise harmonic and sparse circuits in the full tensor basis.

Insert Bell sums, symmetrize new sites by transpositions, and compare the
unnormalized successful output with the actual product on labelled registers.
"""

from functools import lru_cache
from math import asin, atan2, ceil, cos, cosh, exp, sin, sqrt, tanh

import numpy as np

from flow import integrate


def rot(c):
    s = sqrt(max(0., 1-c*c))
    return np.array([[c, -s], [s, c]])


def tensor(v, n):
    z = np.array(1.+0j)
    for _ in range(n):
        z = np.multiply.outer(z, v)
    return z


def norm(z):
    return np.linalg.norm(z.ravel())


class Edge:
    """One sparse transfer edge. The source count t is None on known inputs."""

    def __init__(self, d, t, h, V, x):
        self.d, self.t, self.h, self.V, self.x = d, t, h, V, x
        self.n = 0 if t is None else t-h
        self.jscale = sqrt((h+1)/(d+h))
        self.kscale = 1 if t is None else sqrt(self.n/(d+self.n-1))
        self.s = self.jscale*self.kscale
        self.theta = asin(self.s)

    def J(self, z):
        u = np.einsum('ij,...->i...j', np.eye(self.d), z)
        return self.jscale*sum(u.swapaxes(-1, -1-i) for i in range(self.h+1))/(self.h+1)

    def K(self, z):
        if self.t is None:
            return np.multiply.outer(self.x, z)
        u = np.einsum('ij,...->ij...', np.eye(self.d), z)
        return self.kscale*sum(u.swapaxes(1, 1+i) for i in range(self.n))/self.n

    def Jd(self, z):
        return self.jscale*np.trace(z, axis1=0, axis2=-1)

    def Kd(self, z):
        if self.t is None:
            return np.tensordot(self.x.conj(), z, axes=(0, 0))
        return self.kscale*np.trace(z, axis1=0, axis2=1)

    def rotate(self, lower, upper, angle, r):
        # State axes: amplification flag, overlap flag, query, sources, targets.
        beta = abs(angle)/r
        assert beta <= self.theta+1e-12 and cos(beta) >= 0.5
        W = np.kron(rot(sin(beta)/self.s), self.V.conj().T)
        S = np.kron(np.eye(2), W)
        A = np.kron(rot(1/(2*cos(beta))), W.conj().T)
        calls = []
        def step(U, z, direction):
            calls.append(direction)
            return (U @ z.reshape(4*self.d, -1)).reshape(z.shape)
        def lift(z):
            out = np.zeros((2, 2)+z.shape, complex)
            out[0, 0] = z
            return out
        def P(z):
            return lift(self.J(self.Jd(z[0, 0])))
        def F(z):
            return lift(self.K(self.Kd(z[0, 0])))
        def marked(z):
            z0 = z.copy()
            z0[1] = 0
            return z0-P(z)
        def amp(z, reverse=False):
            U, V = A, A.conj().T
            R1, R2 = marked, F
            order = ('+', '-')
            if reverse:
                U, V, R1, R2, order = V, U, R2, R1, order[::-1]
            z = step(U, z, order[0])
            z = step(V, z-2*R1(z), order[1])
            return -step(U, z-2*R2(z), order[0])
        sign = -1 if angle < 0 else 1
        z = lift(self.J(lower))+amp(lift(self.K(sign*upper)))
        for _ in range(r//2):
            z = step(S, z, '-')
            z = step(S.conj().T, z-2*F(z), '+')
            z = 2*P(z)-z
        lo = P(z)
        hi = amp(z-lo, reverse=True)
        leakage = norm(hi-F(hi))+norm(z[1])
        return self.Jd(lo[0, 0]), sign*self.Kd(hi[0, 0]), leakage, ''.join(calls)


def exercise(seed, d, t, m, a):
    rng = np.random.default_rng(seed)
    U = np.linalg.qr(rng.normal(size=(d, d))+1j*rng.normal(size=(d, d)))[0]
    V = U @ U
    x = np.eye(d)[-1]
    v = x if t is None else U @ x
    y = V.conj() @ v
    edge = [Edge(d, t, h, V, x) for h in range(m)]
    expected = [np.multiply.outer(tensor(v, 0 if t is None else t-h), tensor(y, h)) for h in range(m+1)]
    err = 0.
    def verify(c):
        nonlocal err
        err = max(err, max(norm(psi[h]-c[h]*expected[h]) for h in range(m+1)))
    def matching(angles):
        nonlocal err
        if not angles:
            return
        ideal = max(abs(phi)/edge[h].theta for h, phi in angles.items())
        r = max(2, 2*ceil(.5*ideal))
        directions = set()
        for h, phi in angles.items():
            lo, hi, leak, order = edge[h].rotate(psi[h], psi[h+1], phi, r)
            psi[h], psi[h+1] = lo, hi
            err = max(err, leak)
            directions.add(order)
        assert directions == {"+-+" + "-+"*(r//2) + "-+-"}
        assert r+6 <= ideal+8

    # Arbitrary complex superpositions and signed rotations first.
    c = rng.normal(size=m+1)+1j*rng.normal(size=m+1)
    c /= norm(c)
    psi = [z*w for z, w in zip(expected, c)]
    for rep in range(6):
        signs = {h:rng.uniform(-2, 2) for h in range(rep%2, m, 2)}
        matching(signs)
        for h, alpha in signs.items():
            c[h:h+2] = np.array([[cos(alpha), -sin(alpha)], [sin(alpha), cos(alpha)]]) @ c[h:h+2]
        verify(c)
    # Actual preparation starting from zero target copies.
    psi = [np.zeros_like(z) for z in expected]
    psi[0] = tensor(v, 0 if t is None else t)
    L = 2
    X = m-2*L+1
    b = (1-1/L)**4*tanh(a)
    def g(z):
        return 5/(2*L**5)*max(0, min(z, 2*L-z))**4
    def cdf(z):
        # Exact dyadic values on the chosen quarter grid, including the front.
        if z > L:
            return 1-cdf(2*L-z)
        return max(0, z/L)**5/2
    def mass(h, u):
        p = cdf(h+1-u)-cdf(h-u)
        return exp(-2*a*h+2*b*u)*p
    init = sum(mass(h, 0) for h in range(m+1))
    def desired(u):
        return np.array([mass(h, u)/init for h in range(m+1)])
    masses = desired(0)
    for h in range(2*L-1):
        matching({h:atan2(sqrt(sum(masses[h+1:])), sqrt(masses[h]))})
    verify(np.sqrt(masses))
    for j in range(4*X):
        u = j/4
        for parity in (0, 1):
            angles = {}
            for h in range(parity, m, 2):
                def flux(z):
                    return g(h+1-z)*exp(-2*a*(h+.5)+2*b*z)/(cosh(a)*init)
                f = integrate(flux, u, u+.25) if a else cdf(h+1-u)-cdf(h+1-u-.25)
                if f == 0:
                    continue
                p, q = masses[h:h+2]
                assert p-f >= -1e-13
                angles[h] = atan2(sqrt(q+f), sqrt(max(0, p-f)))-atan2(sqrt(q), sqrt(p))
                masses[h:h+2] = max(0, p-f), q+f
            matching(angles)
        # Keep the success amplitudes unnormalized, including all previous flags.
        after = desired(u+.25)
        assert np.min(masses-after) > -1e-13
        if a > 0:
            for h, p in enumerate(masses):
                psi[h] *= sqrt(min(1, after[h]/p)) if p > 0 else 1.
        masses = after
        verify(np.sqrt(masses))
    for h in range(X, m):
        matching({h:atan2(sqrt(masses[h]), sqrt(masses[h+1]))})
        masses[h+1] += masses[h]
        masses[h] = 0.
    pgoal = exp(-2*(a-b)*X)
    verify([0]*m+[sqrt(pgoal)])
    err = max(err, abs(norm(psi[-1])**2-pgoal))
    assert err < 1.e-12
    return err


def harmonic(d, seed):
    """Three-level path with a split middle coin, ending in the full product for k=2."""
    rng = np.random.default_rng(seed)
    U = np.linalg.qr(rng.normal(size=(d, d))+1j*rng.normal(size=(d, d)))[0]
    x = np.eye(d)[-1]
    v = U @ x

    @ lru_cache(None)
    def basis(n):
        if not n:
            return np.ones((1, 1))
        rows = np.indices((d,)*n).reshape(n, -1).T
        _, idx, cnt = np.unique(np.sort(rows, axis=1), axis=0, return_inverse=True, return_counts=True)
        return np.eye(len(cnt))[idx.ravel()]/np.sqrt(cnt)

    @ lru_cache(None)
    def symmetric(p, q):
        return np.kron(basis(p), basis(q))

    @ lru_cache(None)
    def kernel(p, q):
        E = symmetric(p, q)
        if not p*q:
            return np.eye(E.shape[1])
        tr = np.trace(E.reshape((d,)*(p+q)+(E.shape[1],)), axis1=0, axis2=p)
        T = symmetric(p-1, q-1).T @ tr.reshape(-1, E.shape[1])
        return np.eye(E.shape[1])-T.T @ np.linalg.solve(T @ T.T, T)
    def project(z, p, q, remove_traces=True):
        E = symmetric(p, q)
        b = E.T @ z.ravel()
        if remove_traces:
            b = kernel(p, q) @ b
        return (E @ b).reshape(z.shape)
    def zonal(p, q):
        z = project(tensor(x, p+q), p, q)
        return z/norm(z)
    def insert(z):
        return np.einsum('ij,...->i...j', np.eye(d), z)
    def lift(h, z):
        for j in range(h+1, 3):
            z = project(insert(z), j, j, False)
        return z
    reference = [zonal(h, h) for h in range(3)]
    den = [norm(lift(h, z)) for h, z in enumerate(reference)]
    w = [float(np.vdot(lift(h, z), tensor(x, 4)).real)/den[h] for h, z in enumerate(reference)]
    err = abs(sum(q*q for q in w)-1)
    assert min(w) > 0
    def coupling(h, lower, upper, angle):
        nonlocal err
        def embed(z):
            return np.stack([project(row, h, h+1) for row in insert(z)])
        a = embed(reference[h])
        nrm = norm(a)
        s = sqrt((h+1)/(d+2*h))
        t = sqrt(1-s*s)
        b = reference[h+1]
        z = np.multiply.outer(x, zonal(h, h+1))
        err = max(err, norm(z-s*a/nrm-t*b))
        # Input and output phases computed on the known two-dimensional matrix.
        omega = 2*asin(sin(angle)/(2*s*t))
        ph = np.exp(1j*omega)
        mat = np.eye(2)+(ph-1)*np.outer([s, t], [s, t])
        left = np.exp(-1j*np.angle(mat[:, 0]))
        right = np.exp(-1j*np.angle(left[1]*mat[1, 1]))
        # The upper embedding simply releases the first unbarred site as query.
        pair = embed(lower)/nrm+right*upper
        tmp = U.conj().T @ pair.reshape(d, -1)
        tmp[-1] *= ph
        out = (U @ tmp).reshape(pair.shape)
        lo = project(np.trace(out, axis1=0, axis2=-1), h, h)/nrm
        hi = project(out, h+1, h+1)
        err = max(err, norm(out-embed(lo)/nrm-hi))
        return left[0]*lo, left[1]*hi
    # First send A to level 1 and keep B on level 0. The second block
    # couples 0 to the left copy of 1 while coupling the right copy to 2.
    A = (w[2]+sqrt(1-w[0]**2))/2
    B = sqrt(1-A*A)
    r = (w[2]+A)/2
    ell = sqrt(A*A-r*r)
    angle = asin(A)
    n = ceil(angle/asin(2*sqrt(d-1)/d))
    zero = np.array(1.+0j)
    one = np.zeros((d, d), complex)
    for _ in range(n):
        zero, one = coupling(0, zero, one, angle/n)
    lft, rgt = one*(ell/A), one*(r/A)
    a0 = np.arccos(w[0]/sqrt(B*B+ell*ell))-atan2(ell, B)
    a1 = asin(w[2]/r)
    n = max(ceil(a0/asin(2*sqrt(d-1)/d)), ceil(a1/asin(2*sqrt(2*d)/(d+2))))
    two = np.zeros((d,)*4, complex)
    for _ in range(n):
        zero, lft = coupling(0, zero, lft, a0/n)
        rgt, two = coupling(1, rgt, two, a1/n)
    c, e = sqrt(B*B+ell*ell-w[0]**2)/w[1], sqrt(r*r-w[2]**2)/w[1]
    one = c*lft+e*rgt
    err = max(err, norm(-e*lft+c*rgt))
    decoded = sum(lift(h, z)/den[h] for h, z in enumerate((zero, one, two)))
    goal = np.multiply.outer(tensor(v, 2), tensor(v.conj(), 2))
    err = max(err, norm(decoded-goal))
    assert err < 1e-12
    return err


if __name__ == "__main__":
    harm = [harmonic(d, seed) for d in (3, 4, 5) for seed in (71, 121, 379)]
    print(f"Paired k=2 outputs: {len(harm)}, largest error: {max(harm):.3g}")
    sparse = [exercise(seed, d, t, m, a)
            for d, t, m in [(3, None, 5), (4, None, 4), (3, 5, 4), (3, 5, 5), (4, 4, 4)]
            for a in (0., .6, 1.2) for seed in (47, 1021)]
    print(f"Sparse circuits: {len(sparse)}, largest error: {max(sparse):.3g}")
