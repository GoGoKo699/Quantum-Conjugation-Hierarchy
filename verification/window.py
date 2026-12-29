"""Resolve progress blocks using Lie actions on tensors and test the cancellation."""

from itertools import product, permutations, combinations_with_replacement, combinations
from collections import Counter
import numpy as np
from numpy.linalg import eigh

from derivatives import casimir

counts = Counter()
errors = Counter()


def norm(A):
    return np.linalg.norm(A, ord=2) if np.ndim(A) > 1 else np.linalg.norm(A)


def test(name, A, B=0):
    delta = norm(A-B)
    errors[name] = max(errors[name], delta)
    if not np.isfinite(delta) or delta >= 1e-7:
        raise ArithmeticError((name, delta, A, B))


def shift(v, i, step):
    return v[:i]+(v[i]+step,)+v[i+1:]


def dominant(v):
    return all(a >= b for a, b in zip(v, v[1:]))


def branch(v, mu):
    return all(a >= b >= c for a, b, c in zip(v, mu, v[1:]))


def cas(v):
    return sum(a*(a+len(v)-1-2*i) for i, a in enumerate(v))


def A(v, mu):
    w = sum(v)-sum(mu)
    return (cas(v)-cas(mu)-w*w+sum(mu)-len(mu)*w)/2


def positive(v):
    return tuple(max(a, 0) for a in v)


def dneg(v):
    return -sum(min(a, 0) for a in v)


def H(v, mu):
    return A(v, mu)-A(positive(v), positive(mu))


def states(omega, signs):
    """Standard tensors with *total* torus weight omega including x."""
    plus = tuple(i for i, n in enumerate(omega) for _ in range(n))
    minus = tuple(i for i, n in enumerate(omega) for _ in range(-n))
    rem = signs.count(1)-len(plus)
    assert rem == signs.count(-1)-len(minus) >= 0
    for pairs in combinations_with_replacement(range(len(omega)), rem):
        for u, v in product(sorted(set(permutations(plus+pairs))),
                           sorted(set(permutations(minus+pairs)))):
            it = {1:iter(u), -1:iter(v)}
            yield tuple(next(it[s]) for s in signs)


def direct_A(basis, signs, d, total, W):
    """Form sum_i (d pi(E_xi) W)^* (d pi(E_xi) W) by actual Lie actions."""
    row = {}
    x = d-1
    for t, n in basis.items():
        for a in range(len(t)-1+total):
            if signs[a] == 1 and t[a] != x:
                i = t[a]
                u = t[:a]+(x,)+t[a+1:]
                row.setdefault((i, u), np.zeros(W.shape[1]))[:] += W[n, :]
            if signs[a] == -1 and t[a] == x:
                for i in range(x):
                    u = t[:a]+(i,)+t[a+1:]
                    row.setdefault((i, u), np.zeros(W.shape[1]))[:] -= W[n, :]
    return sum((np.outer(v, v) for v in row.values()), np.zeros((W.shape[1], W.shape[1])))


def block(nu, mu, direction):
    d = len(nu)
    signs = (1,)*sum(positive(nu))+(-1,)*dneg(nu)+(direction,)
    w = sum(nu)-sum(mu)
    omega = mu+(w+direction,)
    basis = {t:i for i, t in enumerate(states(omega, signs))}
    size = len(basis)
    C0 = casimir(basis, signs, d, False)
    K1 = casimir(basis, signs, d-1, True)
    # Isolate source signature and highest K weight by nullspace.
    residual = C0-cas(nu)*np.eye(size)
    other = K1-cas(mu)*np.eye(size)
    gram = residual @ residual+other @ other
    # For two like source factors select the symmetric or exterior square.
    for sg in (1, -1):
        ix = [a for a, b in enumerate(signs[:-1]) if b == sg]
        if len(ix) == 2:
            a, b = ix
            symmetry = 1 if max(sg*j for j in nu) == 2 else -1
            partners = []
            for t in basis:
                u = list(t)
                u[a], u[b] = t[b], t[a]
                partners.append(basis[tuple(u)])
            gram[range(size), partners] -= symmetry
            gram[range(size), range(size)] += 1
    vals, vecs = eigh(gram)
    W = vecs[:, np.abs(vals) < 1.e-7]
    dim = W.shape[1]
    assert dim > 0
    I = np.eye(dim)
    xrow = branch(nu, mu)
    counts['direct' if direction == 1 else 'dual'] += 1
    counts['no x'] += int(not xrow)
    counts['dimension >=3'] += int(dim >= 3)
    X = W.T @ ((np.array([t[-1] for t in basis]) == d-1)[:, None]*W)
    test('x row rank', np.trace(X), int(xrow))
    test('x projection', X @ X, X)
    K0 = casimir(basis, signs, d-1, False)
    C1 = casimir(basis, signs, d, True)
    qK0 = W.T @ (K0 @ W)
    qC1 = W.T @ (C1 @ W)
    a0 = direct_A(basis, signs, d, False, W)
    a1 = direct_A(basis, signs, d, True, W)
    T = (qC1-(cas(nu)+d)*I)/2
    if xrow:
        test('x mean', np.trace(T @ X), direction*w)
    # Extract input K labels and output G labels purely from Casimir eigenvalues.
    rows, cols = [], []
    if xrow:
        rows.append((mu, X))
    for j in range(d-1):
        b = shift(mu, j, -direction)
        if dominant(b) and branch(nu, b):
            rows.append((b, None))
    for i in range(d):
        lam = shift(nu, i, direction)
        if dominant(lam) and branch(lam, mu):
            cols.append((lam, None))
    assert len(rows) == len(cols) == dim
    for targets, C, remove in ((rows, qK0, X), (cols, qC1, np.zeros_like(X))):
        for a, (label, P) in enumerate(targets):
            if P is not None:
                continue
            ev, vec = eigh(C+1e3*remove)
            sub = vec[:, np.abs(ev-cas(label)) < 1e-7]
            assert sub.shape[1] == 1
            targets[a] = (label, sub @ sub.T)
        test('Casimir spectral decomposition', C, sum(cas(v)*P for v, P in targets))
    test('source differential scalar', a0, sum(A(nu, v)*P for v, P in rows))
    test('output differential scalar', a1, sum(A(v, mu)*P for v, P in cols))
    H0 = a0-sum(A(positive(nu), positive(v))*P for v, P in rows)
    H1 = a1-sum(A(positive(v), positive(mu))*P for v, P in cols)
    if direction == -1:
        if not xrow:
            return
        test('dual mean change of A', np.trace((a1-a0) @ X), d-1)
        stay = 0.
        for v, P in cols:
            if dneg(v) == dneg(nu):
                test('dual H stay', H(v, mu)-H(nu, mu), dneg(mu)-dneg(nu))
                stay += np.trace(P @ X)
        assert stay <= 2*sum(map(abs, nu))/d+1.e-8
        return
    if not xrow:
        assert dim == 1
        test('missing x', min(abs((H1-H0)[0, 0]-i) for i in [0, 1]))
        return
    h = dneg(nu)-dneg(mu)
    if h == 0:
        test('zero level', H1-H0)
        return
    L = sum(P for v, P in cols if dneg(v) < dneg(nu))
    P = sum(P for v, P in rows if dneg(v) > dneg(mu))
    G = I-X-P
    S = T-w*I
    J = I-L
    # Use orthogonal projectors on both sides to avoid choosing basis phases.
    test('lower trace', np.trace(S @ (P-L)), h)
    test('arrowhead structure', G @ S @ P)
    test('progress increment', H1-H0, h*X+(1+h)*P-P @ S @ P+(S-h*I) @ L)
    test('Sylvester', S @ L @ G-L @ G @ S @ G, L @ X @ S @ G)
    # Retaining only positive signatures
    # gives a_+ <= |c|^2 <= a_+ exp[h/(D-2N)] and |b|^2 <= H_c.
    n = sum(map(abs, nu))
    a_plus = A(positive(nu), positive(mu))
    b2 = np.trace(X @ S @ P @ S)
    c2 = np.trace(X @ S @ G @ S)
    assert a_plus-1e-8 <= c2 <= a_plus*np.exp(h/(d-2*n))+1e-8
    assert b2 <= H(nu, mu)+1e-8
    test('norm difference', H(nu, mu)-b2, c2-a_plus)
    leading = J @ X @ S @ P
    corr = J @ P @ (S+d*I) @ P-S @ J @ P
    test('corrected identity', d*J @ P, leading+corr)
    counts['reversed signs'] += int(norm(d*J @ P-(leading-corr)) > 1.e-7)
    counts['tested identity'] += 1


def examples():
    for d in (9, 13, 17, 23):
        for a, b in [((2,), (2,)), ((1, 1), (2,)), ((2,), (1, 1)), ((1, 1), (1, 1)),
                    ((1,), (1,)), ((2,), (1,)), ((1,), (2,)), ((), (1,)), ((1,), ())]:
            nu = a+(0,)*(d-len(a)-len(b))+tuple(-j for j in b[::-1])
            for mu in product(*(range(lo, hi+1) for hi, lo in zip(nu, nu[1:]))):
                for dr in (1, -1):
                    omega = mu+(sum(nu)-sum(mu)+dr,)
                    pairs = sum(positive(nu))+int(dr == 1)-sum(positive(omega))
                    if pairs <= 1 or d == 9:
                        yield nu, mu, dr
        for nu, mu in [((0,)*d, (1,)+(0,)*(d-2)),
                      ((0,)*(d-2)+(-1, -1), (0,)*(d-1))]:
            yield nu, mu, 1


if __name__ == '__main__':
    for data in examples():
        block(*data)
    assert counts["tested identity"] == 88 and counts["reversed signs"] == 78
    assert errors["corrected identity"] < 1.e-8 and max(errors.values()) < 1.e-7
    print(f"Progress blocks: {counts['direct']} direct, {counts['dual']} dual, "
          f"{counts['no x']} missing x")
    print(f"Column identity: largest residual {errors['corrected identity']:.3g}, "
          f"reversing both signs ruled out in {counts['reversed signs']}/{counts['tested identity']}")
    print(f"Largest absolute error across block checks: {max(errors.values()):.3g}")
