"""Test query derivatives, crossings, target histories and word projectors on tensors."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import asinh, comb, exp, factorial, sqrt
import numpy as np


def op(M):
    return np.linalg.norm(M, ord=2) if M.size else 0.0


def close(a, b, tol=2e-9):
    err = np.max(np.abs(np.asarray(a)-np.asarray(b)), initial=0.0)
    assert err < tol, err
    return err


def shear():
    def draw(d, rng):
        z = rng.standard_normal((d, d))+1j*rng.standard_normal((d, d))
        return np.linalg.qr(z)[0]
    rng = np.random.default_rng(15183)
    tests = 0
    # Multiaffine formal oracle U(I+sum t_i E_xi). Ordered derivatives
    # here are checked by a second extraction using scalar coefficients.
    for d in (2, 3, 5):
        U = draw(d, rng)
        E = np.zeros((d-1, d, d), complex)
        E[:, 0, 1:] = np.eye(d-1)
        for Q in (1, 2, 4, 6):
            for rep in range(3):
                H = [draw(d, rng) for _ in range(Q)]
                dirs = list(rng.choice([-1, 1], size=Q))
                for t in (.2, .9, 2.):
                    state = np.eye(d, dtype=complex)[:, 0]
                    poly = {tuple([0]*(d-1)):state}
                    val = state
                    a = (rng.random(d-1)+1j*rng.random(d-1))/5
                    A = sum(v*e for v, e in zip(a, E))
                    for V, sg in zip(H, dirs):
                        C = U if sg > 0 else U.conj().T
                        der = [U @ e if sg > 0 else -e @ C for e in E]
                        val = (C @ (np.eye(d)+A) if sg > 0 else (np.eye(d)-A) @ C) @ V @ val
                        new = Counter()
                        for idx, v in poly.items():
                            new[idx] += C @ V @ v
                            for i, B in enumerate(der):
                                z = list(idx)
                                z[i] += 1
                                new[tuple(z)] += B @ V @ v
                        poly = new
                    close(val, sum(v*np.prod(a**np.array(m)) for m, v in poly.items()))
                    w2 = sum(t**(2*sum(m))*np.linalg.norm(v)**2*
                           np.prod([factorial(j) for j in m])/factorial(sum(m))
                           for m, v in poly.items())
                    assert w2 <= exp(2*Q*asinh(t/2))*(1+1e-12)
                    tests += 1
    print("Direct forward/adjoint polynomial shear tests", tests)


def derivative_tests():
    # Explicit mixed tensor powers, including reducible representations.
    count = nontrivial = appended = 0
    max_shift_ratio = max_H_ratio = 0.0
    for d, maxq in [(2, 6), (3, 4), (4, 3), (5, 3), (7, 3)]:
        for q in range(1, maxq+1):
            for neg in range(q+1):
                signs = (-1,)*neg + (1,)*(q-neg)
                n, x, L = d**q, d-1, d+2*q
                count += 1
                def generator(i, j):
                    base = np.zeros((d, d))
                    base[i, j] = 1
                    g = np.zeros((n, n))
                    for idx, s in enumerate(signs):
                        g += np.kron(np.eye(d**idx), np.kron(
                            base if s > 0 else -base.T, np.eye(d**(q-idx-1))))
                    return g

                cas = np.zeros((n, n))
                for i, j in product(range(d), repeat=2):
                    g = generator(i, j)
                    cas += g.T @ g
                assert np.linalg.eigvalsh(cas)[-1] <= q*(d+q-1)+1e-8
                ds = [generator(x, i) for i in range(x)]
                D = np.vstack(ds)
                A = D.T @ D
                H = np.block([[generator(j, i)-(generator(x, x) if i == j else 0)
                               for j in range(x)] for i in range(x)])
                close(H.T, H)
                close(np.vstack([g @ A - A @ g for g in ds]), -H @ D)
                # Commutation with the componentwise A, block by block.
                for i, j in product(range(x), repeat=2):
                    B = H[n*i:n*(i+1), n*j:n*(j+1)]
                    close(A @ B, B @ A)
                max_H_ratio = max(max_H_ratio, np.max(abs(np.linalg.eigvalsh(H)))/L)
                assert max_H_ratio <= 1+1e-9
                lam, V = np.linalg.eigh(A)
                shifts = abs(lam[None, :]-lam[:, None])
                for g in ds:
                    selected = shifts[abs(V.T @ g @ V) > 1e-8]
                    max_shift_ratio = max(max_shift_ratio, selected.max(initial=0.0)/L)
                assert max_shift_ratio <= 1+1e-9
                # Gram matrices of ordered derivatives. The assertion tests a slightly
                # stronger spectral lower bound than a single tail projection.
                gram = np.eye(n)
                poly = np.ones(n)
                for r in range(1, q+2):
                    gram = sum(g.T @ gram @ g for g in ds)
                    poly *= np.maximum(lam-(r-1)*L, 0)
                    residual = gram-(V*poly) @ V.T
                    assert np.linalg.eigvalsh(residual)[0] >= -1e-7
                    nontrivial += int(r > 1 and poly.max() > 1e-6)
                close(gram, 0)
                # Independent alternative to the sparse converse. Check
                # the adjoint derivative identity and the extra dual factor.
                if d*n <= 680:
                    appended += 1
                    La = np.vstack([g.T for g in ds])
                    base = d*np.eye(n)+generator(x, x)
                    Ha = np.block([[(base if i == j else 0)-generator(i, j)
                                    for j in range(x)] for i in range(x)])
                    close(np.vstack([A @ g.T - g.T @ A for g in ds]), Ha @ La)
                    assert op(La) <= sqrt(q*(d+q))+q+1e-9
                    assert op(Ha) <= 2*d+2*q+1e-9
                    A0 = np.kron(np.eye(d), A)
                    A1 = np.zeros_like(A0)
                    for i, g in enumerate(ds):
                        row = np.kron(np.eye(d), g)
                        row[i*n:(i+1)*n, x*n:] -= np.eye(n)
                        A1 += row.T @ row
                    shift = np.zeros_like(A0)
                    shift[x*n:, x*n:] = x*np.eye(n)
                    shift[:x*n, x*n:] = -La
                    shift[x*n:, :x*n] = -La.T
                    close(A1-A0, shift)
    assert nontrivial > 0
    print(f"Mixed tensors: {count}, adjoint commutators and appended factors: {appended}")


def sectors(d, signs):
    out = defaultdict(list)
    for tup in product(range(d), repeat=len(signs)):
        wt = [0]*d
        for i, s in zip(tup, signs):
            wt[i] += s
        out[tuple(wt)].append(tup)
    return out


def casimir(basis, signs, r, total=True):
    # Quadratic Casimir on a fixed Cartan weight sector. An index >=r
    # transforms trivially under U(r). Compute via swaps and contractions.
    ix = {t:i for i, t in enumerate(basis)}
    mat = np.zeros((len(basis), len(basis)))
    for col, t in enumerate(basis):
        active = [i for i, a in enumerate(t) if a < r and (total or i+1 < len(t))]
        mat[col, col] = r*len(active)
        for i, j in combinations(active, 2):
            b = list(t)
            if signs[i] == signs[j]:
                b[i], b[j] = b[j], b[i]
                mat[ix[tuple(b)], col] += 2
            elif t[i] == t[j]:
                for h in range(r):
                    b[i] = b[j] = h
                    mat[ix[tuple(b)], col] -= 2
    close(mat, mat.T)
    return mat


def negative_mass(basis, signs, r):
    # A signature with n boxes in its positive and negative parts has
    # |C_r-r*n|<=n(n-1). The possible n of a given parity have disjoint
    # intervals for the sizes used here. Recover n from the Casimir.
    total = sum(s for i, s in zip(basis[0], signs) if i < r)
    vals, vecs = np.linalg.eigh(casimir(basis, signs, r))
    mass, used = np.zeros(len(vals)), np.zeros(len(vals))
    for n in range(abs(total), len(signs)+1, 2):
        valid = abs(vals-r*n) <= n*(n-1)+1e-8
        mass[valid] = (n-total)//2
        used[valid] += 1
    close(used, 1)
    return (vecs*mass) @ vecs.T


def level_bases(d, signs, basis):
    mg = negative_mass(basis, signs, d)
    mk = negative_mass(basis, signs, d-1)
    close(mg @ mk, mk @ mg)
    vals, z = np.linalg.eigh(mg-mk)
    close(vals, np.round(vals))
    levels = np.round(vals).astype(int)
    assert levels.min() >= 0
    return {m:z[:, levels == m] for m in set(levels)}


def prefix_bases(d, signs, basis, q):
    # Group by spectator suffix and insert each smaller tensor level basis.
    suffixes = defaultdict(list)
    for i, t in enumerate(basis):
        suffixes[t[q:]].append(i)
    ans = defaultdict(list)
    for suffix, ii in suffixes.items():
        sub = [basis[i][:q] for i in ii]
        for m, z in level_bases(d, signs[:q], sub).items():
            w = np.zeros((len(basis), z.shape[1]))
            w[ii, :] = z
            ans[m].append(w)
    return {m:np.hstack(z) for m, z in ans.items()}


def query_tests():
    # Explicit physical tensor basis vectors, no branching or residue tables.
    d = 9
    counts = Counter()
    for q in range(4):
        for neg in range(q+1):
            signs = (1,)*(q-neg)+(-1,)*neg
            for direction in (1, -1):
                s = signs+(direction,)
                for basis in sectors(d, s).values():
                    if direction < 0 and not any(t[-1] == d-1 for t in basis):
                        continue
                    out = level_bases(d, s, basis)
                    if direction == 1:
                        counts["forward_sectors"] += 1
                        z = prefix_bases(d, s, basis, q)
                        assert {m:v.shape[1] for m, v in z.items()} == {
                            m:v.shape[1] for m, v in out.items()}
                        for h, w in out.items():
                            for m, v in z.items():
                                if h == m:
                                    continue
                                a = op(w.T @ v)
                                if abs(h-m) > 1:
                                    assert a < 1e-8
                                    continue
                                assert a <= sqrt(max(m, h)/(d-2*q))+1e-8
                                if a > 1e-8:
                                    counts["nonzero_crossings"] += 1
                        for gamma in (0.2, 1.4):
                            def W(m):
                                return sum(asinh(gamma/sqrt(h)) for h in range(1, m+1))
                            def weight(dic, t):
                                return sum(exp(t*W(m))*(v @ v.T) for m, v in dic.items())
                            bound = exp(asinh(gamma/sqrt(d-2*q)))
                            for left, right in [(out, z), (z, out)]:
                                a = op(weight(left, 1) @ weight(right, -1))
                                counts["weighted_norms"] += 1
                                assert a <= bound+1e-8
                    else:
                        counts["dual_x_sectors"] += 1
                        ix = [i for i, t in enumerate(basis) if t[-1] == d-1]
                        sub = [basis[i][:-1] for i in ix]
                        z = level_bases(d, signs, sub)
                        for h, w in out.items():
                            for m, v in z.items():
                                p = op(w[ix, :].T @ v)**2
                                if h not in (m, m+1):
                                    assert p < 1e-12
                                if h == m:
                                    assert p <= 2*q/d+1e-8
    assert counts["nonzero_crossings"] > 0
    print(f"Forward sectors: {counts['forward_sectors']}, dual: {counts['dual_x_sectors']}, "
          f"weighted norms: {counts['weighted_norms']}")


def product_history_tests():
    d = 9
    counts = Counter()
    # Insert actual x factors. Project onto progress levels after every
    # append, including paths that meet again at a common terminal level.
    for q, k in ((0, 4), (1, 3), (2, 2)):
        for neg in range(q+1):
            signs = (1,)*(q-neg)+(-1,)*neg
            s = signs+(-1,)*k
            target_sectors = sectors(d, s)
            for wt, initial in sectors(d, signs).items():
                dest = wt[:-1]+(wt[-1]-k,)
                basis = target_sectors[dest]
                ix = {t:i for i, t in enumerate(basis)}
                embed = np.eye(len(basis))[:, [ix[t+(d-1,)*k] for t in initial]]
                paths = {():embed}
                for r in range(q, q+k+1):
                    levels = prefix_bases(d, s, basis, r)
                    new = {}
                    for path, M in paths.items():
                        for m, V in levels.items():
                            R = V @ (V.T @ M)
                            if op(R) <= 1e-8:
                                continue
                            assert not path or m in (path[-1], path[-1]+1)
                            new[path+(m,)] = R
                    paths = new
                counts["histories"] += len(paths)
                close(sum(paths.values()), embed)
                for (p, A), (r, B) in combinations(paths.items(), 2):
                    close(A.T @ B, 0)
                    counts["pairs"] += 1
                    counts["merging_pairs"] += int(p[-1] == r[-1])
                if neg == 0 and wt[-1] == q:
                    assert len(initial) == 1
                    p = op(paths[tuple(range(k+1))])**2
                    close(p, np.prod([(d+h-1)/(d+q+h-1) for h in range(k)]))
                    counts["all_raises"] += 1
    assert counts["merging_pairs"] > 0
    print(f"Histories: {counts['histories']}, reconverging pairs: {counts['merging_pairs']}")


def generators(d):
    # H/nu has integral spectrum. nu is the frequency unit.
    for i in range(d):
        h = np.zeros((d, d), complex)
        h[i, i] = 1
        yield h, 1.0
    for i, j in combinations(range(d), 2):
        for s in (1.0, 1j):
            h = np.zeros((d, d), complex)
            h[i, j], h[j, i] = s, np.conj(s)
            yield h/sqrt(2), 1/sqrt(2)


def kron_vec(vs):
    v = np.array([1], complex)
    for u in vs:
        v = np.kron(v, u)
    return v


def insert(v, k, p, w):
    return kron_vec([v]*p+[w]+[v]*(k-p-1))


def word_test(d, k, s, U):
    # Fourier differentiation of the exact ray projector along each group
    # direction, with a grid resolving every harmonic up to degree 2*j*k.
    j = len(s)
    I = np.eye(d)
    x = I[:, 0]
    def apply(A):
        v = np.broadcast_to(x, A.shape[:-1])
        for sign in s:
            v = np.einsum('...ij,...j->...i', A if sign > 0 else A.conj(), v)
        return v
    v = apply(U)
    f = kron_vec([v]*k)
    R = np.eye(len(f))-np.outer(f, f.conj())
    m = 4*j*k+1
    t = np.arange(m)*2*np.pi/m
    freq = np.fft.fftfreq(m, d=1/m)
    # For rows y[t], d1@y is y'(0), d2@y is -y''(0) in angle units.
    d1 = np.fft.fft(1j*freq).real/m
    d2 = np.fft.fft(freq**2).real/m
    Lv = np.zeros(d, complex)
    LP = np.zeros_like(R)
    alpha, us, ws = [], [], []
    for h, nu in generators(d):
        g = h/nu
        G = I+1j*np.sin(t)[:, None, None]*g+(np.cos(t)-1)[:, None, None]*(g @ g)
        y = apply(G @ U)
        dy = nu*(d1 @ y)
        a = np.vdot(v, dy)
        w = dy-a*v
        u = sum(insert(v, k, p, w) for p in range(k))
        alpha.append(a)
        ws.append(w)
        us.append(u)
        F = np.ones((m, 1), complex)
        for _ in range(k):
            F = (F[:, :, None]*y[:, None, :]).reshape(m, -1)
        close(nu*(d1 @ F), k*a*f+u)
        Lv += nu**2*(d2 @ y)
        LP += nu**2*((F.T*d2) @ F.conj())
    B = np.column_stack(us)
    W = np.column_stack(ws)
    alpha = np.asarray(alpha)
    assert op(B) <= j*sqrt(k)+1e-8 and op(W) <= j+1e-8
    assert np.linalg.norm(alpha) <= j+1e-8 and np.linalg.norm(Lv) <= j*j*d+1e-8
    close(alpha.real, 0)
    # Projected product rule with common phase removed.
    z = Lv-v*np.vdot(v, Lv)
    rhs = sum(insert(v, k, p, z) for p in range(k))+2*B @ alpha
    for p, q in combinations(range(k), 2):
        for w in ws:
            vecs = [v]*k
            vecs[p], vecs[q] = w, w
            rhs -= 2*kron_vec(vecs)
    e1 = close(R @ LP @ f, rhs, 1e-7)
    e2 = close(R @ LP @ R, -2*B @ B.conj().T, 1e-7)
    assert op(R @ LP) <= j*j*(2*k+sqrt(k)*d+2*sqrt(k)+2*sqrt(comb(k, 2)*d))+1e-7
    return max(e1, e2)


def ray_tests():
    rng = np.random.default_rng(891)
    errs = []
    for d, k in [(2, 1), (2, 3), (2, 6), (3, 2), (4, 2)]:
        words = [s for j in range(1, 5) for s in product((1, -1), repeat=j)]
        words.extend([(-1,)*7, (1,)*7, (1, -1, 1, -1, 1, -1, 1), (-1, -1, 1, 1, -1, 1, -1)])
        for s in words:
            A = rng.normal(size=(d, d))+1j*rng.normal(size=(d, d))
            Q, R = np.linalg.qr(A)
            U = Q*(np.diag(R)/abs(np.diag(R)))
            errs.append(word_test(d, k, s, U))
    print(f"Fourier word tests: {len(errs)}, largest projected Hessian error: {max(errs):.3g}")


if __name__ == "__main__":
    shear()
    derivative_tests()
    query_tests()
    product_history_tests()
    ray_tests()
