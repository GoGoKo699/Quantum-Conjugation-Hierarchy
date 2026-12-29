"""Test the regularized one-call bound and an unequal physical block."""

from decimal import Decimal as T, localcontext
from functools import cache
from itertools import product
from math import asin, ceil, comb, pi, sin, sqrt

import numpy as np


def potential(t, u, tilt, eps):
    # Reduced arrowhead. Canceled rows below -1 still pay a trace penalty.
    mass = np.array([-np.prod(x-t)/np.prod(x-u[u != x]) for x in u])
    assert min(mass) >= 0
    c = u+1
    trace = eps*np.minimum(c, 0)**4
    weight = (1-tilt**2)*mass+trace
    lo, hi = max(0, -tilt*min(c)), 100.0
    for _ in range(75):
        mid = (lo+hi)/2
        if eps/mid**2 + sum(weight/(mid+tilt*c)**2) > 1:
            lo = mid
        else:
            hi = mid
    r = 1/(hi+tilt*c)
    x = sum(t)-sum(u)
    value = tilt*x+hi+eps/hi+weight @ r
    beta = sqrt(1-tilt**2)
    y = beta*r*np.sqrt(mass)
    penalty = 4*eps*np.minimum(c, 0)**3*r
    gradient = np.diag(np.r_[tilt, -tilt*trace*r**2+penalty])
    gradient[0, 1:] = gradient[1:, 0] = beta*y
    gradient[1:, 1:] -= tilt*np.outer(y, y)
    matrix = np.diag(np.r_[x, u])
    matrix[0, 1:] = matrix[1:, 0] = np.sqrt(mass)
    assert np.linalg.norm(gradient, 2) <= 1+4*max(0, -min(c))*sqrt(eps)+1e-10
    return value, hi, gradient, matrix


def derivative_tests():
    eps = 0.001
    count = 0
    for power in range(10, 21, 2):
        h = 2.0**(-power)
        tilt = sqrt((1+eps/(1-2*h)**2)/2)
        # Row -1 is the distinguished coordinate. First case has a pole at
        # an eigenvalue. The second has no distinguished input coordinate.
        cases = [
            ([0., -2+2*h], [-1+h], tilt, [-1, 0], [0, 1]),
            ([0., -2+2*h, -2+h], [-1+2*h, -2+2*h], .999, [1], [1]),
            ([2., -h, -1.5+2*h, -3+h], [1-h, -1+2*h, -2+h], .92,
             [-1, 0, 1, 2], [0, 1, 2, 3]),
            ([0., -3+h], [-3+h], .91, [-1], [0]),
        ]
        for ts, us, theta, rows, cols in cases:
            t, u = np.array(ts), np.array(us)
            value, minimizer, gradient, matrix = potential(t, u, theta, eps)
            if theta == tilt:
                assert abs(-1-minimizer/theta-t[-1]) < 1e-12
            indices = np.array(rows)+1
            indices = np.ix_(indices, indices)
            eig, vectors = np.linalg.eigh(matrix[indices])
            assert np.allclose(eig, t[cols][::-1], atol=1e-12, rtol=0)
            left, right = [], []
            for j in rows:
                prev = u.copy()
                if j != -1:
                    prev[j] -= h
                left.append(value-potential(t, prev, theta, eps)[0])
            for i in cols[::-1]:
                nxt = t.copy()
                nxt[i] += h
                right.append(potential(nxt, u, theta, eps)[0]-value)
            change = np.diag(left) + (vectors*right) @ vectors.T
            assert np.linalg.norm(change-h*gradient[indices], 2) < 0.55*h*h
            if -1 not in rows:
                assert np.linalg.norm(gradient[indices], 2) > 1.1
            count += 1
    print("regularized one-call matrices:", count)


@cache
def basis(d, p):
    if d == 1:
        return ((p,),)
    return tuple((i,)+t for i in range(p+1) for t in basis(d-1, p-i))


@cache
def annihilation(d, p, i):
    src, dst = basis(d, p), basis(d, p-1)
    out = np.zeros((len(dst), len(src)))
    for j, t in enumerate(src):
        if t[i]:
            out[dst.index(t[:i]+(t[i]-1,)+t[i+1:]), j] = sqrt(t[i])
    return out


def symmetric(u, p):
    d = len(u)
    result = np.ones((1, 1), dtype=complex)
    for n in range(1, p+1):
        result = sum(u[i, j]*(annihilation(d, n, i).T @ result @ annihilation(d, n, j))
                     for i, j in product(range(d), repeat=2))/n
    return result


def physical_block(d, p, z, r, s, rng):
    # Build both changes of basis directly on traceless tensors.
    left, right = basis(d, p), basis(d, z)
    trace = sum(np.kron(annihilation(d, p, i), annihilation(d, z, i)) for i in range(d))
    eye = np.eye(len(left)*len(right))
    projector = eye-trace.T @ np.linalg.solve(trace @ trace.T, trace)

    def generators(n, i, j):
        return annihilation(d, n, i).T @ annihilation(d, n, j)

    def encoding(a):
        aux = basis(d, a)
        components = []
        for h in range(a+1):
            vec = np.zeros((len(eye), len(aux)))
            for word in basis(d-1, h):
                idx = left.index((0,)*(d-1)+(p,))*len(right) + right.index(word+(z-h,))
                vec[idx, aux.index(word+(a-h,))] = 1
            vec = projector @ vec
            components.append(vec/np.linalg.norm(vec))
        paths = np.array(components)
        coupled = np.zeros_like(paths)
        for i, j in product(range(d), repeat=2):
            gen = (np.kron(generators(p, j, i), np.eye(len(right)))
                   - np.kron(np.eye(len(left)), generators(z, i, j)))
            coupled += gen @ paths @ generators(a, i, j).T
        matrix = np.einsum("qij,rij->qr", coupled, paths)
        h = np.arange(a+1)
        j = h[:-1]
        off = np.sqrt((a-j)*(j+1)*(z-j)*(p+d-1+j))
        assert np.max(abs(np.diag(matrix)-((p-z+h)*(a-h)-h*(h+d-2)))) < 1e-10
        assert np.max(abs(abs(np.diag(matrix, 1))-off)) < 1e-10
        assert np.linalg.norm(coupled-np.einsum("qr,rij->qij", matrix, paths)) < 1e-10
        eig, change = np.linalg.eigh(matrix)
        assert np.max(abs(eig[::-1]-(p*a-(d+p+z-1+a)*h+h*h))) < 1e-10
        return paths, change[:, ::-1], np.sign(np.diag(matrix, 1))

    vr, cr, sr = encoding(r)
    vs, cs, ss = encoding(s)
    assert np.array_equal(sr, ss[:r])
    u, _ = np.linalg.qr(rng.normal(size=(d, d))+1j*rng.normal(size=(d, d)))
    first = np.kron(symmetric(u, p), symmetric(u, z).conj())
    ur, us = symmetric(u, r), symmetric(u, s)
    amps = rng.normal(size=r+1)+1j*rng.normal(size=r+1)
    amps /= np.linalg.norm(amps)
    encoded = first @ np.einsum("i,ijk->jk", cr @ amps, vr) @ ur.T
    removed = encoded @ ur.conj()
    extended = np.zeros((len(eye), len(us)), dtype=complex)
    for j, t in enumerate(basis(d, r)):
        idx = basis(d, s).index(t[:-1]+(t[-1]+s-r,))
        extended[:, idx] = (-1)**(r-t[-1])*removed[:, j]
    predicted = cs[:r+1].T @ ((-1.)**np.arange(r+1)*(cr @ amps))
    target = first @ np.einsum("i,ijk->jk", cs @ predicted, vs) @ us.T
    assert np.linalg.norm(extended @ us.T-target) < 1e-10


def packet_error(aspect):
    """Two successive kernels for r=1, s=2. Resolve even tiny motion."""
    # Integrate the compact packet exactly as a polynomial inside each cell.
    coeff = [T((-1)**i*comb(8, i))/(2*i+1) for i in range(9)]

    def primitive(x):
        x = max(T(-1), min(T(1), x))
        value = coeff[-1]
        for a in reversed(coeff[:-1]):
            value = a+x*x*value
        return x*value

    norm = 2*primitive(T(1))

    def mass(z, center):
        return (primitive((z-center+T('.5'))/width)
                - primitive((z-center-T('.5'))/width))/norm

    def kernel(z, charge):
        # The first two moments determine the three output probabilities.
        p = charge+z-1
        h = d+p+z-1
        off = (z*(p+d-1)).sqrt()/h
        shift = 1/h
        a, b = 2*z/h, (p+z+d-2)/h
        c = -T(2).sqrt()*off
        e = 2*(z-1)*(p+d)/(h*h)

        def branch(sign):
            m1 = (a+b)/2+sign*c
            m2 = ((a+sign*c)**2+(c+sign*b)**2+e)/2
            y2 = (m2-(1+shift)*m1)/(2-2*shift)
            y1 = (m1-2*y2)/(1+shift)
            src = T('.5')+sign*off
            return src-y1-2*y2, (src, y1, y2)

        vp, plus = branch(1)
        vm, minus = branch(-1)
        mix = (velocity-vm)/(vp-vm)
        assert 0 <= mix <= 1
        x, y, z2 = [mix*i+(1-mix)*j for i, j in zip(plus, minus)]
        assert abs(x-y-2*z2-velocity) < T('1e-120')
        assert 0 <= x <= 1 and min(y, z2, 1-y-z2) >= 0
        return (1-x, x, 0), (1-y-z2, y, z2)

    n = T(4096)
    d = n*aspect
    scale = (n*d).sqrt()
    charge = (T('1.5')*scale).to_integral_value()
    center = 2*(charge/2)**2/(d+charge+((d+charge)**2+charge**2).sqrt())
    u = center/(d+charge+2*center)
    velocity = -u+(u*(1-u)).sqrt()
    width = n.sqrt().sqrt()**3
    left, right = int(center-width)-4, int(center+width)+4
    incoming = [T(0)]*(right-left+2)
    outgoing = incoming.copy()
    for i in range(left, right):
        z = T(i)
        a = kernel(z, charge+1)[0]
        b = kernel(z, charge)[1]
        src, dst = mass(z, center), mass(z, center+velocity)
        for j in range(3):
            incoming[i-left+2-j] += dst*a[j]
            outgoing[i-left+2-j] += src*b[j]
    assert abs(sum(incoming)-1)+abs(sum(outgoing)-1) < T('1e-118')
    error = sum((a.sqrt()-b.sqrt())**2 for a, b in zip(incoming, outgoing)).sqrt()
    return error*width**2/(n/scale)


def fixed_one():
    # Rotation of Section 5.2, with all residual forward calls charged.
    m = 10000
    d = m*m
    cycles = (m-1)//2
    angle = sum(asin(sqrt(1/(d+2*j))) + asin(sqrt(3/(d+2*j+2))) for j in range(cycles))
    charge = 2*cycles
    increment = 2*asin(sqrt(1/(d+charge)))
    extra = ceil((pi/2-angle)/increment)
    budget = 4*cycles+2*extra+(m-1-charge)
    score = sin(angle+extra*increment)**2*(d-1)/(d+charge)
    assert budget == 22049 and score > .99989
    assert 2+pi/2-(1+sqrt(3))/2 < sqrt(5)
    print("one conjugate:", budget, "calls, joint lower bound", round(score, 8))


if __name__ == "__main__":
    derivative_tests()
    rng = np.random.default_rng(6513)
    cases = [(3, 1, 2, 1, 2), (3, 2, 3, 1, 3), (3, 3, 3, 2, 3),
             (4, 1, 2, 1, 2), (4, 2, 3, 2, 3), (5, 1, 2, 1, 2)]
    for params in cases:
        physical_block(*params, rng)
    print("traceless-tensor circuits:", len(cases))
    with localcontext() as context:
        context.prec = 140
        assert T('0.98') < packet_error(1) < T('0.99')
        assert T('0.024') < packet_error(10**80) < T('0.026')
    print("local packet translations at 140 decimal digits: 2")
    fixed_one()
