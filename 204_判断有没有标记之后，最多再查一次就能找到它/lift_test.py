"""Numerical coefficient-space test of the one-extra-query conversion.

Run with Python 3.10+ and the standard library.  The two virtual fixed bits
are represented by the weight of their n-bit virtual instance. The physical
pair encoding of individual inputs is outside the scope of this test.
"""
from math import fsum, sqrt
from random import Random


def dot(u, v):
    return fsum(a*b for a, b in zip(u, v, strict=True))


def add(x, v, a):
    for i, b in enumerate(v):
        x[i] += a*b


def frame(rng, d):
    """Orthonormal columns of a random real change of frame."""
    basis = []
    for _ in range(d):
        x = [rng.gauss(0, 1) for _ in range(d)]
        for _ in range(2):
            for b in basis:
                add(x, b, -dot(x, b))
        length = sqrt(dot(x, x))
        basis.append([a/length for a in x])
    return basis


def make_step(n, dims, rng, i):
    # At each level, incoming partners, outgoing partners and idle directions
    # are disjoint parts of a single frame. The last odd level has no partner.
    F = [frame(rng, d) for d in dims]
    rank = [1 + i % 2]
    for j in range(1, len(dims)):
        rank.append(0 if 2*j == n else rng.randint(1, 2))
    L = [f[k:k+r] for f, k, r in zip(F, [0]+rank[:-1], rank, strict=True)]
    R = [F[j+1][:r] if j+1 < len(F) else [] for j, r in enumerate(rank)]
    idle = F[0][rank[0]:]
    assert 0 < sum(v[0]**2 for v in L[0]) < 1
    # Columns of the completed first matching, with partner labels (old, E).
    B = []
    for k in range(dims[0]):
        old, aux = [0.0]*dims[1], [0.0]*dims[0]
        for x, y in zip(L[0], R[0], strict=True):
            add(old, y, x[k])
        for x in idle:
            add(aux, x, -x[k])
        B.append((old, aux))
    return L, R, idle, B


def coefficients(n, w, j):
    return ((n-2*w)/(n-2*j), 2*sqrt((w-j)*(n-w-j))/(n-2*j))


def ordinary(state, step, n, w, first, fault=None):
    """Original rotations, optionally starting above the first edge."""
    L, R, _, _ = step
    top = min(w, n-w)
    for j in range(first, top+1):
        if not L[j]:
            continue
        c, s = coefficients(n, w, j)
        for k, v in enumerate(L[j]):
            x = dot(state[j], v)
            if j == top:
                # Including the singleton unused address when n is odd.
                if fault != "skip odd top" or n != 2*j+1:
                    add(state[j], v, (c-1)*x)
            else:
                u = R[j][k]
                y = dot(state[j+1], u)
                add(state[j], v, (c-1)*x - s*y)
                add(state[j+1], u, s*x + (c-1)*y)


def template(x, registers, n, w, fault):
    """Physical J, reflected layer-one edge, J transpose and free signs."""
    # J is the Householder reflection sending b to the required column.
    v = [1-sqrt(1-2/n), -1/sqrt(n), -1/sqrt(n)]
    xyz = [x, registers[0], registers[1]]
    add(xyz, v, -2*dot(xyz, v)/dot(v, v))
    c, s = coefficients(n, w, 1) if n > 2 else (1, 0)
    if fault == "wrong upper endpoint" and w == n-1:
        c = 1
    q = registers[2]
    xyz[0], q = c*xyz[0]+s*q, s*xyz[0]-c*q
    xyz[2] *= -1
    add(xyz, v, -2*dot(xyz, v)/dot(v, v))
    registers[:] = [-xyz[1], -xyz[2], -q]
    return xyz[0]


def lifted(main, duplicate, reserves, step, n, w, fault):
    # Only a scalar survives in main[0]. The E labels are duplicate[0].
    _, _, idle, B = step
    c, s = coefficients(n, w, 0)
    if w in (0, n):
        main[0][0] *= c
        return
    ordinary(main, step, n, w, 1, fault)
    ordinary(duplicate, step, n, w, 0, fault)
    for i, (u, v) in enumerate(B):
        x = dot(main[1], u) + dot(duplicate[0], v)
        if i == 0:
            e = main[0][0]
            main[0][0] = c*e-s*x
            y = s*e+c*x
        else:
            y = template(x, reserves[i-1], n, w, fault)
        add(main[1], u, y-x)
        add(duplicate[0], v, y-x)
    if fault != "skip idle sign":
        for v in idle:
            add(duplicate[0], v, -2*dot(duplicate[0], v))


def readout_miss(x, y, n, w, fault):
    """Decode the e and E e sector into addresses, then count unmarked mass.

    Every other label already carries a differing pair, so that one query
    succeeds there with certainty. At w=0 this counts the no-hit outcome.
    """
    p = w/n
    if fault == "reverse address sign":
        y = -y
    addresses = []
    for i in range(n):
        z = (p-int(i < w))/sqrt(n*p*(1-p)) if 0 < w < n else 0
        addresses.append(x/sqrt(n) + y*z)
    assert abs(dot(addresses, addresses)-x*x-y*y) < 1e-10
    return dot(addresses[w:], addresses[w:])


def run(n, w, dims, steps, fault):
    original = [[0.0]*d for d in dims]
    duplicate = [[0.0]*d for d in dims]
    main = [[0.0]] + [[0.0]*d for d in dims[1:]]
    reserves = [[0.0]*3 for _ in range(dims[0]-1)]
    original[0][0] = main[0][0] = 1.0
    worst = 0.0
    for step in steps:
        ordinary(original, step, n, w, 0)
        lifted(main, duplicate, reserves, step, n, w, fault)
        assert abs(fsum(dot(x, x) for x in original)-1) < 1e-10
        assert abs(fsum(dot(x, x) for x in main+duplicate+reserves)-1) < 1e-10
        x, y, f = main[0][0], duplicate[0][0], original[0][0]
        if fault is None:
            a, b = sqrt(1-w/n), sqrt(w/n)
            assert abs(a*x+b*y-a*f) < 1e-10
        miss = readout_miss(x, y, n, w, fault)
        worst = max(worst, abs(miss-(1-w/n)*f*f))
    return worst


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    rng = Random(1729)
    faults = [None, "skip idle sign", "reverse address sign",
              "wrong upper endpoint", "skip odd top"]
    errors = dict.fromkeys(faults, 0.0)
    tests = 0
    for n in range(2, 10):
        dims = [3]+[5]*(n//2)
        for length in (4, 2*n+1, 13):
            steps = [make_step(n, dims, rng, i) for i in range(length)]
            for w in range(n+1):
                tests += length
                for fault in faults:
                    errors[fault] = max(errors[fault], run(n, w, dims, steps, fault))
    assert errors[None] < 1e-10
    assert all(errors[f] > 1e-6 for f in faults[1:])
    print(f"PASS: {tests} weight/prefix cases, n=2..9, max error {errors[None]:.3g}")
    for fault in faults[1:]:
        print(f"Negative control ({fault}): max discrepancy {errors[fault]:.3g}")
