"""Exact checks of the varying-address basis and cancellation in construction.md.

This is an independent integer derivation from the sign matrices in maps.py.
The normalization parameter is symbolic. No floating point bases are used.
"""
from itertools import combinations
from pathlib import Path
import json
import runpy

hadamard = runpy.run_path(str(Path(__file__).with_name("maps.py")))["hadamard"]


def dot(a, b):
    assert len(a) == len(b)
    return sum(x*y for x, y in zip(a, b))


def column(H, i, a):
    """U+t V with normalization sqrt(s*a*(a+1)) removed and E1 scaled by l."""
    s = len(H)
    v = [sum(H[i][j]*H[p][j] for j in range(a))-a*H[i][a]*H[p][a]
         for p in range(s)]
    assert v[i] == 0
    c = sum(v)
    return v + [-c], [c*(p != i) for p in range(s)] + [-(s-1)*c]


def normalization(rows, s):
    # The difference in l times the Gram entry factors as
    # c_a*c_b*(1 + 2*(l+s-1)*t + (s-1)*(l+s-1)*t^2).
    # Check all coefficients in l and t, including the original Gram.
    count = 0
    for a, (v, d) in enumerate(rows, 1):
        for b, (w, e) in enumerate(rows, 1):
            cc = v[-1]*w[-1]
            assert dot(v[:-1], w[:-1]) == s*a*(a+1)*(a == b)
            assert dot(d[:-1], w[:-1])+dot(e[:-1], v[:-1]) == 2*cc
            assert dot(d[:-1], e[:-1]) == (s-1)*cc
            assert d[-1]*w[-1]+e[-1]*v[-1] == 2*(s-1)*cc
            assert d[-1]*e[-1] == (s-1)**2*cc
            count += 1
    return count


def cancellation(bases, s):
    # Each off-diagonal entry of the antisymmetric part has three
    # integer coefficients. The omitted coordinates are zero padded.
    count = 0
    for a, b in combinations(range(s-1), 2):
        for p, q in combinations(range(s+1), 2):
            k0 = k1 = k2 = 0
            for rows in bases:
                v, d = rows[a]
                w, e = rows[b]
                k0 += v[p]*w[q]-v[q]*w[p]
                k1 += v[p]*e[q]+d[p]*w[q]-v[q]*e[p]-d[q]*w[p]
                k2 += d[p]*e[q]-d[q]*e[p]
            assert (k0, k1, k2) == (0, 0, 0), (s, a, b, p, q)
            count += 3
    return count


def check(s):
    H = hadamard(s)
    assert len(H) == s
    assert all(len(row) == s and row[0] == 1 and set(row) <= {1, -1} for row in H)
    for i, row in enumerate(H):
        for j, other in enumerate(H):
            assert dot(row, other) == s*(i == j)
    bases = [[column(H, i, a) for a in range(1, s)] for i in range(s)]
    pairs = sum(normalization(rows, s) for rows in bases)
    coeffs = cancellation(bases, s)
    assert pairs == s*(s-1)**2
    assert coeffs == 3*((s-1)*(s-2)//2)*(s*(s+1)//2)
    return dict(size=s, gram_pairs=pairs, cross_coefficients=coeffs)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    records = [check(s) for s in (4, 12, 16)]
    pairs = sum(r["gram_pairs"] for r in records)
    coeffs = sum(r["cross_coefficients"] for r in records)
    assert pairs == 5088 and coeffs == 55800
    print(json.dumps(dict(gram_pairs=pairs, cross_coefficients=coeffs, groups=records,
                          exact_integers=True), sort_keys=True))


if __name__ == "__main__":
    main()
