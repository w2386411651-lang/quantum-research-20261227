"""Exact single-weight query counts from the angular threshold. Python 3.10+.

Run without arguments for self-tests, or use 'python exact.py n k'.
Use small query counts. The Sturm computations can grow expensive.
"""
from fractions import Fraction as Q
from itertools import zip_longest
from math import gcd
import sys


# Polynomials have integer coefficients in ascending order. Zero is ().
def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return tuple(p)


def primitive(p):
    p = trim(p)
    g = gcd(*p)
    return tuple(a//g for a in p)


def combine(a, p, b, q):
    return trim(a*x+b*y for x, y in zip_longest(p, q, fillvalue=0))


def mul(p, q):
    out = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return trim(out)


def cheb(t, p, n=1):
    """Return n**t times T_t(p/n) for t >= 1."""
    a, b = (1,), p
    for _ in range(1, t):
        a, b = b, combine(2, mul(p, b), -n*n, a)
    return b


def sign(p, x):
    """Sign at a rational x, using integer Horner evaluation."""
    a, b = x.numerator, x.denominator
    value, power = 0, 1
    for c in reversed(p):
        value = a*value+c*power
        power *= b
    return (value > 0)-(value < 0)


def chain(p, q=None):
    """Signed Sturm remainders. The last polynomial is a gcd up to scale."""
    p = primitive(p)
    if q is None:
        q = tuple(i*p[i] for i in range(1, len(p)))
    q = primitive(q)
    seq = [p]
    while q:
        seq.append(q)
        while len(p) >= len(q):
            # A positive multiple of one long-division step preserves signs.
            d = gcd(p[-1], q[-1])
            c = p[-1]//d if q[-1] > 0 else -p[-1]//d
            p = combine(abs(q[-1])//d, p, -c, (0,)*(len(p)-len(q))+q)
        p, q = q, primitive(-a for a in p)
    return seq


def variations(seq, x):
    signs = [s for p in seq if (s := sign(p, x))]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def nonnegative(f, b, t):
    """Test f >= 0 up to the first root x0 of b=T_t(1-2x), t >= 2."""
    f = trim(f)
    if not f:
        return True
    while f[0] == 0:
        f = f[1:]                 # Drop powers of x on the positive interval.
    if f[0] < 0:
        return False
    # x0=sin(pi/(4t))**2 is inside (0,1/t**2). The next root is
    # sin(3pi/(4t))**2 >= (3/(2t))**2, so b has one simple root here.
    lo, hi = Q(0), Q(1, t*t)
    common = chain(f, b)[-1]
    shared = int(sign(common, lo) != sign(common, hi))
    seq = chain(f)
    while True:
        if sign(f, lo) and sign(f, hi):
            inside = variations(seq, lo)-variations(seq, hi)
            if inside == shared:
                break             # No other f root remains in this bracket.
        mid = (lo+hi)/2
        s = sign(b, mid)
        if s > 0:
            lo = mid
        elif s < 0:
            hi = mid
        else:
            lo, hi = (lo+mid)/2, (hi+mid)/2
    # Roots of odd multiplicity in (0,lo) are exactly the sign changes.
    # Replacing f by gcd(f,f') decreases every root multiplicity by one.
    odd, factor = 0, 1
    while len(seq[0]) > 1:
        odd += factor*(variations(seq, 0)-variations(seq, lo))
        factor = -factor
        seq = chain(seq[-1])
    return odd == 0


def solve(n, k):
    """Return (D,S) for the promise that the weight equals 0 or k."""
    if not 1 <= k <= n:
        raise ValueError("expected 1 <= k <= n")
    if 2*k >= n:
        return 1, 1 if k == n or (n >= 3 and k == n-1) else 2
    d = gcd(n, k)
    n, k = n//d, k//d
    # v=n**t cos(2t alpha). Stop at the first nonpositive value.
    c = n-2*k
    t, u, v = 1, 1, c
    while v > 0:
        t, u, v = t+1, v, 2*c*v-n*n*u
    if v+n*u <= 0:               # cos((2t-1)alpha) <= 0
        return t, t
    # x=sin(eta)**2. Here cos(2t omega)<=0 and sin(2t eta)>=0.
    # Squaring is equivalent. Multiply by n**(2t) to clear denominators.
    a = cheb(t, (c, -2*(n-k)), n)
    b = cheb(t, (1, -2))
    f = combine(1, mul(a, a), k*n**(2*t-1), combine(1, mul(b, b), -1, (1,)))
    return t, t if nonnegative(f, b, t) else t+1


def self_test():
    b = cheb(2, (1, -2))
    u = (-1, 10)                  # A root at 1/10, before the endpoint.
    assert nonnegative(mul(b, mul(u, u)), b, 2)
    assert not nonnegative(mul(b, (1, -10)), b, 2)
    assert not nonnegative(mul((1, -10), (1, -12)), b, 2)
    assert not nonnegative((0, -1), b, 2)
    assert nonnegative((0, 1), b, 2)
    for n, k, expected in [(1, 1, (1, 1)), (2, 1, (1, 2)),
                           (3, 2, (1, 1)), (6, 4, (1, 2)),
                           (4, 1, (2, 2)), (3, 1, (2, 2)),
                           (5, 1, (2, 2)), (6, 1, (2, 3)),
                           (7, 1, (3, 3)), (14, 2, (3, 3)),
                           (13, 1, (3, 3)), (14, 1, (3, 4)),
                           (232, 1, (12, 12)), (233, 1, (12, 13))]:
        assert solve(n, k) == expected
    print("PASS: exact root and query-count tests")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        if not __debug__:
            raise SystemExit("Run without -O for self-tests.")
        self_test()
    else:
        n, k = map(int, sys.argv[1:])
        d, s = solve(n, k)
        print(f"n={n} k={k} D={d} S={s}")
