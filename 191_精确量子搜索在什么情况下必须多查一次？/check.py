"""Exact interpolation obstructions for search with at most two marks.

Usage: python -I -S -B check.py [contacts.json]
Only the standard library is used. P is the common scale for one-sided
rounding. No trust in the numerical optimizer or floating-point arithmetic.
"""
from fractions import Fraction as F
from math import isqrt, prod
from pathlib import Path
import json
import sys

P = 10**40
HERE = Path(__file__).resolve().parent


def ceil_ratio(a, b):
    assert b != 0
    return -((-a) // b)


def at_six():
    n = 6
    x, y = (5, 10), (1, 5)
    c = [F(2 * x[1-i], (v-1) * (v-2) * (x[1-i]-v))
         for i, v in enumerate(x)]
    a = 2 * prod(F(v, v-1) for v in x)
    b = prod(F(v, v-2) for v in x)
    Y = sum(y)
    Z = -sum(F(v*u, n-v) for v, u in zip(x, y))
    W = sum(v*v/u for v, u in zip(c, y))
    assert 2 < x[0] <= n-1 and x[1] > n and Z >= Y > 0
    r = a / (2*b)
    p = 4*b*b*(1-Y/Z)/n
    q = 4*b*b*(Y/Z)/(n-2)**2
    gap = 1 + p*q*r*r/(p+q) - q/2 - Y*W
    assert gap == F(683, 12960) > 0
    return gap


def general(item, t, D):
    """Return a certified lower bound for the surplus of the obstruction."""
    n, x, u = item['n'], item['nodes'], item['u']
    assert type(n) == type(u) == int and n >= 4 and u > 0
    assert len(x) == t-1 and t >= 4 and all(type(v) == int for v in x)
    assert x[0] > 2*D and all(v < w for v, w in zip(x, x[1:]))
    N = n*D
    # Exactly one negative direction in each of layers one and two.
    assert x[-3] < N-D < x[-2] < N < x[-1]
    product = prod(x)
    b_upper = ceil_ratio(P*product, prod(v-2*D for v in x))
    # z_i=x[i]/D, |c_i|=num/den, y_i=yi/P.
    Y = W_upper = T_upper = inner_upper = 0
    for v in x:
        num = 2*D*D*(product//v)
        den = (v-D)*(v-2*D)*prod(abs(w-v) for w in x if w != v)
        if v < N:
            # Floor P*|c_i|/sqrt(1 + (u/D)/(n-z_i)).
            yi = isqrt((P*num)**2*(N-v)//(den*den*(N-v+u)))
            inner_upper += ceil_ratio(yi*D, N-v)
        else:
            # Round last y up to enforce sum_i y_i/(n-z_i) <= 0.
            yi = ceil_ratio((v-N)*inner_upper, D)
        assert yi > 0
        Y += yi
        W_upper += ceil_ratio((P*num)**2, den*den*yi)
        T_upper += ceil_ratio(yi*v*(v-D), (N-v)*(N-D-v))
    assert T_upper < 0
    # Z >= Y. Drop the nonnegative term, and upper-bound Y/Z by 1.
    error = 2 * F(b_upper, P)**2 * (1 - F(Y, T_upper)) / (n-2)**2
    gap = 1 - error - F(Y*W_upper, P*P)
    assert gap > 0, (t, n)
    return gap


def check(path):
    data = json.loads(Path(path).read_bytes())
    D = data['Z']
    assert type(D) == int and D > 0
    rows = data['rows']
    assert [item['t'] for item in rows] == list(range(3, 129))
    checked = {}
    margins = {}
    for row in rows:
        if 'restrict' not in row:
            continue
        item = row['restrict']
        t, n = row['t'], item['n']
        assert type(t) == type(n) == int and n == row['upper']['n'] + 1
        if t == 3:
            assert n == 6
            margins[t] = at_six()
        else:
            margins[t] = general(item, t, D)
        checked[t] = n
    assert len(checked) == 112 and checked[3] == 6
    least = min(margins, key=margins.get)
    lower = (10**9*margins[least])//1
    print('PASS. Interpolation excludes all algorithms for', len(checked),
          'budget/length pairs. Minimum certified surplus >=',
          lower, 'times 10^-9 at t =', least, 'n =', checked[least])
    return checked


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    if len(sys.argv) > 2:
        raise SystemExit('Usage: python check.py [contacts.json]')
    path = HERE/'contacts.json'
    if len(sys.argv) == 2:
        path = Path(sys.argv[1])
    check(path)
