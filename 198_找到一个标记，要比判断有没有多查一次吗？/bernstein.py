"""Independent integer check of the positive address constructions.

Run python bernstein.py for the default sample, python bernstein.py 128 for
one budget or python bernstein.py all for all 126 budgets (slower).
No imports from the other checkers. No floating point or interval arithmetic.
"""
from pathlib import Path
from math import prod, factorial
import json, sys


def mul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def add(p, q):
    assert len(p) == len(q)
    return [x+y for x, y in zip(p, q)]


def split(v):
    # de Casteljau at 1/2, both children scaled by 2**degree.
    left, right = [], []
    while v:
        left.append(v[0] << (len(v)-1))
        right.append(v[-1] << (len(v)-1))
        v = [a+b for a, b in zip(v, v[1:])]
    return left, right[::-1]


def verify(v, depth=0):
    if min(v) > 0:
        return 1
    assert depth < 60 and v[0] > 0 and v[-1] > 0
    l, r = split(v)
    return verify(l, depth+1) + verify(r, depth+1)


def check(item, t, B, Z):
    n = item['n']
    nodes = item['nodes']
    assert type(n) == int and n >= 4 and len(nodes) == t-1
    assert all(type(z) == int and z > 2*Z for z in nodes)

    def pol(key):
        # h = product(z_i - Z*x), p = sum a_i*z_i*h/(z_i-Z*x).
        # Multiply the sum by 2g(x) = (1-x)(2-x).
        h, p = [1], [0]
        assert len(item[key]) == len(nodes)
        for z, a in zip(nodes, item[key]):
            assert type(a) == int
            p = add(mul(p, [z, -Z]), [z*a*k for k in h]+[0])
            h = mul(h, [z, -Z])
        assert p[-1] == 0
        return mul(p[:-1], [2, -3, 1])

    p, b = pol('alpha'), pol('beta')
    den = 2*prod(nodes)*B
    assert p[0] == den and b[0] == 0
    # F = (n*den^2 - n*p^2 - (n-x)*b^2)/x.
    f = mul([-n, 0], mul(p, p))
    f[0] += n*den**2
    f = add(f, mul([-n, 1], mul(b, b)))
    assert f[0] == 0
    f = f[1:]
    m = len(f)-1
    assert m == 2*t
    # Put x=k*y/(1-y), k=+/-n, and multiply by (1-y)^m.
    # The Bernstein coefficients times m! are f_i*k^i*i!*(m-i)!.
    return [verify([v*k**i*factorial(i)*factorial(m-i)
                    for i, v in enumerate(f)]) for k in (-n, n)]


def main(args):
    data = json.loads(Path(__file__).with_name('contacts.json').read_bytes())
    B, Z = data['B'], data['Z']
    assert type(B) == type(Z) == int and min(B, Z) > 0
    rows = data['rows']
    assert len(rows) == 126
    if not args:
        budgets = list(range(3, 23)) + [25, 30, 35, 40]
    elif args == ['all']:
        budgets = range(3, 129)
    else:
        budgets = list(map(int, args))
    for t in budgets:
        assert 3 <= t <= 128 and rows[t-3]['t'] == t
        neg, pos = check(rows[t-3]['upper'], t, B, Z)
        print('PASS. Budget', t, 'negative and positive pieces', neg, pos, flush=True)
    print('PASS. Bernstein certificates', len(budgets))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main(sys.argv[1:])
