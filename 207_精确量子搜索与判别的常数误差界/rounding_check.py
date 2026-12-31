"""Exact deterministic count rounding and ordered second variation. Python 3.10+."""
from fractions import Fraction as Q
from math import ceil, floor
from random import Random


def dependence(columns):
    """Eliminate columns, carrying their coordinates in the original list."""
    basis = {}
    for j, col in enumerate(columns):
        row = list(map(Q, col)) + [Q(i == j) for i in range(len(columns))]
        for k in range(len(col)):
            if not row[k]:
                continue
            if k not in basis:
                basis[k] = [x / row[k] for x in row]
                break
            row = [x - row[k]*y for x, y in zip(row, basis[k])]
        else:
            return row[len(col):]
    return None


def rounded(v, counts):
    assert sum(counts).denominator == 1 and all(x[0] == 1 for x in v)
    f = [x - floor(x) for x in counts]
    live = []
    for i in range(len(v)):
        if not f[i]:
            continue
        live.append(i)
        a = dependence([v[j] for j in live])
        if a is not None:
            assert all(sum(u*v[j][k] for j, u in zip(live, a)) == 0
                       for k in range(len(v[0])))
            step = min(((1 if u > 0 else 0) - f[j])/u
                       for j, u in zip(live, a) if u)
            for j, u in zip(live, a):
                f[j] += step*u
                assert 0 <= f[j] <= 1
            live = [j for j in live if 0 < f[j] < 1]
    assert dependence([v[j] for j in live]) is None
    left = sum((f[j] for j in live), Q())
    assert left.denominator == 1
    for k, j in enumerate(live):
        f[j] = Q(k < left)
    return [floor(x) + int(y) for x, y in zip(counts, f)], len(live)


def check(v, counts):
    r, live = rounded(v, counts)
    assert sum(r) == sum(counts)
    rank = 1 if len(set(v)) == 1 else 2
    if rank == 2:
        p, q = list(dict.fromkeys(v))[:2]
        if any(dependence([p, q, x]) is None for x in v):
            rank = 3
    bound = rank**2 * max(sum(t*t for t in x) for x in v)
    time = a = b = area = second = Q()
    for (_, u, w), x, y in zip(v, counts, r):
        assert y in (floor(x), ceil(x))
        e = y - x
        # B = u J01 + w J12 with Jij e_i = e_j, later factors on left.
        # Track the (2,0) second coefficient of exp(h e B) times the prefix.
        second += e*w*a + e*e*u*w/2
        area += e*(a*w - b*u)
        time, a, b = time + e, a + e*u, b + e*w
        assert time*time + a*a + b*b <= bound
        assert 2*second == a*b + area
    assert time == 0
    return live, area


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    rng = Random(314159)
    p, q, z = (1, 1, 0), (1, 0, 1), (1, 0, 0)
    assert check([p, q, z], [Q(1, 3)]*3) == (3, Q(-2, 9))
    pools = [[p], [p, q, (1, 2, -1)], [p, q, z, (1, -2, 3), p]]
    seen = set()
    for i in range(120):
        v = [rng.choice(pools[i % 3]) for _ in range(80)]
        c = [Q(rng.randrange(60), 13) for _ in v]
        c[-1] += ceil(sum(c)) - sum(c)
        seen.add(check(v, c)[0])
    assert seen == {0, 2, 3}
    print("PASS: 121 schedules, ranks 1-3, prefix bounds and ordered area sign")
