"""Exact four-leaf and eight-leaf enumeration. No analytic cutoff for E."""
from collections import Counter
import json


def geometry(n, a, b, c):
    left, right = set(range(a)), {(c-i) % (4*n) for i in range(b)}
    both = left & right
    w, t = [0]*n, [0]*n
    for val in list(left)+list(right):
        w[val % n] += 1
    for val in both:
        t[val % n] += 1
    assert all(2 <= x <= 4 for x in w)
    assert all(2*y <= x for x,y in zip(w,t))
    return w, t


def enumerate_rows(n, a, b, c, residue, center=None):
    w,t = geometry(n,a,b,c)
    loss = [int(i == center) for i in range(n)]
    cap = [(-1 if i == center else y if x == 2*y or residue == 1 else 0)
           for i,(x,y) in enumerate(zip(w,t))]
    if sum(cap) < 1:
        return
    u = [0]*n
    groups = [[i] for i in range(n)]
    if center is not None:
        groups = [sorted({(center-i) % n, (center+i) % n}) for i in range(n//2+1)]
        assert all(len({cap[j] for j in g}) == 1 for g in groups)

    def visit(at, left):
        if at < len(groups):
            g = groups[at]
            i = g[0]
            for drop in range(left//len(g)+1):
                value = cap[i]-drop
                if value > 0 and value != t[i]:
                    continue
                if i == center and value % 2 == 0:
                    continue
                for j in g:
                    u[j] = value
                yield from visit(at+1, left-drop*len(g))
            return
        assert sum(u) > 0
        p = [3*x-4*y-2*z for x,y,z in zip(w,u,loss)]
        distance = [0]*n
        mod = 1
        while mod <= n:
            for j in range(mod):
                total = sum(p[j::mod])
                for i in range(j,n,mod):
                    distance[i] += total
            mod *= 2
        # A positive leaf fixes the energy at the entrance to the subtree.
        start = distance[next(i for i in range(n) if u[i] > 0)]
        for i in range(n):
            if i == center:
                continue
            h = start-distance[i]
            if u[i] > 0 and h != 0:
                return
            if t[i] and h < 0:
                return
            if not t[i] and u[i] == 0 and (h+2*residue-2) % 3:
                return
        yield (sum(w),sum(t),sum(u),start), tuple(u)
    yield from visit(0,sum(cap)-1)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    rows = Counter()
    regular = special = 0
    for a in range(4,9):
        for b in range(4,9):
            if abs(a-b)>1:
                continue
            for c in range(16):
                for r in range(3):
                    regular += 1
                    for row,u in enumerate_rows(4,a,b,c,r):
                        rows[row] += 1
                        assert a == b and row[1] == row[2] and min(u) >= 0
    print("regular", regular, sorted(rows.items()))
    assert set(rows) == {(8,2,2,26),(8,4,4,14),(12,4,4,35),
                         (16,4,4,56),(16,8,8,28)}
    for a in range(8,17):
        for l in range(a):
            for r in range(3):
                special += 1
                assert not list(enumerate_rows(8,a,a,2*l,r,l % 8)), (a,l,r)
    print("central",special,"none")


if __name__ == "__main__":
    main()
