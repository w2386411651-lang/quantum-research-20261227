"""Integer checks for rank.md. No large PSD solution is computed."""
from itertools import combinations
from math import comb, gcd, isqrt
import json


def count(n, r):
    def f(i, j):
        ell = n // gcd(n, i)
        return 0 if j % ell else comb(n//ell, j//ell)
    traces = [f(i,r)-f(i,r-1) for i in range(n)]
    sizes = range(1, min(2*r+1, n)+1, 2)
    d = sum(t*t for t in traces)
    e = sum(f(i,j) for i in range(n) for j in sizes)
    assert d % n == e % n == 0
    return d//n, e//n


def phi(n):
    return sum(gcd(n, i) == 1 for i in range(n))


def alternate(n, r):
    # Count by orbit lengths. The commutant dimension is a signed
    # sum of orbit counts on two aligned circular binary strings.
    def pairs(a,b):
        d = sum(phi(l)*comb(n//l,a//l)*comb(n//l,b//l)
                for l in range(1,n+1) if gcd(n,a,b)%l == 0)
        assert d % n == 0
        return d//n
    return (pairs(r,r)+pairs(r-1,r-1)-2*pairs(r,r-1),
            sum(pairs(j,0) for j in range(1,min(2*r+1,n)+1,2)))


def brute(n, r):
    def subsets(j):
        return [sum(1<<i for i in s) for s in combinations(range(n), j)]
    def rotate(x):
        return ((x<<1) & ((1<<n)-1)) + (x>>(n-1))
    def pairs(a,b):
        seen = set()
        total = 0
        for x0 in subsets(a):
            for y in subsets(b):
                x = x0
                if (x,y) in seen:
                    continue
                total += 1
                while (x,y) not in seen:
                    seen.add((x,y))
                    x, y = rotate(x), rotate(y)
        return total
    return (pairs(r,r)+pairs(r-1,r-1)-2*pairs(r,r-1),
            sum(pairs(j,0) for j in range(1,min(2*r+1,n)+1,2)))


def verify():
    small = 0
    for n in range(2,11):
        for r in range(1,n//2+1):
            assert brute(n,r) == count(n,r) == alternate(n,r)
            small += 1
    n = 124
    steps = []
    for r in (3,4):
        d, e = count(n,r)
        assert (d,e) == alternate(n,r)
        rank = isqrt(d+e)
        assert rank**2 <= d+e < (rank+1)**2
        steps.append(dict(level=r, h=comb(n,r)-comb(n,r-1),
                          commutant=d, odd_orbits=e, rank_bound=rank))
    low = 1 + sum(comb(n-1,r) for r in range(3))
    work = low + sum(step['rank_bound'] for step in steps)
    prefix = sum(comb(n-1,r) for r in range(4))
    silent = 1 + 2*sum(comb(n,r) for r in range(1,5))
    assert [step['rank_bound'] for step in steps] == [36699,882400]
    assert low == 7628 and work == 926727
    assert prefix == 310248 and silent == 19398251
    assert max(work, prefix, (silent+n-1)//n) <= 2**20
    return dict(brute_cases=small, bounds=steps, prefix=prefix, silent=silent,
                low=low, work=work, total_qubits_upper=7+1+(work-1).bit_length())


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
