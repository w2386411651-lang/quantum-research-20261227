"""Alternation certificates, integer arithmetic. Python 3.12, offline."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import runpy
import json

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
helpers = runpy.run_path(str(Path(__file__).resolve().parent / 'finite' / 'check.py'))
direct = helpers['direct_value']
# Increase the direct recurrence precision for q up to 140.
Z = 1 << 320
direct.__globals__['Z'] = Z
helpers['direct_cos'].cache_clear()


def finite(t):
    m = t*t
    lo, hi = (t+1)//2, 7*t//8
    groups = (range(m-t//20, m+1), range(m-41*t//20, m-(39*t+19)//20+1))
    assert all(groups)
    calls = 0
    samples = {}
    # direct returns an integer enclosure divided by Z of 2*F(m-k)^2 - 1.
    prev, _ = direct(lo-1,m,1,1)
    for q in range(lo,hi+1):
        a,b = direct(q,m,1,1)
        assert -Z < a <= b < min(prev,0)
        prev = a
        for group, odd in zip(groups, (True, False)):
            for k in group:
                l,h = direct(q,m,1,k)
                assert l<=h
                if q%2 == odd:
                    assert h<a
                else:
                    assert l>b
                calls+=1
        if q in (lo,lo+1,hi-1,hi):
            # floor(10^12 * single-layer error), rigorously determined
            x = (a+Z)*10**12//(2*Z)
            assert x == (b+Z)*10**12//(2*Z)
            samples[str(q)] = x
    return dict(t=t, first=lo,last=hi, switches=hi-lo, checks=calls,
                error_floor_1e12=samples)


def intervals(lam):
    """Forbidden windows as (lower, upper, lower_closed); upper is open."""
    lam = F(lam)
    j = 1
    out = []
    while (2*j-1)**2 < lam:
        a,b = 2*j-1,2*j+1
        high = (lam-a*a)/(4*(lam+a))
        low = (lam-b*b)/(4*(lam-b)) if lam > b*b else F()
        assert 0<=low<high<F(1,4)
        if out:
            assert high < out[-1][0]
        out.append((low,high,lam < b*b))
        j+=1
    return out[::-1]


def test(lam,d):
    """Does a second layer force a strictly larger asymptotic constant?"""
    p2 = lam*(F(1,4)-d)+d*d
    j = isqrt(p2.numerator//p2.denominator)
    b = F(1,2)-d
    return any((u-b)**2 < p2 < (u+b)**2 for u in (j,j+1) if u>0)


def phase_check():
    count = 0
    for lam in sorted({F(i,j) for j in (1,2,7) for i in range(j+1,400)}):
        windows = intervals(lam)
        points = sorted({F(),F(1,4),*(x for pair in windows for x in pair[:2])})
        probes = points[:-1]+[(a+b)/2 for a,b in zip(points,points[1:])]
        for d in probes:
            check = any(l<d<h or (closed and d==l) for l,h,closed in windows)
            assert test(lam,d)==check
            count+=1
    examples = [F(),F(1,8),F(1,6),F(9,40)]
    order=[]
    for d in examples:
        p,q = test(16,d),test(25,d)
        assert p!=q
        order.append(16 if p else 25)
    assert order==[16,25,16,25]
    return dict(probes=count, harder=order)


def witnesses(n):
    prev = F()
    total = 0
    for j in range(n//4,(n+4)//5-1,-1):
        for r,other in [(n,n+2),(n+2,n)]:
            d=F(1,4)-F(j*j,r*r)
            assert prev < d < F(1,4)
            assert test(r*r,d) and not test(other*other,d)
            prev=d
            total+=1
    return total-1




def classical():
    """Direct hypergeometric probabilities for all weights and budgets."""
    from math import comb
    tests = 0
    for n in range(2,101):
        for q in range(2,n+1):
            all_same = [comb(k,q)+comb(n-k,q) for k in range(1,n//2+1)]
            assert max(all_same)==all_same[0]
            assert all_same[0]*n==(n-q)*comb(n,q)
            tests+=len(all_same)
    return tests

if __name__=='__main__':
    rows=[finite(t) for t in (20,32,64,80,100,120,160)]
    print(json.dumps(dict(classical=classical(),rows=rows,phase=phase_check(),switches={
            str(n):witnesses(n) for n in [100,101,147,1000,10000]})))
