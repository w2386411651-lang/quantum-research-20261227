"""614-bit problem. Standalone exact audit. No project imports or floating point."""
from math import comb, prod, lcm
from fractions import Fraction as F
import json

m=307
D=16384
r=(304,306)
LOW=[293242,875760,1446438,1997560,2521677,3011706,3461028,3863583,4213962,4507514,4740557,4911655]
YES=[0,564285,1121475,1664565,2186726,2681395,3142356,3563819,3940498,4267687,4541348,4758293,4917297]
OLD=[293237,875745,1446413,1997526,2521634,3011653,3460967,3863514,4213884,4507424,4740441,4915200]


def K(x):
    return prod(x*x-y*y for y in r)


def bound():
    xs=[F(t*i,D) for t in (-1,1) for i in LOW]
    assert len(set(xs))==len(xs)==24 and max(map(abs,xs))<=303
    b=sum(abs(K(m)/K(x)*prod((m-y)/(x-y) for y in xs if y!=x)) for x in xs)
    assert b<F(999317,10**6)
    return b


def mul(p,u):
    return [b-u*a for a,b in zip(p+[0],[0]+p)]


def candidate(ys,n):
    # Exact interpolation; independent of the rounded coefficients in examples/check.py.
    e=n%2
    poly=[F(0)]*len(ys)
    xs=[F(y,D) for y in ys]
    for x in xs:
        term=[1/abs(x**e*K(x)*prod(x*x-y*y for y in xs if y!=x))]
        for y in xs:
            if y!=x:
                term=mul(term,y*y)
        poly=[a+b for a,b in zip(poly,term)]
    for y in r:
        poly=mul(poly,y*y)
    common=lcm(*(v.denominator for v in poly))
    p=[int(v*common) for v in poly]
    p=[p[(i-e)//2] if (i-e)%2==0 else 0 for i in range(n+1)]
    assert p[-1] and len(p)==n+1
    def f(z):
        return sum(c*z**j for j,c in enumerate(p))
    C=f(m)
    assert C>0 and f(-m)==(-1)**n*C and all(f(t*y)==0 for t in (1,-1) for y in r)
    return p,C,f


def certify(p,C,H):
    # Recompute the power expansion on every interval [l,h] directly.
    # Coefficients of (1+y)^n P((l+h*y)/(1+y)), with common dyadic denominator.
    n=len(p)-1
    pending=[(0,H,1)]
    cells=0
    while pending:
        l,h,d=pending.pop()
        assert d<=2**25 and cells<10000
        a=[p[-1]]
        for j in range(1,n+1):
            a=[l*x+h*z+comb(j,i)*p[n-j]*d**j
               for i,(x,z) in enumerate(zip(a+[0],[0]+a))]
        if all(abs(x)<=comb(n,i)*C*d**n for i,x in enumerate(a)):
            cells+=1
        else:
            pending.extend([(2*l,l+h,2*d),(l+h,2*h,2*d)])
    return cells


def audit():
    b=bound()
    tails=[304,-304,306,-306]
    xs=[F(t*i,D) for t in (-1,1) for i in LOW]+tails
    def weight(x):
        return abs(prod(F(m-y,x-y) for y in xs if y!=x))
    A=sum((weight(y)+weight(-y))**2/(8*comb(614,m-y)) for y in tails)
    assert F(1,4000)<A and A/4000<(1-b)**2
    assert F(367,10**191)<F(1,4000*(2**614-2))<F(368,10**191)
    good,C,f=candidate(YES,28)
    n=certify(good,C,m)
    old,T,g=candidate(OLD,27)
    u=certify(old,T,294)
    assert all(abs(g(j))<=T for j in range(-m,m+1))
    x=F(LOW[-1],D)
    y=abs(g(x))/T
    assert 294<x<303 and y>1
    def pair(t):
        v=t*10**12
        return [v//1,-((-v)//1)]
    return dict(bits=614,minimum=28,scale=10**12,lower_sum=pair(b),old_witness=pair(y),
                coefficient_sq=pair(A),gap_denominator_scaled=4000,
                upper_cells=n,old_cells=u,grid_points=2*m+1)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('requires assertions')
    print(json.dumps(audit()))
