"""Certified interval solver for the 0-or-k exact quantum query counts.

All bounds are directed integer operations with an implicit dyadic denominator.
For unresolved signs, solve() falls back to the independent Sturm procedure.
Run 'python fast.py n k' or 'python fast.py' for examples. Python 3.10+.
"""
from math import isqrt
from pathlib import Path
import runpy
import sys


def ceildiv(a,b):
    return -((-a)//b)


def box(num,den,B):
    return num*B//den,ceildiv(num*B,den)


def times(x,y,B):
    terms = [u*v for u in x for v in y]
    return min(terms)//B,ceildiv(max(terms),B)


def twice_minus(x,y,B):
    # Used only for true Chebyshev values, which lie in [-1,1].
    return max(-B,2*x[0]-y[1]),min(B,2*x[1]-y[0])


def pair(t,x,B):
    """Enclosures of T_t and T_(t+1) on the input interval x/B."""
    assert -B<=x[0]<=x[1]<=B
    one = B,B
    a,b = one,x
    for digit in bin(t)[2:]:
        c = twice_minus(times(a,b,B),x,B)
        if digit=='0':
            a,b = twice_minus(times(a,a,B),one,B),c
        else:
            a,b = c,twice_minus(times(b,b,B),one,B)
    return a,b


def bracket(n,k,bits=128):
    """Return certified D,S or None if more accuracy is required."""
    if not 1<=k<=n:
        raise ValueError('expected 1 <= k <= n')
    if 2*k>=n:
        return 1, (1 if k==n or (n>=3 and k==n-1) else 2)
    if 4*k>=n:
        return 2,2
    B=1<<bits
    c=box(n-2*k,n,B)
    # t is the first nonpositive cos(2t alpha).
    # Up through ceil(sqrt(n/k)) the argument is below 3pi/2.
    a,b = 1, isqrt((n-1)//k)+1
    while b-a>1:
        j=(a+b)//2
        v,_=pair(j,c,B)
        if v[0]>0:
            a=j
        elif v[1]<=0:
            b=j
        else:
            return None
    t=b
    u,v=pair(t-1,c,B)
    if u[1]+v[1]<=0:
        return t,t
    if u[0]+v[0]<=0:
        return None

    # y=sin(eta) solves (n-k)y-k T_t(1-2 y^2)=0.
    # On [0,1/t] this left side is increasing with slope >= n-k.
    lo,hi=0,ceildiv(B,t)
    for _ in range(bits+1):
        if hi-lo<=1:
            break
        m=(lo+hi)//2
        z=(B-ceildiv(2*m*m,B), B-2*m*m//B)
        l,h=pair(t,z,B)[0]
        fmin,fmax=(n-k)*m-k*h,(n-k)*m-k*l
        if fmin>=0:
            hi=m
        elif fmax<=0:
            lo=m
        else:
            lo,hi=max(lo,m-ceildiv(fmax,n-k)),min(hi,m+ceildiv(-fmin,n-k))
            break
    assert 0<=lo<=hi
    # The sign we need at the unique minimum is
    # n*k T_t(1-2p-2(1-p)y^2)^2 + (n-k)^2 y^2 - k^2.
    low=((n-2*k)*B*B-2*(n-k)*hi**2)//(n*B)
    high=ceildiv((n-2*k)*B*B-2*(n-k)*lo**2,n*B)
    if not -B<=low<=high<=B:
        return None
    T=pair(t,(low,high),B)[0]
    A=times(T,T,B)
    fmin=n*k*A[0]*B+(n-k)**2*lo**2-k*k*B*B
    fmax=n*k*A[1]*B+(n-k)**2*hi**2-k*k*B*B
    if fmin>=0:
        return t,t
    if fmax<0:
        return t,t+1
    return None


def solve(n,k):
    for bits in (128,256,512,1024):
        answer=bracket(n,k,bits)
        if answer is not None:
            return answer
    return runpy.run_path(str(Path(__file__).with_name('exact.py')))['solve'](n,k)


if __name__=='__main__':
    inputs=[tuple(map(int,sys.argv[1:]))] if len(sys.argv)>1 else [
        (6,1),(13,1),(14,1),(232,1),(233,1),(33151,1),
        (83536,1),(1_000_000_000_000,1),(12,11)]
    for n,k in inputs:
        d,s=solve(n,k)
        print(f'n={n} k={k} D={d} S={s}')
