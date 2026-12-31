"""Certify the last length rule for 2 <= t <= 1,000,000, for k=1.
The analytic width bounds in the manuscript are assumed.
All branch decisions use integers or exact fractions. Python 3.10+.
"""
from fractions import Fraction as Q
from pathlib import Path
import runpy


def atan_bounds(m):
    a=sum((Q((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(32)),Q(0))
    return a,a+Q(1,65*m**65)


def constant(B):
    a,b=atan_bounds(5)
    c,d=atan_bounds(239)
    lo,hi=16*a-4*d,16*b-4*c
    assert 9<lo*lo<hi*hi<10
    A=16*B//(hi*hi)
    assert A==16*B//(lo*lo)
    return A


def main():
    root=Path(__file__).resolve().parent
    exact=runpy.run_path(str(root/'exact.py'))['solve']
    fast=runpy.run_path(str(root/'fast.py'))['bracket']
    B=10**32
    A=constant(B)
    C=B//3
    stop=10**6
    assert (stop**2+1)*stop**2 < B
    exceptions=[]
    # L_t(1) lies strictly between X and X+2/t^2 for X=(A*t^2+C)/B.
    for t in range(2,stop+1):
        q=t*t
        n,r=divmod(A*q+C,B)
        if r*q>9*B and (B-r)*q>2*B:
            continue
        # All possible floors are n or n+1, and length n-1 has D=t
        # in each of the surviving cases (checked exactly).
        assert exact(n-1,1)==(t,t)
        if exact(n,1)==(t,t+1):
            last=n
        else:
            assert exact(n,1)==(t,t)
            last=n+1
        assert exact(last,1)==(t,t+1)
        assert exact(last+1,1)[0]==t+1
        exceptions.append((t,last))
    assert exceptions==[(2,6),(3,14),(4,26),(8,104)]
    for t in (2,3,4,8,31,100,143,227,1000,10000,100000,stop):
        u=(A*t*t+C)//B
        assert fast(u,1)==(t,t+1)
        assert fast(u-1,1)==(t,t)
        assert fast(u+1,1)[0]==t+1
        if t in (143,stop):
            print('t=',t,'last length',u,'previous',fast(u-1,1),'last',fast(u,1))
    print('PASS. Budgets checked',stop-1,'exact fallback rows',exceptions)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
