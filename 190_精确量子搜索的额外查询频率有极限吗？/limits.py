"""Interval certificate for the asymptotic constants in second.tex.
The companion certificates in first/ must be validated separately.
"""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'first'))
from fixed import I,C,F,S,radius,box
from enclose import CENTER, B, defect, mm, mv, norm
from quadrature import periods


def inside(value,lo,hi):
    assert I(lo).hi<value.lo<=value.hi<I(hi).lo,value


def constants():
    v=[x+radius(F(1,10**35)) for x in CENTER]
    h,a,c,d=v
    _,J,f0=periods(v)
    R1=defect(mm(B,J))
    rhs=[-x for x in mv(B,f0)]
    assert norm(R1)<S//10**7 and max(x.mag() for x in rhs)<2*S
    dp=[box(-3,3)]*4
    for _ in range(7):
        dp=[x+y for x,y in zip(rhs,mv(R1,dp))]
    R=lambda x:(x-c)*(x-c)+d*d
    g=lambda x:(1-x)*(2-x)/2 if type(x)!=C else (1-x)*(2-x)*I('.5')
    R0=R(0)
    k=2*a/R0
    k1=k*(dp[1]/a-2*(c*dp[2]+d*dp[3])/R0)
    A=2*h*h*k
    sig=A*a/2
    p2=(sig*sig-4*sig*(-1/a+c/R0))/3
    D0=p2/sig-1/a-sig+I('1.5')
    Da=(1/a+2*(a-c)/R(a))/2-(a-I('1.5'))/g(a)
    b=A/sig*(D0-g(a)*Da)
    w=A*A/(h*h)
    f=6-2*c
    L0=2*A*(k1-k*((3-a)-(1-b)*k/2-A*k-(2*b-1)*k-f))
    z=C(c,d)
    zp=C(0,2*d)
    qz=-A*z*zp*(4*h*h*(z-a)*g(z)).inv()
    resid=4*g(z)*g(z)*(z*zp).inv()
    avg=w*(f-4*D0/R0-2*(resid*(qz-1)*z.inv()).x)
    critical=(L0-avg)/(2*A)
    for title,value in [('D0',D0),('Da',Da),('b',b),('k1',k1),('L0',L0),
                        ('average',avg),('critical',critical)]:
        print(title,value)
    inside(L0,'16.36655781','16.36655783')
    inside(avg,'14.95103410','14.95103412')
    inside(critical,'.28544135','.28544137')
    assert (I('.17')/(h*h)).hi<I('.115').lo
    # A separating rational for the resonance kappa-beta.
    diff=k+2*dp[0]/h
    print('kappa-beta',diff)
    # Reduced denominator of a rational resonance, if any.
    r=F(13817373765099416,23871848451942013)
    N=238*10**14
    assert r.denominator>N
    assert max(abs(F(x,S)-r) for x in (diff.lo,diff.hi))*r.denominator*N<1
    # Up to 14 distinct primes, then 15 or more.
    from math import prod
    P=prod([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47])
    tol=F(7,10**13)
    assert (2**15)**2 < tol**2 * 10**17 * N
    assert F(2**16,P)<tol
    print('PASS. Second-order constants and upper density below 7e-13.')
    return diff


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    constants()
