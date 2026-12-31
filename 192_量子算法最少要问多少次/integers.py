"""Exact integer costs for the twelve midpoints; no floating point or external libraries."""
from pathlib import Path
import json
import runpy

if not __debug__:
    raise RuntimeError("Use assertions.")
ROOT = Path(__file__).resolve().parent
aux = runpy.run_path(str(ROOT / "asymptotic" / "check.py"))
I, S, ONE, sqrt, solve_at = (aux[n] for n in ('I','S','ONE','sqrt','solve_at'))


def inv_atan(k):
    a=I(0)
    p=k
    j=0
    while (2*j+1)*p < S:
        a+=ONE*((-1)**j)/((2*j+1)*p)
        p*=k*k
        j+=1
    return a+I(-1,1)


PI=16*inv_atan(5)-4*inv_atan(239)
M=10**24
K=10404
def sym(x):
    return I(-x.h,x.h)

def ceiling_bound(x):
    n=x.l//S
    assert n*S<x.l<=x.h<(n+1)*S,(x,n)
    return dict(cost=n+1, fractional_lo_1e6=(x.l-n*S)*10**6//S,
                fractional_hi_1e6=-((n*S-x.h)*10**6//S))


def case(R,j):
    d=ONE/4-ONE*(j*j)/(R*R)
    b=ONE/2-d+I(0,(2*K*ONE/M).h)
    assert S*27//100<b.l<=b.h<S*33//100
    unit=ONE+sym(8*K*ONE/M)
    base=PI*sqrt((b*b-d*d)*M/(2*unit))
    def ratio(T):
        return (ONE+sym(16*K*ONE/M))*(T*T)
    def psi(T):
        return sqrt(d*d+ratio(T)*(b*b-d*d))
    alt=202-R
    assert alt in (100,102) and alt!=R
    other=psi(alt)
    assert any(u*S+b.h < other.l <= other.h < (u+1)*S-b.h for u in (j-1,j))
    easy=ceiling_bound(base)
    delta=psi(R)-j
    assert -b.l<delta.l<=delta.h<b.l
    # Solve for s=kappa^2 simultaneously for both coordinate conventions.
    # Every possible set of parameters is bracketed by the same endpoints.
    lead=(b*b-delta*delta)/(j*j)
    lo,hi=lead.l*9//10,lead.h*11//10
    args=(j,ratio(R),d,b)
    def sign(n):return solve_at(I(n),*args)[0]
    assert sign(lo).h<0<sign(hi).l
    for i in range(53):
        mid=(lo+hi)//2
        val=sign(mid)
        if val.h<0:lo=mid
        elif val.l>0:hi=mid
        else:break
    assert sign(lo).h<0<sign(hi).l
    _,extra=solve_at(I(lo,hi),*args)
    assert extra.l>0
    hard=ceiling_bound(base*(1+extra))
    gap=hard['cost']-easy['cost']
    assert gap>=20000001
    return dict(j=j,R=R,d_num=R*R-4*j*j,d_den=4*R*R,
                easy=easy, hard=hard, gap=gap,
                gap_over_easy_ppb=gap*10**9//easy['cost'])


if __name__=="__main__":
    rows=[case(R,j) for j in range(25,19,-1) for R in (100,102)]
    print(json.dumps(dict(m=M,rows=rows)))
