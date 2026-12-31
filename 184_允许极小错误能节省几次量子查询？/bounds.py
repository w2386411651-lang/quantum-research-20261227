"""Rational bounds at the last length for a specified query count, t >= 129."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import sys
import runpy

ROOT=Path(__file__).resolve().parent
P=runpy.run_path(str(ROOT/'proofs'/'prior'/'effective.py'))
C_LOW=F('0.435205643462752')
C_HIGH=F('0.435205643462754')
DEFAULT=[129,130,131,132,133,134,135,1000,10000,100000,199999,200000,500000,1000000,100000000]


def estimate(t):
    """Outward bounds on probabilities. Returns None for ambiguous rounding."""
    if type(t)!=int or t<129:
        raise ValueError("An integer query count >=129 is required.")
    n,tag=P['endpoint'](t)
    if n is None:
        return None
    lo,hi,d=P['bracket'](t)
    k=P['K']
    div=P['DIV']
    xlo=F(k,div)-(F(hi,d)-n)
    xhi=F(k+1,div)-(F(lo,d)-n)
    q=F(1,n)
    unit=10**55
    m=isqrt(unit*unit//n)
    v1,v2=F(m,unit),F(m+1,unit)
    assert v1*v1<=q<v2*v2
    lower=C_LOW*(1-8*q)*max(0,xlo-35*q)*q
    upper=C_HIGH*(1+20*q)*max(0,xhi+33*q)*q
    turn=n>=10**10 and xlo>=1000*v2
    free_lo=lower/(1+70*q+F('1.42')*v2)
    safe_lo=lower/(1+70*q)
    free_hi=upper*(1-v1/5) if turn else upper
    if tag=='equal':
        assert lower==0 and not turn
        upper=free_hi=F(0)
    assert 0<=free_lo<=safe_lo<=upper and free_lo<=free_hi<=upper
    if turn:
        assert free_hi<safe_lo
    return (n,tag,xlo,xhi,free_lo**2,free_hi**2,safe_lo**2,upper**2)


def sci(y,up=False,digits=14):
    """Round nonnegative rationals outwards to scientific notation."""
    if y==0:
        return '0'
    assert y>0
    e=len(str(y.numerator))-len(str(y.denominator))
    if y<F(10)**e:
        e-=1
    v=y*F(10)**(digits-1-e)
    m=(v.numerator+(v.denominator-1 if up else 0))//v.denominator
    if m==10**digits:
        m//=10
        e+=1
    z=str(m)
    assert len(z)==digits
    result=z[0]+'.'+z[1:]+'e'+str(e)
    assert F(result)>=y if up else F(result)<=y
    return result


def table(ts):
    rows=['t,n,exact_endpoint,kappa_minus_delta_lo,kappa_minus_delta_hi,ordinary_lower,ordinary_upper,no_false_alarm_lower,no_false_alarm_upper,strict_gap']
    for t in ts:
        rec=estimate(t)
        if rec is None:
            rows.append(str(t)+',,rounding,,,,,,,')
            continue
        n,tag,x,y,L,U,L0,U0=rec
        def signed(z,up):
            return '-'+sci(-z,not up) if z<0 else sci(z,up)
        limits=[sci(L),sci(U,True),sci(L0),sci(U0,True)]
        flag='proved' if F(limits[1])<F(limits[2]) else 'not_certified'
        rows.append(','.join([str(t),str(n),tag,signed(x,False),signed(y,True),*limits,flag]))
    return '\n'.join(rows)+'\n'


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    print(table(list(map(int,sys.argv[1:])) or DEFAULT),end='')
