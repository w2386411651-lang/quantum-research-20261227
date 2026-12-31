"""Compute a certified threshold when available, otherwise rigorous bounds.
Run python -I -B query.py 596 50, with even input length followed by the
number of excluded odd layers at EACH end. Python >=3.11, no third-party imports.
"""
import argparse
import json
import sys
from math import isqrt, prod
from decimal import Decimal, localcontext
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def ideal_grid(m,a,scale=1):
    """Exact ceil(m*tau*scale), distinct from the quantum threshold."""
    if scale<1 or m<3 or not 0<2*a<m:
        raise ValueError('invalid scale or input')
    if 3*a>=m:
        return 2*a*scale
    M=m*scale
    s=(m-2*a)*scale
    def reached(q):
        if q*q>=M*M-s*s:
            return True
        f=prod(w**w for w in (M+s+q,M-s+q,M+s-q))
        g=prod(w**w for w in (q+s-M,2*M,M+s,M-s))
        return f>=g
    lo=M-s
    hi=isqrt(M*M-s*s)+1
    while hi-lo>1:
        k=(lo+hi)//2
        if reached(k):hi=k
        else:lo=k
    return hi


def first_angle(m,r=1):
    """First nonpositive Chebyshev value at 1-r/m. Exact integer recurrence."""
    if not 0<r<m:
        raise ValueError('invalid positive root')
    z=m-r
    u,v=1,z
    q=1
    while v>0:
        u,v=v,2*z*v-m*m*u
        q+=1
    return q


def analytic_bounds(m,a):
    if not 0<2*a<m:
        raise ValueError('need m>=3 and 0<2a<m')
    if 3*a>=m:
        return 2*a,2*a
    one=first_angle(m)
    if a==1:
        return one,one
    # Product of parity-compatible two-reflection tests for separate roots.
    upper=min(m-1,2*((m+2)//3))
    for i in range(1,a+1):
        if i==1:
            cost=one
        else:
            cost+=first_angle(m,2*i-1)
        if cost+2*(a-i)>=upper:
            break
    else:
        upper=min(upper,cost)
    # q=2a is excluded. A simple zero at each prescribed layer is necessary.
    lower=max(2*a+1,one)
    return lower,upper


def bound_fraction(m,a):
    n=2*m
    # b-1 counts one endpoint plus both odd tails.
    c=1
    total=1
    for k in range(1,2*a):
        c=c*(n-k+1)//k
        if k%2:
            total+=2*c
    return total,2**n-2


def solve(m,a,propose=False):
    lo,hi=analytic_bounds(m,a)
    out={'N':2*m,'a':a,'first_accepted_weight':2*a+1,
         'last_accepted_weight':2*m-2*a-1,'accept_odd_only':True,
         'exact_success_from_queries':m,'plateau_last_budget':m-1}
    status='bounds only'
    if lo==hi:
        status='analytic'
    else:
        rows=json.loads((ROOT/'compare'/'cases.json').read_bytes())
        row=next((r for r in rows if r[:2]==[m,a]),None)
        sys.path.insert(0,str(ROOT/'compare'))
        from check import validate,lower,Q,PREC
        if row is not None:
            validate(row)
            status='verified stored certificate'
        elif propose:
            from find import frame,estimate
            try:
                left,right=lo-1,hi
                while right-left>1:
                    mid=(left+right)//2
                    if estimate(m,a,mid-2*a)<1:left=mid
                    else:right=mid
                d=right-2*a
                xs=frame(m,a,d-1)[1]
                ys=[round(Q*y) for y in frame(m,a,d)[1]]
                for u in (1,Q):
                    x=[round(u*y) for y in xs]
                    if len(set(x))!=len(x):continue
                    if lower(m,a,d-1,x,u)<PREC:
                        trial=[m,a,right,u,x,ys]
                        validate(trial)
                        row=trial
                        status='verified new certificate'
                        out['certificate']=row
                        break
            except (ArithmeticError,ValueError):
                pass  # no verified improvement: report only the analytic interval
        if row is not None:
            if not lo<=row[2]<=hi:raise ArithmeticError('inconsistent bounds')
            lo=hi=row[2]
    if not (2*a<=lo<=hi<m):raise ArithmeticError('invalid range')
    if lo==hi:
        out['plateau_first_budget']=lo
    else:
        out['plateau_first_budget_bounds']=[lo,hi]
    out['evidence']=status
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('N',type=int)
    p.add_argument('a',type=int)
    p.add_argument('--try-certificate',action='store_true')
    p.add_argument('--scale',type=int,default=1)
    p.add_argument('--exact-ratio',action='store_true')
    args=p.parse_args()
    if args.N%2 or not 0<4*args.a<args.N or args.scale<1:
        p.error('need even N, 0 < 4a < N and positive scale')
    m=args.N//2
    obj=solve(m,args.a,args.try_certificate)
    # Use hexadecimal output for the exact small advantage to avoid decimal
    # underflow and Python's decimal conversion limit for large integers.
    u,v=bound_fraction(m,args.a)
    with localcontext() as ctx:
        ctx.prec=10
        obj['mean_success_above_half_approx']=str(Decimal(u)/Decimal(v))
    if args.exact_ratio:
        obj['mean_success_above_half_hex_ratio']=[hex(u),hex(v)]
    obj['asymptotic_formula_ceil_scaled']=ideal_grid(m,args.a,args.scale)
    obj['scale']=args.scale
    print(json.dumps(obj,indent=2))
