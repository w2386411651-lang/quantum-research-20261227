"""Certified real thresholds and address bounds for the 0/1/2 promise.
All calculations use integer arithmetic. No optimizer or stored per-budget table.
"""
from fractions import Fraction as F
from collections import Counter
import sys

DIV=10**35
A=int(F('.67318194909711364507291068481010113')*DIV)
B=int(F('.25577455335863232594062999232405877')*DIV)
KLO=int(F('.83458912621903')*DIV)
KHI=int(F('.83458912621907')*DIV)


def bracket(t):
    """M_t lies strictly between lo/den and hi/den."""
    if type(t)!=int or t<129:
        raise ValueError('Use integer t >= 129.')
    x=t*t
    m=(A*x+B)*x
    r=(10*x+100)*x
    return m-r+12*(DIV//100),m+r+17*(DIV//100),DIV*x


def endpoint(t):
    l,h,b=bracket(t)
    n=l//b
    if (h-1)//b!=n:
        return None,'rounding'
    a=l-n*b
    z=h-n*b
    if z*n < KLO*(b//DIV)*n-35*b:
        return n,'extra'
    if a*n > KHI*(b//DIV)*n+35*b:
        return n,'equal'
    return n,'transition'


def bounds(n):
    """Find D and bound S. n <= 12268 is also tabulated in the companion release."""
    if type(n)!=int or n<11030:
        raise ValueError('Use integer n >= 11030.')
    low,high=128,129
    while True:
        a,b,d=bracket(high)
        if a>=n*d:
            break
        if b>n*d:
            return None
        low, high = high, high*2
    while high-low>1:
        m=(low+high)//2
        l,h,d=bracket(m)
        if l>=n*d:
            high=m
        elif h<=n*d:
            low=m
        else:
            return None
    t=high
    x,status=endpoint(t)
    lower=t
    upper=t+1
    if x is not None:
        if n<x or status=='equal':
            upper=t
        elif status=='extra':
            lower=t+1
    return t,lower,upper


def count(limit):
    if limit<129:
        raise ValueError('Limit must be >= 129.')
    hist=Counter()
    unresolved=[]
    for t in range(129,limit+1):
        n,tag=endpoint(t)
        hist[tag]+=1
        if tag in ('rounding','transition'):
            unresolved.append((t,n,tag))
    return dict(hist),unresolved


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    args=sys.argv[1:]
    if args and args[0]=='count':
        print(count(int(args[1])))
    elif args and args[0]=='budget':
        for t in map(int,args[1:]):
            print('budget',t,'endpoint',endpoint(t))
    else:
        for n in map(int,args or [11202,12087,12268,10**6,10**12,10**20]):
            print('n',n,'(D, min S, max S)',bounds(n))
