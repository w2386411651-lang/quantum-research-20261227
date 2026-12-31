"""Cross-check the leading width correction with exact interval bounds.

All comparisons in this script use integers or fractions. The output brackets
t^2 * (L_t - B_t - 1) and the predicted limiting value. The bracketing
assumes the classification and single-threshold proof in singleton.tex.
"""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent
atan_bounds = runpy.run_path(str(ROOT/'scan.py'))['atan_bounds']
bracket = runpy.run_path(str(ROOT/'fast.py'))['bracket']


def pi_bounds():
    a,b = atan_bounds(5)
    c,d = atan_bounds(239)
    return 16*a-4*d,16*b-4*c


def sine(x,count):
    return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(count))


def boundaries(t):
    a,b = pi_bounds()
    # The alternating sine series is decreasing in term size here.
    L_lo = 1/sine(b/(4*t),15)**2
    L_hi = 1/sine(a/(4*t),16)**2
    assert 0<L_hi-L_lo<Q(1,10**19*t*t)
    # Work at a common positive integer weight. Locate two adjacent
    # integer lengths on opposite sides of the exact cut.
    k = 10**14*t*t
    lo = (L_lo-1-Q(9,t*t))*k//1
    hi = (L_hi-1)*k//1+1
    # For small t, the coarse width bound may reach into an earlier
    # budget. The condition S <= t still holds there.
    def count(n):
        ans = bracket(n,k,256)
        assert ans is not None
        return ans
    assert count(lo)[1]<=t and count(hi)==(t,t+1)
    while lo+1<hi:
        m=(lo+hi)//2
        if count(m)[1]<=t:
            lo=m
        else:
            hi=m
    assert count(lo)==(t,t) and count(hi)==(t,t+1)
    low = t*t*(L_lo-Q(hi,k)-1)
    high = t*t*(L_hi-Q(lo,k)-1)
    assert Q(1,300)<low<high<9
    return low,high


def digits(x):
    return f'{x//10**10}.{x%10**10:010d}'


def show(label,lo,hi):
    print(label,'[',digits(lo*10**10//1),',',digits(-(-hi*10**10//1)),']')


def main():
    a,b=pi_bounds()
    cmin,cmax=a*a*(1-b*b/12)/16,b*b*(1-a*a/12)/16
    for t in (2,4,10,100,1000,10000,100000,1000000):
        low,high=boundaries(t)
        show(t,low,high)
    show('coefficient',cmin,cmax)
    assert max(abs(low-cmax),abs(high-cmin))<Q(1,10**10)
    print('PASS. Eight finite width brackets.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
