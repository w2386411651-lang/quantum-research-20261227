from pathlib import Path
from fractions import Fraction as F
from math import floor, ceil, isqrt, prod
import json,sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'base'/'prior'/'moment'))
import nodes

def require(test, message):
    if not test:
        raise ValueError(message)


def moment_stop(d, v, cells):
    """Find M giving both strict inequalities in tail.md, section 4."""
    require(len(cells) == v - 1, (d, v))
    t = d + v - 1
    a = F(d - 1, 2)
    c = F(t * (d*d - 1), 3)
    base = t * a*a + c/4
    scale = 1 << 144
    size = scale*(1-v%2)
    low = high = -size
    for pos, (left, right) in enumerate(cells, 1):
        small = scale // (1 - left*left)
        large = -((-scale) // (1 - right*right))
        size += large
        if pos%2 == v%2:  # inner root
            low -= large
            high -= small
        else:        # peak
            low += small
            high += large
    s = F(size, scale)
    left, right = base - c * high / scale, base - c * low / scale
    below = floor(left)
    gap = min(left - below, below + 1 - right)
    require(0 < gap and left <= right, (d, v, "integer not separated"))
    target = 4096 * c * s**3
    root = 1 + isqrt(target // gap)
    m = 1 + floor(a * (1 + max(root, 48*s)))
    delta = a / (m - a)
    require(48*s*delta < 1 and target * delta**2 < gap, (d, v, "tail"))
    return m



def check(d,v):
    cells=nodes.enclose(d,v)
    M=moment_stop(d,v,cells)
    # k=x_1, x_2 lie in the ratio strip. Test each k.
    (l,u),(b,w)=cells[:2]
    a=F(d-1,2)
    m0=d+v
    q=a/(m0-a)
    K=floor(u*(M-1-a))
    A,B=(w/l).as_integer_ratio()
    C,D=(b/u).as_integer_ratio()
    def width(q):
        assert w+q<1
        return a*a*u*w**3/((1-q*q)*((1-q)**2-w*w)*(1-w*w))
    cut=max(1,ceil(2*a*u/(1-w)))
    if q+w<1:
        cut=1
    slack=width(min(q,a*u/cut))
    p,s=slack.as_integer_ratio()
    pairs=0
    for k in range(1,K+1):
        if k>=cut and (A*k//B)*D*s*k <= C*k*k*s-D*p:
            continue
        for m in range(max(m0,floor(k/u+a)+1),min(M,ceil(k/l+2*a))):
            if any(floor(x*(m-2*a))+1 >= y*(m-a) for x,y in cells[1:]):
                continue
            pairs+=1
            def W(x):
                return prod(h*h-x*x for h in range(m-d+1,m+1))
            ref=W(0 if v%2 else k)
            for i in range(2 if v%2 else 3,v,2):
                x,y=cells[i-1]
                opts=range(max(k+i-1, floor(x*(m-2*a))+1),
                           min(m-d+1,ceil(y*(m-a)),floor(k*y/l)+1))
                if not any(isqrt(W(z)*ref)**2==W(z)*ref for z in opts):
                    break
            else:
                raise AssertionError((d,v,k,m))
    return K,pairs


if __name__=="__main__":
    if not __debug__: raise RuntimeError("Assertions required")
    stats=[check(d,v) for d in range(2,8) for v in range(3,2*d)]
    print(json.dumps({"pairs":len(stats),"first_nodes":sum(t[0] for t in stats),
                      "square_tests":sum(t[1] for t in stats)}))
