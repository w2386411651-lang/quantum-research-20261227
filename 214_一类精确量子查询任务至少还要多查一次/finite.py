from fractions import Fraction as F
from pathlib import Path
from math import floor,ceil,lcm
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'prior'/'moment'))
import nodes
ROOT=Path(__file__).resolve().parent
if not __debug__: raise RuntimeError("Assertions required")
DATA=json.loads((ROOT/"points.json").read_bytes())

def floor_sum(n,a,c,m):
    # sum_{k=0}^{n-1} floor((ak+c)/m)
    z=0
    while True:
        u,a=divmod(a,m)
        v,c=divmod(c,m)
        z+=n*(n-1)//2*u+n*v
        n,c=divmod(n*a+c,m)
        if n==0:return z
        m,a=a,m

def count(a,b,lo,hi):
    m=lcm(a.denominator,b.denominator)
    u=int(a*m)
    return floor_sum(hi-lo+1,u,u*lo,m)-floor_sum(hi-lo+1,u,u*lo-int(b*m)-1,m)

def solve(n,d):
    T=n+d
    a=F(d-1,2)
    v=n+1
    assert n%2==0
    row=nodes.verify(d,v,DATA[f"{n},{d}"])
    S=F(0)
    H=10**46
    lm=lp=0
    for i,(x,y) in enumerate(row):
        S+=F(-((-H)//(1-y*y)),H)
        if i%2==0:  # Positive inner root. Include both signs.
            lm+=2*(H//(1-x*x))
            lp-=2*((-H)//(1-y*y))
    J0=T*(a*a+F(d*d-1,12))
    C=F(T*(d*d-1),3)
    lo,hi=J0-C*F(lp,H*d),J0-C*F(lm,H*d)
    gap=min(lo-lo//1,lo//1+1-hi)
    assert gap>0
    M=1+(a*(1+max(12*S,48*C*S*S/gap)))//1
    delta=a/(M-a)
    assert 12*S*delta<1 and 48*C*delta*S*S<gap
    K=(M*row[0][1])//1
    q=a/(T+1-a)
    def test(i):
        x,y=row[i]
        z=row[0][1]
        assert y+q<1
        w=a*a*z*y**3/((1-q*q)*((1-q)**2-y*y)*(1-y*y))
        low=x/z
        high=y/row[0][0]
        return high,w,high-low
    alpha,B,E=test(1)
    assert B>0 and E>0 and K>0 and M>T+1
    L=1
    boxes=hits=0
    while L<=K:
        U=min(2*L-1,K)
        h=count(alpha,B/L+E*U,L,U)
        assert h>=0
        hits+=h
        boxes+=1
        L=U+1
    assert hits==0,(d,v,hits)
    return dict(v=v,d=d,T=T,M=M,K=K,boxes=boxes,hits=hits)


def small_checks():
    tests=0
    for alpha in (F(-2,7),F(0),F(5,3),F(2),F(39,20),F(173,71)):
        for width in (F(0),F(1,3),F(1,5),F(1),F(7,2),F(52,71)):
            for lo in (0,1,11,429):
                for length in (1,4,50):
                    hi=lo+length-1
                    direct=sum(floor(alpha*k)-ceil(alpha*k-width)+1 for k in range(lo,hi+1))
                    assert count(alpha,width,lo,hi)==direct
                    tests+=1
    return tests


def results():
    pairs=[(100,d) for d in range(51,201)]
    pairs+=[(2*d-6,d) for d in (16,32,64,128,256)]
    assert set(DATA)=={f"{n},{d}" for n,d in pairs}
    return [solve(n,d) for n,d in pairs]


if __name__=="__main__":
    rows=results()
    if sys.argv[1:]==["--table"]:
        print(json.dumps(rows,indent=2))
    else:
        assert rows==json.loads((ROOT/"finite_log.json").read_bytes())
        print(json.dumps(dict(pairs=len(rows),nodes=sum(r["v"]-1 for r in rows),
                              boxes=sum(r["boxes"] for r in rows),
                              max_M=max(r["M"] for r in rows),
                              max_K=max(r["K"] for r in rows),
                              hits=sum(r["hits"] for r in rows),small_checks=small_checks())))
