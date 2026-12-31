"""Verify the new coordinate by exact series extraction and finite enclosures."""
from fractions import Fraction as F
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent/'prior'/'prior'/'prior'/'base'/'prior'/'moment'))
import nodes

def transform(n,d,r1,r2):
    T=n+d
    P=T*T
    D=d*d
    Y=2*T*(D-1)*r1+T*(P-D+1)
    W=T*(3*P+5*D)+T*(3*P*P-2*P*D-D*D)+2*(D-5*P)*Y-8*T*(D-1)*(D-4)*r2
    return Y,W

def series(n,d,cd,k):
    # scale sizes by a cube to keep powers integer. Read the coefficients in that scale.
    T=n+d
    q=F(d*d,T*T)
    A=1-q
    z=A/q
    vals={}
    for sign in (-1,1):
        for i in range(1,11):
            s=i*sign
            delta=cd/s**4+k*(4*q-1)/(5*T*T*s**6)
            theta=k*q*A/(T*T*s**6)
            # Multiply sqrt(1+t) by the reciprocal square root of 1+t/q,
            # then multiply by the two correction terms in the manuscript.
            u=F(1,2)-1/(2*q)
            v=-F(1,8)-1/(4*q)+3/(8*q*q)
            w=delta/(2*q*q)+theta/(2*q**3)
            x=-delta/q**3-3*theta/(2*q**4)
            vals[s]=transform(n*s**3,d*s**3,u+w,v+u*w+x)
    def get(j,h):
        points={s:row[j]*s**3 for s,row in vals.items()}
        Z=F(0)
        for s,val in points.items():
            p=[F(val)]
            for a in points:
                if s==a:continue
                p=[(v-a*w)/(s-a) for v,w in zip([0]+p,p+[0])]
            Z+=p[h+3]
        return Z
    # Y powers through 9 and W through 15 before subtracting the leading terms.
    # W is divisible by s^-3, and s^15 cancels directly in the main term.
    assert get(0,5)==T**3*cd/q
    assert get(0,3)==T/q*(1+(4-q)*k/5)
    assert get(1,11)==0
    assert get(1,9)==(5+4*k)*T**3*z
    for s,(y,w) in vals.items():
        assert y==T**3*cd/q*s**5+T/q*(1+(4-q)*k/5)*s**3- T*(cd/s+k*(4-q)/(5*T*T*s**3))/q**2
    return len(vals)

def example(n,d):
    T=n+d
    z=F(T*T,d*d)-1
    S=10**55
    vals=nodes.enclose(d,n+1)[n%2::2]
    assert len(vals)==n//2
    def moment(i):
        return [F(n%2*S+sgn*sum((sgn*2*S)//(1-e[j]**2)**i for e in vals),S*d) for j,sgn in enumerate((1,-1))]
    a,b=moment(1)
    c,e=moment(2)
    # W is increasing in L through Y, but decreasing through the second coefficient.
    low=transform(n,d,-a,b*b+e)[1]/(T**3*z)
    high=transform(n,d,-b,a*a+c)[1]/(T**3*z)
    l,u=low*10**9//1,-((-high)*10**9//1)
    assert low<=high and u-l<=2
    return [n,d,l,u]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    tests=sum(series(n,d,cd,k) for n,d in ((7,11),(23,17),(13,13),(20,9)) for cd,k in [(F(1),F(0)),(F(0),F(1)),(F(7,8),-F(7,8))])
    print(json.dumps(dict(tests=tests,scaled=10**9,rows=[example(n,d) for n in (24,48,96,192) for d in (n//2,n,2*n)])))
