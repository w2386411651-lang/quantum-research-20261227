"""Check the 362, 361, 360 profile using integer arithmetic and standard Python only."""
import json
import sys
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = 10**10                         # nodes and zeros
A, B = 204545, 204551               # gamma numerators
G = 10**8
U = 1 << 160                        # exponential and loss bounds
T = 10**26                          # derivative bounds
CEIL = 10**12

def up(a,b):
    return -((-a)//b)

def exp_bounds(a,b):
    # For s=a/b enclose U*exp(s) by the two Euler products.
    assert 0 <= a < 1024*b
    e = 56
    r = b << e
    lo,hi = U+(U*a)//r,up(U*r,r-a)
    for _ in range(e):
        lo,hi = lo*lo//U,up(hi*hi,U)
    assert U <= lo <= hi and (hi-lo)*10**10 < lo
    return lo,hi

def gamma_test():
    I = run_path(str(HERE/'base'/'critical_test.py'))['I_gamma']
    ends=[('0.00170646','3.27951318940716523'),('0.00170650','3.27951325493516521')]
    assert Q(ends[0][0])<Q(1,586)<Q(ends[1][0])
    for c,a in ends:
        c,a=Q(c),Q(a)
        b=a+Q(1,10**17)
        assert c>0 and c<Q(2,5) and 1+c<a<b<4*(1+c)
        l,r=I(c,a),I(c,b)
        assert l[0]>0>r[1]
        assert Q(A,G)<r[2]<l[3]<Q(B,G)
    print('PASS. Rational c interval, including 1/586, enclosed strictly in the gamma interval.')

def check_list(x,n):
    assert isinstance(x,list) and len(x)==n
    assert all(type(t) is int and t>2*D for t in x)
    assert all(t<u for t,u in zip(x,x[1:]))

def dual(d,h,item):
    xs = item['nodes']
    check_list(xs,d+1)
    assert all(t%D==0 or (h and t>=(h-1)*D) for t in xs)
    numerator=2*D**2*prod(xs)
    total=0
    for t in xs:
        E=exp_bounds(B*t,G*D)[1]
        denom=t*(t-D)*(t-2*D)*prod(abs(t-u) for u in xs if u!=t)
        total+=up(E*numerator*CEIL,denom*U)
    assert 0 < total < CEIL
    print('PASS. Degree',d,'excluded. h =',h or 'grid','nodes',len(xs),'dual sum <=',total,'/',CEIL)
    return total

def primal(d,h,item):
    xs,ys=item['nodes'],item['roots']
    check_list(xs,d+1)
    check_list(ys,d)
    assert all(a<t<b for a,t,b in zip(xs,ys,xs[1:]))
    z=[D,2*D]+ys
    den=prod(z)
    # At x>=end derivative of log absolute weighted polynomial is negative.
    end=z[-1]+up(len(z)*G*D,A)
    assert end>z[-1] and len(z)*G*D <= (end-z[-1])*A
    left=max(2,h-1)*D
    def bound(t,l,r):
        # Point t, scale D. Control the entire [l,r] lobe by an upper tangent.
        assert l<=t<=r
        diff=[t-u for u in z]
        if 0 in diff:
            assert l==r
            return 0
        slope=sum(T*D//v for v in diff)-A*T//G
        assert T%G==0
        # T*log derivative belongs to [slope, slope+len(z)].
        loss=max(0,slope*(l-t),(slope+len(z))*(r-t))
        assert loss<D*T
        e=exp_bounds(A*t,G*D)[0]
        return up(abs(prod(diff))*CEIL*U*(D*T),den*e*(D*T-loss))
    caps=[bound(t,t,t) for t in range(3*D,left,D)]
    discrete=len(caps)
    for l,r,t in zip(z[1:],ys+[end],xs):
        l=max(l,left)
        if l>=r:
            continue
        caps.append(bound(min(max(t,l),r),l,r))
    assert 0<max(caps)<CEIL
    print('PASS. Degree',d,'feasible. h =',h,'discrete',discrete,'arcs',len(caps)-discrete,'cap <=',max(caps),'/',CEIL)
    return max(caps)

def check(f):
    if not __debug__:
        raise SystemExit('Enable assertions.')
    gamma_test()
    data=json.loads(f.read_text('ascii'))
    assert set(data)=={'U362','L361','U361','L360','U360','L359'}
    for d,h in [(362,1),(361,7),(360,16)]:
        assert primal(d,h,data['U'+str(d)])*100000<=99997*CEIL
    for d,h in [(361,6),(360,15),(359,0)]:
        assert dual(d,h,data['L'+str(d)])*100000<=99997*CEIL
    print('PASS. All six bounds with a common slack of at least 3/100000.')

if __name__=='__main__':
    if len(sys.argv)>2: raise SystemExit('Usage: python -I -S -B certificate.py [candidate.json]')
    check(Path(sys.argv[1]) if len(sys.argv)==2 else HERE/'candidate.json')
