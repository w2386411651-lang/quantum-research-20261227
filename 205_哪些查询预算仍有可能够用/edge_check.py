"""Deterministic integer checks of the three reference Fourier integrals.
Scales, analytic error bounds and centering are specified in edge.md.
"""
from math import isqrt, comb, prod, factorial
from fractions import Fraction as F
import json

S=10**36
N=512
H=F(2*N+1,2)
steps=128
end=16
L=end*steps

def cube(q):
    x=q.numerator*S**3//q.denominator
    lo,hi=0,S*100
    while hi-lo>1:
        m=(lo+hi)//2
        if m**3<=x:
            lo=m
        else:
            hi=m
    assert lo**3<=x<(lo+1)**3
    return lo

def arctan(x):
    f=sum(F((-1)**j,(2*j+1)*x**(2*j+1)) for j in range(40))
    return f, f+F(1,81*x**81)
u,v=arctan(5)
w,z=arctan(239)
pi=F(314159265358979323846264338327950288419716939937510,10**50)
assert pi < 16*u-4*z < 16*v-4*w < pi+F(1,10**50)
a=[cube(1/(3*pi*j)**2) for j in range(1,N+1)]
b=F(cube(1/(3*pi*H)**2),S)
B=6*b*H
assert b<F(36,10000) and B<11
assert F(1097,1000)<B-F(2*sum(a),S)<F(1098,1000)
def power(j):
    return H*b**j*3/(2*j-3)

def coeffs(k):
    # Imaginary linear term, then integral correction at powers (iu)^2 through (iu)^16.
    out=[0,B+2*k*power(3)]
    for m in range(2,17):
        out.append(F((-1)**m*2,m)*sum(comb(m,l)*(-k)**l*power(m+2*l) for l in range(m+1)))
    return [int(x*S) for x in out]

def expc(x,y):
    assert max(abs(x),abs(y))<220*S
    x,y=x//1024,y//1024
    p,q=S,0
    for j in range(32,0,-1):
        p,q=S+(p*x-q*y)//(j*S),(p*y+q*x)//(j*S)
    for _ in range(10):
        p,q=(p*p-q*q)//S,2*p*q//S
        assert abs(p)<=2*S and abs(q)<=2*S
    return p,q

def rest(k):
    coeff=coeffs(k)
    v=[t-int(k*t**3//S**2) for t in a]
    result=[]
    for i in range(L+1):
        p,q=0,0
        for c in reversed(coeff):
            p,q=c-i*q//steps,i*p//steps
        p,q=expc(p,q)
        for t in v:
            u=i*t//steps
            den=(S*S+u*u)**2
            x,y=(S*S-u*u)*S*S, -2*u*S**3
            p,q=(p*x-q*y)//den,(q*x+p*y)//den
        result.append((p,q))
    return result

def full(data,r):
    out=[]
    for i,(p,q) in enumerate(data):
        t=int(F(i,steps)*S/r)
        x,y=(S*S-t*t)*S*S,-2*t*S**3
        den=(S*S+t*t)**2
        out.append(((p*x-q*y)//den,(p*y+q*x)//den))
    return out

weights=[989,5888,-928,10496,-4540,10496,-928,5888,989]
for j in range(9):
    assert sum(w*i**j for i,w in enumerate(weights))*(j+1)==28350*8**j
assert sum(map(abs,weights))<2*28350
def integral(data,j):
    v=[(p,q,-p,-q)[j%4]*(-1)**j*i**j for i,(p,q) in enumerate(data)]
    num=sum(sum(w*x for w,x in zip(weights,v[i:i+9])) for i in range(0,L,8))
    return F(num*8,28350*steps**(j+1)*S)

def abs_integrals(data):
    # Bounds for p'''+(9/5)p'-c p and p''+c p
    result=[]
    for typ in range(4):
        basic=err=0
        for i,(p,q) in enumerate(data[:-1]):
            u,v=F(i,steps),F(i+1,steps)
            if typ<2:
                c=F(31,25) if typ==0 else F(2,5)
                y=max(abs(u**3-9*u/5),abs(v**3-9*v/5))
                if 5*u*u<=3<=5*v*v:
                    y=max(y,F(93,100))
                d=c*c+y*y
            else:
                c=F(13,20) if typ==2 else F(21,20)
                d=max(abs(c-u*u),abs(c-v*v))**2
            amp=isqrt(d.numerator*S*S//d.denominator)+1
            mag=isqrt(p*p+q*q)+1+S//100000
            z=87*v/2700
            b=z+z*z/(2*(1-z/3))
            basic+=amp*mag
            err+=amp*mag*(int(b*S)+1)
        result.append((F(basic,S*S*steps),F(err,S**3*steps)))
    return result

def up(x):
    return -(-100000*x//1)

def budgets():
    x=F(36,10000)
    def E(m):
        h=F(2*m,3)
        return h*x**m/(24*H)*(1+(h+1)/H)
    bound=32*(E(1)+2*E(3))+sum(F(2*16**m,m)*sum(comb(m,j)*2**j*E(m+2*j)
        for j in range(m+1)) for m in range(2,17))
    assert bound<F(67,10**7)
    assert F(2*16**17,17)*(3*H*x**17/31+E(17))/(1-16*x)<F(1,10**18)
    assert F(16*60000*factorial(8),64**9)<F(1,10**5)
    assert F(5*sum(16**j for j in range(17)),S)<F(1,10**15)
    assert F(3,2)*(F(16*25,18)+F(25*25,18**2))/sum(F(288,25)**i/factorial(i) for i in range(40)) < F(4,10**4)
    for t,d in [(F(54,100),F(189,100)),(F(34,100),F(166,100))]:
        assert F(36,25)*(1+t/3+t*t/(5*(1-t)))<d
    assert F(189,100)/(1+F(189,100)/F(447,100)**2)<F(174,100)
    assert F(2,3)*3*F(7,66)*(1-F(2,256))**2*F(95,100)>F(18,100)

def main():
    budgets()
    if not __debug__:
        raise RuntimeError("Run without -O")
    left=integral(full(rest(0),F(6,5)),1)
    right=integral(full(rest(2),F(1)),1)
    print("mode",up(left),up(right),flush=True)
    assert left<-F(1,100) and right>F(1,20)
    center=rest(F(87,100))
    upper=full(center,F(6,5))
    bounds=abs_integrals(upper)
    worst=[-10]*4
    for j in range(20,25):
        g=full(center,F(j,20))
        p,d,e,f=[integral(g,h) for h in range(4)]
        expr=[f+9*d/5-31*p/25, 2*p/5-f-9*d/5,e+13*p/20,-e-21*p/20]
        worst=[max(w,x) for w,x in zip(worst,expr)]
    summary=[]
    for w,(a,b) in zip(worst,bounds):
        margin=w+b+a/800+F(1,250)
        summary.append([up(w),up(a),up(b),up(margin)])
    print("bound",json.dumps(summary,separators=(',',':')))
    assert all(row[-1]<0 for row in summary)
if __name__=='__main__':
    main()
