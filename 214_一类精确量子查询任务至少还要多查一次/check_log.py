"""Exact checks for log.md. pi is scaled out of the independent variable."""
from fractions import Fraction as F
from math import comb, factorial, prod
from itertools import combinations
import json

def conv(u,v,k):
    return sum(a*v[k-j] for j,a in enumerate(u[:k+1]) if k-j<len(v))

def inverse_series(A):
    # dw/dz=1+g sec^2 w, with z = pi*u.
    g=1/(A*A)-1
    # r=tan(w), c=cos(w), y=A sin(w)
    r,c,y=[F(0)],[F(1)],[F(0)]
    rr,rp,cp,yp=[],[],[],[]
    for k in range(41):
        rr.append(conv(r,r,k))
        v=F(k==0)
        # r'=(1+r^2)(1+g+g*r^2)
        rp.append((1+g)*v+(1+2*g)*rr[k]+g*conv(rr,rr,k))
        r.append(rp[k]/(k+1))
        cp.append(-((1+g)*y[k]+g*conv(y,rr,k))/A)
        yp.append(A*((1+g)*c[k]+g*conv(c,rr,k)))
        c.append(cp[k]/(k+1))
        y.append(yp[k]/(k+1))
    # Independent differential identity (A^2-y^2)*y'^2=(1-y^2)^2.
    v=[F(k==0)-conv(y,y,k) for k in range(41)]
    a=[z for z in v]
    a[0]=A*A
    z=[conv(yp,yp,k) for k in range(41)]
    for k in range(41):
        assert conv(a,z,k)==conv(v,v,k)
    assert all(x==0 for x in y[::2])
    assert all(x>0 for x in y[11::2])
    return len(z)

def factorial_test():
    count=0
    for n in range(2,8):
        for seq in combinations(range(12),n):
            k=n-1
            V=prod(b-a for a,b in combinations(seq,2))
            weights=[V//prod(x-y for y in seq if x!=y) for x in seq]
            assert all(sum(w*x**j for w,x in zip(weights,seq))==0 for j in range(k))
            assert sum(w*x**k for w,x in zip(weights,seq))==V
            assert V==factorial(k)*sum(w*comb(x,k) for w,x in zip(weights,seq))
            count+=1
    return count

def sampling():
    cases=0
    for q in (1,2,3,5,10):
        N=8*q
        for j in range(7):
            rho=F(1,4**j)
            D=64*N*4**j
            P=F(comb(8*N,N),comb(D,N))
            assert P>=(rho/16)**N
            assert F(1,3)-F(1,8)>F(1,6)
            cases+=1
    return cases

if __name__=='__main__':
    if not __debug__:raise RuntimeError("assertions required")
    print(json.dumps(dict(phase_coefficients=sum(inverse_series(F(a,100))
        for a in (60,70,75,80,85,87,89,90,91,92,93,94,95)),
        moment_cancellations=factorial_test(),sampling=sampling()),sort_keys=True))
