"""Finite arithmetic tests for cut.md and correct.md, stdlib, no oracle calls."""
from fractions import Fraction as F
from math import prod, comb, lcm
import json


def line(m, q, top, z, naive=False):
    """Integer coordinates with common denominator. 2 channels per level."""
    a, b = [1]+[0]*top, [0]*(top+1)
    den = 1
    W = [1]
    for r in range(top):
        W.append(W[-1]*((m-r)**2-z*z))
    multiple = lcm(*range(m-top,m+1))
    for t in range(q):
        # Constant orthogonal changes of coordinates; both signs and order vary.
        for r in range(top+1):
            c,d = (3,4) if (t+2*r)%3 else (4,-3)
            if (r+t)%2:
                d = -d
            a[r],b[r] = c*a[r]-d*b[r],d*a[r]+c*b[r]
        b[0] *= multiple
        for r in range(top):
            M = m-r
            u,v = a[r],b[r+1]
            a[r] = multiple//M*(z*u-(M*M-z*z)*v)
            b[r+1] = multiple//M*(-u-z*v)
        a[top] *= multiple if naive else z*(multiple//(m-top))
        den *= 5*multiple
        mass = sum(w*(x*x+y*y) for w,x,y in zip(W,a,b))
        yield list(zip(a,b)),den,mass


def cut():
    trace=central=defects=polys=0
    for m in [8,12,16,23]:
        q=m-1
        for L in range(1,min(8,q-1)):
            for k in range(L+1):
                for z in (m-k,k-m):
                    for full,short,bad in zip(line(m,q,q,z),line(m,q,L,z),line(m,q,L,z,True)):
                        u,den,U=full
                        v,d,V=short
                        assert U==den*den and V==d*d
                        # Common denominators per trajectory, compare every live component.
                        for r in range(k+1):
                            for c in (0,1):
                                assert u[r][c]*d==v[r][c]*den
                        if z==L-m and any(bad[0][0][c]*d!=v[0][c]*bad[1] for c in (0,1)):
                            defects+=1
                        trace+=1
            values=[]
            for i in range(2*(m-L)*3+1):
                z=F(i,3)-(m-L)
                for v,d,V in line(m,q,L,z):
                    assert 0<=V<=d*d
                    central+=1
            # q+2 equally spaced outputs: order q+1 difference vanishes.
            for i in range(q+2):
                states=list(line(m,q,L,i))
                values.append(states[-1][0][0])
            for c in (0,1):
                assert sum((-1)**i*comb(q+1,i)*v[c] for i,v in enumerate(values))==0
                polys+=1
    assert defects>0
    return dict(boundary_steps=trace,central_steps=central,degree_checks=polys,naive_failures=defects)


def chebyshev(degree,x):
    a,b=F(1),x
    for i in range(degree):
        a,b=b,2*x*b-a
    return a


def isolate():
    tests=zeroes=separations=0
    for S in [(1,),(1,3),(1,2,3,4),(2,7,8),(1,9,25),(1,3,5,7,9),(3,8,14,31,44)]:
        L,s=max(S),len(S)
        P=max(abs(r-1)+1+2*(sum(j>=r for j in S)-1) for r in range(L+1))
        C=F(1,2*(L+1)*16**(L+s+1))
        for length in [1,2,5,11]:
            m=200*L*length**2+17
            u2=F(2*length**2,m)
            assert 100*L*u2<=1 and m>=4*L
            def cs(j,r):
                return chebyshev(length,F(m-j,m-r))
            c={j:cs(j,0) for j in S}
            for i in S:
                for j in S:
                    if i<j:
                        assert 1>=c[i]>c[j]>0 and c[i]-c[j]>=(j-i)*u2/8
                        separations+=1
            for k in S:
                for r in range(k+1):
                    support=[j for j in S if j>=r]
                    h=[F(1)]
                    for j in support:
                        if k!=j:
                            h=[(x-c[j]*y)/(1+abs(c[j])) for x,y in zip([0]+h,h+[0])]
                    assert sum(map(abs,h))<=1
                    for j in support:
                        t=sum(x*c[j]**i for i,x in enumerate(h))
                        if j!=k:
                            assert t==0
                            zeroes+=1
                        else:
                            p=F(1,4*(L+1)**2)
                            edges=[0] if r==0 else list(range(1,r))
                            for edge in edges+[0]:
                                d2=1-cs(k,edge)**2
                                assert d2>=u2/4
                                p*=d2
                            assert p*t*t>=C*C*u2**P
                            tests+=1
    return dict(targets=tests,other_zeros=zeroes,cosine_gaps=separations)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('requires assertions')
    print(json.dumps(dict(**cut(), **isolate())))
