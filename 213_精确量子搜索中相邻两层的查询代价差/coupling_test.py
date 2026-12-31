"""Exact finite mode and two-coordinate tests, no numerical integrator."""
from fractions import Fraction as Q
from collections import defaultdict
from math import comb


def add(*args):
    out=defaultdict(Q)
    for p in args:
        for a,b in p.items():
            out[a]+=b
    return {a:b for a,b in out.items() if b}


def scale(p,c):
    return {j:x*c for j,x in p.items() if x*c}


def mul(p,q):
    out=defaultdict(Q)
    for j,a in p.items():
        for k,b in q.items():
            out[j+k]+=a*b
    return add(out)


def cosine(k):
    return {0:Q(1)} if k==0 else {k:Q(1,2),-k:Q(1,2)}


def mode_test():
    cases=0
    for t in (1,2,5,7):
        ss=mul(cosine(t),cosine(t))
        sine=add(cosine(0),scale(ss,-1))
        for sigma in (9*t,11*t+3,21*t):
            e=scale(cosine(sigma-4*t),Q(1,1024))
            for k in range(sigma+1):
                weight=min(Q(1),max(Q(0),Q(k-(sigma-3*t),t)))
                g=cosine(k)
                dh=scale(cosine(k-2*t),2*weight)
                d=add(dh,scale(cosine(2*t),Q(-1,7)))
                U=add(g,scale(mul(sine,d),2))
                V=add(g,scale(mul(ss,d),-2))
                u=mul(sine,e)
                v=scale(mul(ss,e),-1)
                assert add(mul(ss,U),mul(sine,V))==g
                assert not add(mul(ss,u),mul(sine,v))
                for p in [U,V,u,v,dh]:
                    assert all(abs(j)<=sigma-2*t for j in p)
                cases+=1
    return cases


def hermite():
    # Verify -H_k''+2xH_k'=2kH_k, and e^{-x^2} weighted inner products divided by sqrt(pi).
    pol=[{0:Q(1)},{1:Q(2)}]
    x={1:Q(1)}
    for k in range(1,33):
        pol.append(add(scale(mul(x,pol[k]),2),scale(pol[k-1],-2*k)))
    def diff(p):return {k-1:k*v for k,v in p.items() if k}
    mom=[Q(1)]
    for j in range(1,len(pol)):
        mom.append(mom[-1]*Q(2*j-1,2))
    cases=0
    norm=1
    for i,p in enumerate(pol):
        if i: norm*=2*i
        assert add(scale(diff(diff(p)),-1),scale(mul(x,diff(p)),2))==scale(p,2*i)
        for j,q in enumerate(pol[:i+1]):
            ip=sum(v*mom[k//2] for k,v in mul(p,q).items() if k%2==0)
            assert ip==(norm if i==j else 0)
            cases+=1
    return len(pol),cases


def outputs():
    count=0
    for k in range(1,24):
        t=Q(k,24)
        c=(1-t*t)/(1+t*t)
        s=2*t/(1+t*t)
        assert c*c+s*s==1
        for g in (0,Q(1,20),Q(1,3)):
            for d in (Q(1,9),Q(-1,6),Q(5,48)):
                for eps in (Q(-1,20),Q(1,50)):
                    U=(g+2*s*s*d,s*s*eps)
                    V=(g-2*c*c*d,-c*c*eps)
                    assert max(sum(y*y for y in p) for p in [U,V])<=1
                    for u,v,target in zip(U,V,(g,0)):
                        a,b=c*u,s*v
                        assert c*a+s*b==target
                        assert target**2+(-s*a+c*b)**2==a*a+b*b
                    count+=1
    return count


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    print('PASS. Frequency and cancellation identities',mode_test())
    print('PASS. Output pairs and norm checks',outputs())
    print('PASS. Hermite equations and Gaussian inner products',hermite())
