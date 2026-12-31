"""Exact finite checks on the lifted-coordinate norm formula and query 5.

This evaluates the count-orbit equations, not a 28-qubit statevector.
See audit.md for which identities still use the analytic proof.
"""
from math import comb, factorial, prod
from fractions import Fraction as F
from functools import cache
from pathlib import Path
import json, runpy

ROOT = Path(__file__).resolve().parent
REFERENCE = runpy.run_path(str(ROOT/'prior/prior/finite/uniform.py'))
REPLAY = runpy.run_path(str(ROOT/'prior/prior/finite/replay.py'))


def C(n,k):
    return comb(n,k) if 0<=k<=n else 0


def fall(n,j):
    return factorial(j)*C(n,j)


def h(n,b):
    return C(n,b)-C(n,b-1)


def gram(n,b,w):
    return F(h(n,b)*C(n-2*b,w-b),C(n,w))


def inverse(M):
    n=len(M)
    A=[list(a)+[F(int(i==j)) for j in range(n)] for i,a in enumerate(M)]
    for j in range(n):
        pivot=A[j][j]
        assert pivot>0
        A[j]=[x/pivot for x in A[j]]
        for r in range(n):
            if r!=j:
                coeff=A[r][j]
                A[r]=[x-coeff*y for x,y in zip(A[r],A[j])]
    return [row[n:] for row in A]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


@cache
def counts(p,c,d):
    return [u for u in range(d+1) if u<=c and d-u<=p-c]


@cache
def system(length,p,c,d):
    values=counts(p,c,d)
    mult=[C(c,u)*C(p-c,d-u) for u in values]
    assert sum(mult)==C(p,d)
    def entry(u,v):
        val=F(0)
        for j in range(d+1):
            k=d-j
            incidence=sum(C(u,z)*C(d-u,k-z)*C(c-z,v-z)*
                          C(p-c-k+z,d-v-k+z) for z in range(k+1))
            val+=F(incidence,C(length,j))
        return val
    M=[[entry(u,v) for v in values] for u in values]
    assert all(mult[i]*M[i][j]==mult[j]*M[j][i]
               for i in range(len(M)) for j in range(len(M)))
    inv=inverse(M)
    return mult,inv


@cache
def multiplier(N,b,a,p,c,d):
    if d==0:
        return F(1)
    if a<b or N-a<b:
        return F(0)
    L=N-2*b
    mult,inv=system(L,p,c,d)
    f=[sum(F((-1)**j*C(a-b,j)*C(u,d-j),C(L,j)) for j in range(d+1))
       for u in counts(p,c,d)]
    value=sum(m*x*dot(row,f) for m,x,row in zip(mult,f,inv))
    assert value>=0
    return value


def audit():
    totals={}
    situations=0
    recoupled=0
    for s in (12,16):
        N=124-s
        p=s-1
        for r in (3,4):
            for a in range(N+1):
                for c in range(p+1):
                    pieces=[]
                    for d in range(r+1):
                        b=r-d
                        base=gram(N,b,a)
                        value=base*multiplier(N,b,a,p,c,d)
                        pieces.append(value)
                        if d==2:
                            for z in range(4):
                                if not 0<=c-z<=p-3:
                                    continue
                                other=F(0)
                                for j in range(3):
                                    part=base*multiplier(N,b,a,p-3,c-z,j)
                                    other+=part*multiplier(120,b+j,a+c-z,3,z,2-j)
                                assert other==value,(s,r,a,c,z)
                                recoupled+=1
                    total=sum(pieces)
                    assert total==gram(123,r,a+c)
                    norm=total*fall(123,2*r)/h(123,r)
                    assert norm==fall(a+c,r)*fall(123-a-c,r)
                    key=(r,a+c)
                    assert key not in totals or totals[key]==norm
                    totals[key]=norm
                    situations+=1
    return totals,situations,recoupled


def rotated(a,b,t):
    u=10**11
    q=u*u+t*t
    return ((u*u-t*t)*a-2*u*t*b)/q, (2*u*t*a+(u*u-t*t)*b)/q


def recompute(w,norms):
    z=62-w
    v=[F(1)]+[F(0)]*9
    params=iter(REFERENCE['T'])
    for j in (1,2,3,3):
        for r in range(4):
            t=62-r
            a,b=v[2*r:2*r+2]
            v[2*r:2*r+2]=[(z*a-(t-z)*(t+z)*b)/t,(a+z*b)/t]
        for i in (3,5,7):
            v[i],v[i+1]=v[i+1],v[i]
        for r in range(1,j+1):
            v[2*r-1:2*r+1]=rotated(*v[2*r-1:2*r+1],next(params))
    assert v[7]==v[9]==0
    a,c=rotated(v[0],0,next(params))
    b,d=rotated(v[1],0,next(params))
    terms=[(0,1,a,b),(0,-1,c,d)]+[(r,(-1)**(r-1),v[2*r],v[2*r+1])
                                   for r in range(1,5)]
    # Sum squared lengths for each possible value at an address.
    answer=F(0)
    length=F(0)
    for bit,num in [(0,124-w),(1,w)]:
        if num==0:
            continue
        u=w-bit
        sigma=1-2*bit
        for r,sign,a,b in terms:
            norm=norms[r,u] if r>=3 else fall(u,r)*fall(123-u,r)
            local=(a+(z-(62-r)*sigma)*b)**2*norm/(124-2*r)
            length+=num*local
            answer+=num*sign*sigma*local
    assert length==1
    return answer


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("assertions required")
    norms,count,recoupled=audit()
    assert len(norms)==248
    errors={}
    for w in range(125):
        ans=recompute(w,norms)
        replay,_=REPLAY['run'](w)
        assert ans==REFERENCE['amplitude'](w)==replay
        if min(w,124-w) in (0,1,9,24,41):
            error=(1-ans*ans) if w in (0,124) else ans*ans
            assert 0<=error<=REFERENCE['BMIN']**2
            errors[w]=error
    maxw=max(errors,key=errors.get)
    print(json.dumps(dict(weights=125, comparisons=250, address_splits=count,
                    subgroup_counts=recoupled, norm_systems=system.cache_info().currsize,
                    promised_weights=sorted(errors), max_error_at=maxw,
                    worst_error_times_1e20_ceil=-((-errors[maxw]*10**20)//1),
                    bound_times_1e20=2303143**2)))
