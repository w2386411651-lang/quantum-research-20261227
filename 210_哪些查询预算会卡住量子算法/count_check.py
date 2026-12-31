"""Exact small checks for density.md and constant.md, using the standard library."""
from fractions import Fraction as F
from math import comb
import json

def indices(B, diagonal):
    return [(i,j) for j in range(3*B//5+1) for i in range((3*B-5*j)//3+1)
            if j<3 or (not diagonal and i<4)]

def exact_sum(B, diagonal):
    N = W = 0
    for j in range(3):
        k=(3*B-5*j)//3+1
        N+=k
        W+=k*(3*(k-1)+10*j)//2
    if not diagonal:
        for i in range(4):
            t=(3*B-3*i)//5
            if t>=3:
                N+=t-2
                W+=3*i*(t-2)+5*(t*(t+1)//2-3)
    return N,W

def rank(cols):
    basis={}
    for col in cols:
        v=col.copy()
        while v:
            k=max(v)
            if k not in basis:
                basis[k]={p:F(x,v[k]) for p,x in v.items() if x}
                break
            scale=v[k]
            for p,x in basis[k].items():
                u=v.get(p,0)-x*scale
                if u: v[p]=u
                elif p in v: del v[p]
    return len(basis)

def functions(B):
    # Expand z^i F^j in the basis 1,F,F^2 after reducing the cubic.
    # Fixed budget: F^3=(1-z^2)^2/z^4. Diagonal H=0: F^3=const*z^5.
    for diagonal in (True,False):
        cols=[]
        for i,j in indices(B,diagonal):
            q,k=divmod(j,3)
            if diagonal:
                cols.append({(k,i+5*q):1})
            else:
                cols.append({(k,i-4*q+2*t):(-1)**t*comb(2*q,t) for t in range(2*q+1)})
        assert rank(cols)==len(cols)

def arithmetic():
    cases=0
    for n in range(2,80):
        for d in range(2,43):
            T=n+d
            v=n+1
            e=2*d-1-v
            assert e==2*T+1-3*v and e+2==2*d-n==3*d-T
            b=F(d,T)
            a2=1-b*b
            # Cubes of the two normalizing factors after the leading δ term.
            assert F(T**4,1)/(b**2*a2**2)==(F(T**3,1)/b**2)**3/(T**5*(a2/b**2)**2)
            X=T-1
            u,z,H=F(n,X),F(d,X),F(e+2,X)
            assert (u+z)**5*(u*(u+2*z))**2/z**4==(3*z-H)**5*(2*z-H)**2*(4*z-H)**2/z**4
            assert F(T,X)**5*(a2/b**2)**2==(u+z)**5*(u*(u+2*z))**2/z**4
            # Directional derivative identity in constant.md, section 3.
            val=(2-b-7*b*b)/(3*b*(1+b))
            assert (2+val)/(1-b)-2/b == -4/(3*b)+1/(1-b)+2/(3*(1+b))
            cases+=1
    N,T,v=1944,237,157
    d=T+1-v
    assert d==3**4 and 3*(T//3)==T and N>2*T
    assert 2*T+1==475 and 2*T+1-v==318 and N-d==1863
    assert 4*T>=11*d and N%(9*d)==486 and 486>=2*d-1
    assert (7*d+3)//4==142<v
    return cases

def bounds():
    for B in range(4,100):
        for diagonal in (True,False):
            I=indices(B,diagonal)
            N,W=exact_sum(B,diagonal)
            assert (N,W)==(len(I),sum(3*i+5*j for i,j in I))
            assert max(i for i,j in I)*3+9*B+4*B<=16*B
    for B in range(4,41):
        functions(B)
    # The two sums are linear and quadratic in B on each residue class mod 15.
    for b in range(8,23):
        for diag,target in ((True,F(1,3)),(False,F(5,27))):
            (n0,w0),(n1,w1),(n2,w2)=[exact_sum(b+15*k,diag) for k in range(3)]
            assert n2+n0==2*n1
            assert F(w2-2*w1+w0,3*(n1-n0)**2)==target
    for diag,target in ((True,F(1,3)),(False,F(5,27))):
        n,w=exact_sum(10000,diag)
        assert abs(F(2*w,3*n*(n-1))-target)<F(1,1000)
    return {"rank_tables":74,"weights":192,"residue_classes":30}

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(json.dumps(dict(identities=arithmetic(),**bounds())))
