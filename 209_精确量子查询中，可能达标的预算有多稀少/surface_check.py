"""Exact checks for the two determinant arguments and the overlap of rank proofs."""
from collections import Counter
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
import osculate
from curve import direct

def weight(B):
    N=W=0
    for k in range(3*B//5+1):
        v=B-(5*k+2)//3
        for j in range(min(v+1,4 if k>=3 else v+1)):
            h=v-j+1
            N+=h
            W+=3*h*(h-1)//2+(3*j+5*k)*h
    u=(isqrt(8*N+1)-1)//2
    J=u*(u+1)*(u-1)//3+u*(N-u*(u+1)//2)
    return N,W,J

def direct_count(B):
    weights=[3*(i+j)+5*k for k in range(3*B//5+1)
             for j in range(B+1) if k<3 or j<4 for i in range(B-j+1)
             if 3*(i+j)+5*k<=3*B]
    N=len(weights)
    used=0
    J=0
    for a in range(N):
        terms=min(a+1,N-used)
        J+=a*terms
        used+=terms
        if used==N:break
    return N,sum(weights),J

def slope_bounds():
    # Check the order of all numbers in the two finite reductions.
    first={(m,p,q,a,t) for m in range(1,17) for p,q,a,t in osculate.candidates(m)}
    second=set(direct.cases())
    assert first==second and len(first)==65
    profiles=Counter()
    for m,p,q,a,t in sorted(first):
        dim=[h for _,h in osculate.limits(p,q,a,t)]
        assert direct.admissible(m,p,q,a,t)==bool(dim[0] and dim[-1] and sum(bool(h) for h in dim)>m)
        if direct.admissible(m,p,q,a,t):
            profiles[m]+=1
    assert sum(profiles.values())==15
    print("agreed raw tuples",len(first),"shapes by multiplicity",dict(profiles))
    # Cauchy and quadratic maximization, including the equality case.
    assert 3*3+F(9,25)*10==F(63,5)
    for j in range(1,250):
        z,H=F(13*j,25),F(5*j+3,7)
        assert z*z/2-(3*z-H)**2/F(63,5)==5*H*H/27-F(3,14)*(z-10*H/9)**2
    assert F(5,27)*F(9,4)**2==F(15,16)
    assert F(27,5)*F(16,17)>F(169,75)**2
    for m in range(1,17):
        assert F((45*m)//4+1,5*m)>=F(169,75)
    assert F(5,27)<F(4,9)**2 and F(5,27)<F(75,169)**2

def jets():
    # Explicit truncated monomial ideals (x^a y^b) * (x^u,y^v).
    checks=0
    for a,b,u,v in [(0,0,1,1),(1,0,2,4),(1,1,2,3),(3,2,4,3),(2,8,6,3)]:
        counts=[]
        M=a+b
        for d in range(60):
            counts.append(sum(not(i>=a and d-i>=b and (i>=a+u or d-i>=b+v))
                              for i in range(d+1)))
            if d>=M+u+v:
                assert sum(counts)==comb(d+2,2)-comb(d-M+2,2)+u*v
                assert counts[d]==M
            checks+=1
    print("truncations",checks)

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Assertions required")
    for B in [*range(1,38),120,150,210]:
        assert direct_count(B)==weight(B)
    N,W,J=weight(150)
    assert (N,W,J)==(58761,17799804,13370718)
    assert 4*J-3*W==83460
    print("first determinant: N, triple weight, Taylor degree sum",N,W,J)
    slope_bounds()
    jets()
