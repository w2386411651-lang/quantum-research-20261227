"""No hardware backend. Test the block identities of factor.md."""
import sys
from pathlib import Path
from fractions import Fraction as F
from math import comb, sqrt, prod
from itertools import combinations, product
from functools import cache
import json
sys.path.insert(0,str(Path(__file__).resolve().parent))
import maps as layout


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def channel(s,length):
    H=layout.hadamard(s)
    d=layout.order(s-1)
    beta=((1+(s-1)/length)**(-.5)-1)/(s-1)
    W=[list(layout.varying_basis(s,i,length)) for i in range(s)]
    error=0.
    entries=0
    perms=layout.matrices(s-1)
    for j in range(s):
        g=[((1 if j<a else -a if j==a else 0)+beta*(s*(j==0)-1))/
            sqrt(a*(a+1)) for a in range(1,s)]
        lam=1+(s/length if j==0 else 0)
        scale=sqrt(dot(g,g))
        gamma=1+1/(length+s-1)
        eigen=s-gamma/lam
        error=max(error,abs(s*lam*scale**2-eigen))
        block=[]
        for p in range(d):
            row=[0.]*d
            for c,A in zip(g,perms):
                y=A[p]
                row[abs(y)-1]+=c*(1 if y>0 else -1)/scale
            block.append(row)
        for p in range(d):
            for q in range(p+1):
                error=max(error,abs(dot(block[p],block[q])-int(p==q)))
        for i in range(s):
            # Direct action on the orthonormal column F M^(-1/2) U[:,j].
            # Its overlap with each raw F_t is sqrt(lam)*U[t,j].
            coeffs=[sum(c[t]*H[t][j] for t in range(s))*sqrt(lam/s)
                    for c,_ in W[i]]
            for p in range(d):
                direct=[0.]*d
                for c,A in zip(coeffs,perms):
                    y=A[p]
                    direct[abs(y)-1]+=c*(1 if y>0 else -1)
                expected_scale=H[i][j]*sqrt(eigen/s)
                error=max(error,max(abs(a-expected_scale*b)
                                    for a,b in zip(direct,block[p])))
                entries+=d
    assert error<1e-11
    return entries,error


def sub(n,k):
    return list(combinations(range(n),k))


def tensor(n,r):
    # Integer differences span H_r. Use all pairs obtained by permuting
    # one half of a disjoint two-list split, with no rank assumptions.
    from itertools import permutations
    result=[]
    for j in sub(n,2*r):
        for tail in permutations(j[r:]):
            vals={}
            for b in product((0,1), repeat=r):
                pick=tuple(sorted((tail[t] if b[t] else j[t]) for t in range(r)))
                vals[pick]=(-1)**sum(b)
            result.append(vals)
    return result


def inner(x,y):
    return sum(v*y.get(k,0) for k,v in x.items())


def drop(x,i):
    return {tuple(j for j in k if j!=i):v for k,v in x.items() if i in k}


def projection(x,i,n,r):
    u=drop(x,i)
    return {k:v for k in sub(n,r) if i not in k and
            (v:=x.get(k,0)+F(sum(u.get(k[:j]+k[j+1:],0)
                                      for j in range(r)),n-2*r+1))}


def examples():
    tests=0
    for n,r in [(5,0),(6,1),(7,2),(9,3)]:
        lo,hi=tensor(n,r),tensor(n,r+1)
        alpha=F(layout.h(n,r),n*layout.h(n-1,r))
        gamma=F(n-2*r+2,n-2*r+1)
        # Deterministic probes on both sides of the same operator.
        for j in range(22):
            x=lo[(7*j+1)%len(lo)]
            z=lo[(5*j+2)%len(lo)]
            y=hi[(13*j+3)%len(hi)]
            t=hi[(11*j+6)%len(hi)]
            ll=lh=hh=0
            for i in range(n):
                a,b=projection(x,i,n,r),projection(z,i,n,r)
                u,v=drop(y,i),drop(t,i)
                assert inner(a,b)==inner(x,z)-gamma*inner(drop(x,i),drop(z,i))
                assert inner(a,u)==inner(x,u)
                ll+=alpha*inner(a,b)
                lh+=inner(a,u)
                hh+=F(inner(u,v),r+1)
                tests+=1
            assert (ll,lh,hh)==(inner(x,z),0,inner(y,t))
    # Rational check of the restriction of the marked phase on normalized
    # inputs, before division by sqrt(p(1-p)) on the high side.
    phase=0
    for r in range(5):
        for w in range(r,125-r):
            a=F(w-r,124-2*r)
            c=1-2*a
            values=[sum(prob*(1-2*i)*(i-a)**k
                        for i,prob in enumerate((1-a,a))) for k in range(3)]
            assert values==[c,-2*a*(1-a),-c*a*(1-a)]
            phase+=1
    return tests,phase


@cache
def mult(sizes,starts,r):
    choices={starts[0]:1}
    used=sizes[0]
    for n,k in zip(sizes[1:],starts[1:]):
        counts={}
        for j,t in choices.items():
            for l in range(min(used-2*j,n-2*k,r-j-k)+1):
                counts[j+k+l]=counts.get(j+k+l,0)+t
        choices=counts
        used+=n
    return choices.get(r,0)


def binary(sizes):
    if len(sizes)<2:
        return set()
    mid=len(sizes)//2
    a,b=sizes[:mid],sizes[mid:]
    return {(sum(a),sum(b),124-sum(sizes))}|binary(a)|binary(b)


def trees():
    peak=cases=0
    sizeset=binary([1]*124)|binary([16]*7+[12])
    for sizes in sorted(sizeset):
        total=[0]*5
        for a in product(*(range(min(k//2,4)+1) for k in sizes)):
            if sum(a)>4:
                continue
            M=[mult(sizes,a,j) for j in range(5)]
            assert all(m<=j+1 for j,m in enumerate(M))
            assert M==[mult(sizes[::-1],a[::-1],j) for j in range(5)]
            peak=max(peak,max(x+y for x,y in zip(M,M[1:])))
            for j in range(5):
                total[j]+=M[j]*prod(layout.h(k,t) for k,t in zip(sizes,a))
            cases+=1
        assert total==[layout.h(124,r) for r in range(5)]
    assert peak<=9
    biggest=0
    for s in (12,16):
        for r in (3,4):
            for d in (2,3,4):
                if d>r:
                    continue
                parts=([4]*(s//4) if d==2 else [6,6] if s==12 else [5,5,6])
                for size in parts:
                    for e in range(d+1):
                        assert size*comb(size-1,e)>=comb(size,e)
                        if d>=3:
                            biggest=max(biggest,size*comb(size-1,e))
                    assert size>F(126-2*r,125-2*r)*d
                for t,u,_ in binary(parts):
                    sizes=(t,u,s-t-u,124-s)
                    total=0
                    for a in product(*(range(min(k//2,d)+1) for k in sizes[:3])):
                        starts=a+(r-d,)
                        m=mult(sizes,starts,r)
                        assert m<=comb(d+2,2)
                        assert m==mult(sizes[::-1],starts[::-1],r)
                        total+=m*prod(layout.h(k,z) for k,z in zip(sizes,a))
                        cases+=1
                    assert total==comb(s,d)
    assert biggest==60
    domain=max(layout.h(124,r)+layout.h(124,r+1) for r in range(4))
    stack=19398251+8*domain+124
    assert domain==9373625 and stack==94387375 and stack<=124*2**20
    return cases,peak,biggest,stack


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    cols,err=0,0.
    for s in (4,12,16):
        for b in (2,3):
            v,e=channel(s,124-s-2*b)
            cols+=v
            err=max(err,e)
    small,phase=examples()
    cases,peak,biggest,stack=trees()
    print(json.dumps(dict(factor_entries=cols, float_error=err, small_probes=small,
          phase_checks=phase, tree_cases=cases, peak_joint_multiplicity=peak,
          largest_plain_leaf=biggest, stack_with_extra_copy=stack, max_order=128)))
