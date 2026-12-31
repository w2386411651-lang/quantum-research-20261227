"""Exact weighted slope exclusion for d^4 y^3 = c T^5(T^2-d^2)^2.
All polynomial coefficients are rational, low power first.
"""
from fractions import Fraction as F
from math import comb, gcd, lcm, prod
from itertools import permutations, combinations
from collections import Counter

def add(f,g):
    if len(f)<len(g):
        f,g=g,f
    a=f.copy()
    for j,c in enumerate(g):
        a[j]+=c
    while a and not a[-1]: a.pop()
    return a

def scale(f,c):
    return [c*x for x in f] if c else []

def mul(f,g):
    if not f or not g: return []
    a=[0]*(len(f)+len(g)-1)
    for i,u in enumerate(f):
        if u:
            for j,v in enumerate(g):
                if v: a[i+j]+=u*v
    return a

def primitive(f):
    if not f:return []
    d=lcm(*(x.denominator for x in f))
    a=[int(d*x) for x in f]
    c=gcd(*a)
    return [x//c for x in a]

def pgcd(f,g):
    while g:
        while len(f)>=len(g):
            f=primitive(add(scale(f,g[-1]),[0]*(len(f)-len(g))+scale(g,-f[-1])))
        f,g=g,f
    return f

def determinant(rows):
    if len(rows)==1:return rows[0][0][:]
    cache={0:[1]}
    for row in rows:
        step={}
        for mask,f in cache.items():
            for j,g in enumerate(row):
                flag=1<<j
                if not mask&flag and g:
                    u=mul(f,g)
                    if (mask>>j).bit_count()%2:u=scale(u,-1)
                    step[mask|flag]=add(step.get(mask|flag,[]),u)
        cache=step
    return cache.get((1<<len(rows))-1,[])

def candidates(m):
    for p in range(m,5*m//4+1):
        for q in range(m,5*m//4+1):
            for t in range(2*p+1):
                req=(60*(p+q)-45*m-12*t+19)//20
                if req>3*min(p,q):continue
                for a in range(max(0,req-2*p),p+1):
                    for b in range(max(a,req-a-p),p+1):
                        for c in range(max(b,req-a-b),p+1):
                            if 30*m*(m-1)+10*(a*a+b*b+c*c)+3*t*t<=60*p*q:
                                yield p,q,(a,b,c),t

def limits(p,q,abc,t):
    for i in range(p+1):
        lower=[max(0,(a-i+2)//3) for a in abc]
        upper=q-max(0,(t-2*(p-i)+4)//5)
        yield lower,max(0,upper+1-sum(lower))

def scaled_taylor(lo,m):
    # coefficient z^k in H(s+z D(s))/H(s); factors ordered -1,0,1
    vals=[[1]]+[[] for j in range(m-1)]
    for a,u in zip(lo,([0,-1,1],[-1,0,1],[0,1,1])):
        for _ in range(a):
            for k in range(m-1,0,-1):
                vals[k]=add(vals[k],mul(vals[k-1],u))
    return vals

def vector_sum(terms,h):
    out=[[] for _ in range(h)]
    for factor,row in terms:
        if factor:
            for k,el in enumerate(row):out[k]=add(out[k],scale(el,factor))
    return out

def residual(m,pars):
    # For each power r of the local x coordinate, solve the first
    # moment equations on a fixed Vandermonde pivot set.
    dim=[d for _,d in pars]
    H=[scaled_taylor(lo,m) for lo,_ in pars]
    levels=[[i for i,d in enumerate(dim) if d>r] for r in range(m)]
    h=sum(max(0,len(L)-(m-r)) for r,L in enumerate(levels))
    assert max(dim)<=m and h>0
    free=0
    unknown=[{} for j in pars]
    extra=[]
    for r,L in enumerate(levels):
        coeff=[]
        for i,Di in enumerate(unknown):
            row=[[] for k in range(h)]
            for j,V in Di.items():
                for k,g in enumerate(V):
                    row[k]=add(row[k],mul(g,H[i][r-j]))
            coeff.append(row)
        piv=L[:m-r]
        for i in L[m-r:]:
            u=[[1] if j==free else [] for j in range(h)]
            free+=1
            unknown[i][r]=u
            coeff[i]=vector_sum([(1,u),(1,coeff[i])],h)
        for i in piv:
            def lag(j):
                return prod(F(j-k,i-k) for k in piv if k!=i)
            unknown[i][r]=vector_sum(((-lag(j),row) for j,row in enumerate(coeff)),h)
        for k in range(m-r-len(piv)):
            extra.append(vector_sum(((j**k*prod(j-i for i in piv),row)
                                     for j,row in enumerate(coeff)),h))
    assert free==h
    return extra,h

def reduce_poles(f):
    if not f:return []
    for a in [-1,0,1]:
        while len(f)>1:
            q=f[:]
            for i in range(len(q)-1,0,-1):
                q[i-1]+=a*q[i]
            if q[0]:break
            f=q[1:]
    return primitive(f)

def check(m,pars):
    V,h=residual(m,pars)
    M=[]
    for row in V:
        d=lcm(*(x.denominator for f in row for x in f))
        M.append([[int(x*d) for x in f] for f in row])
    g=[]
    for j,indices in enumerate(combinations(range(len(M)),h)):
        f=reduce_poles(primitive(determinant([M[k] for k in indices])))
        g=pgcd(g,f)
        if len(g)==1:return h,j+1
        if j>=180: break
    raise ValueError((m,pars,h,g))

def main():
    stats=Counter()
    blocks=[]
    for m in [4,8,12,16]:
        for p,q,abc,t in candidates(m):
            stats['raw']+=1
            pars=list(limits(p,q,abc,t))
            dims=[d for _,d in pars]
            if not dims[0] or not dims[-1] or sum(u>0 for u in dims)<=m:continue
            stats['shapes']+=1
            if 15*(p+q)-5*sum(abc)-3*t!=45*m//4:continue
            print(m,p,q,abc,t,dims)
            for a in sorted(set(permutations(abc))):
                h,j=check(m,list(limits(p,q,a,t)))
                blocks.append((m,p,q,a,t,h,j))
                stats['ranks']+=1
                stats['minors']+=j
    print(dict(stats))
    print(blocks)
if __name__=='__main__':
    if not __debug__: raise RuntimeError("Assertions required")
    main()
