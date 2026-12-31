"""Small exact-arithmetic regression tests of the draft's algebra.

No imports from the analytical bounds. The vector tests use unnormalised,
deliberately asymmetric lists to stress the projection and cancellation step.
They do not simulate a large quantum algorithm or prove an asymptotic bound.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from random import Random


def add(*vecs):
    return tuple(map(sum,zip(*vecs)))


def mul(c,v):
    return tuple(c*x for x in v)


def dot(v,w):
    return sum(x*y for x,y in zip(v,w,strict=True))


def norm2(v):
    return dot(v,v)


def total2(seq):
    return sum(map(norm2,seq))


def layer(n,psi):
    mean=mul(F(1,len(psi)),add(*psi.values()))
    centered={X:add(v,mul(-1,mean)) for X,v in psi.items()}
    j=len(next(iter(psi)))
    den=1 if j==1 else n-2
    linear=[mul(F(1,den),add(*(v for X,v in centered.items() if i in X)))
            for i in range(n)]
    residue={X:add(v,*(mul(-1,linear[i]) for i in X)) for X,v in centered.items()}
    assert norm2(add(*linear))==0
    for i in range(n):
        assert norm2(add(*(v for X,v in residue.items() if i in X)))==0
    c2=total2(residue.values())/(n*(n-1)*(n-2)*(n-3))
    b2=total2(linear)/(n*(n-1))
    assert total2(psi.values())/len(psi)==norm2(mean)+j*(n-j)*(b2+(j-1)*(n-1-j)*c2)
    if j==1:
        assert c2==0
    return mean,linear,c2


def slices():
    rng=Random(20261227)
    comparisons=0
    for n in range(4,11):
        for repeat in range(3):
            # Two work coordinates per address and two for the empty flag.
            ps={j:{X:tuple(F(rng.randint(-9,9),rng.randint(1,5)) for _ in range(2*n+2))
                   for X in combinations(range(n),j)} for j in [1,2]}
            good={j:{X:tuple(x if k//2 in X else F(0) for k,x in enumerate(v))
                     for X,v in ps[j].items()} for j in [1,2]}
            bad={j:{X:add(v,mul(-1,good[j][X])) for X,v in ps[j].items()} for j in [1,2]}
            decomp=[]
            for data in [ps,good,bad]:
                lay={j:layer(n,data[j]) for j in [1,2]}
                decomp.append(lay)
                for i,j in product([1,2],repeat=2):
                    a,b,_=lay[i]
                    u,v,c2=lay[j]
                    linear=sum(dot(x,y) for x,y in zip(b,v))/(n*(n-1))
                    expected=dot(a,u)-i*j*linear+(4*c2 if i==j==2 else 0)
                    actual=sum(dot(r,s) for X,r in data[i].items() for Y,s in data[j].items()
                               if not set(X).intersection(Y))/(comb(n,i)*comb(n-i,j))
                    assert expected==actual
                    if data is good:
                        assert actual==0
                    comparisons+=1
            for j in (1,2):
                w=total2(ps[j].values())
                assert w==total2(good[j].values())+total2(bad[j].values())
                assert norm2(decomp[1][j][0])<=F(j,n)*w/len(good[j])
            A,B,_=decomp[1][1]
            D,G,c2=decomp[1][2]
            for a,b in [(F(3),F(2)),(F(77,13),F(13,11)),(F(1),F(-1))]:
                ma=norm2(add(mul(-a,A),mul(b,D)))
                mb=sum(norm2(add(mul(-a,r),mul(2*b,s))) for r,s in zip(B,G))/(n*(n-1))
                assert ma-mb==-4*b*b*c2
    print('PASS.',comparisons,'disjoint averages, plus energy, projection and cancellation checks.')


def rotations():
    # Coordinates are rescaled by sqrt(j). Then u has components 1/m
    # and physical squared norms are the coordinate sums of squares divided by j.
    count=0
    for j,m in product([1,2],[2,3,5]):
        n=j*m*m
        for P,R in [(F(3,5),F(4,5)),(F(7,25),F(24,25)),(F(0),F(1))]:
            if j==2:
                P=-P
            for p,h in [(F(3,5),F(4,5)),(F(-5,13),F(12,13)),(F(0),F(1))]:
                for s,c in [(F(0),F(1)),(F(9,41),F(40,41)),(F(3,5),F(4,5))]:
                    # Use an arbitrary marked subset, not necessarily consecutive.
                    X={1} if j==1 else {1,n-1}
                    u=(F(1,m),)*n
                    v=tuple(R*p if i in X else F(0) for i in range(n))
                    w=tuple(R*h if i in X else F(0) for i in range(n))
                    old=dot(u,v)/j
                    new=c*old+s*P
                    flag=c*P-s*old
                    rotated=add(v,mul(new-old,u))
                    success=sum(rotated[i]**2+w[i]**2 for i in X)/j
                    leakage=sum(rotated[i]**2+w[i]**2 for i in range(n) if i not in X)/j
                    shift=s*P+(c-1)*R*p/m
                    assert flag==c*P-s*R*p/m
                    assert success+flag**2+leakage==1
                    assert leakage==(1-F(j,n))*shift**2
                    assert leakage<=(s*abs(P)+s*s/m)**2
                    assert norm2(mul(s,u))/j==s*s
                    count+=1
    print('PASS.',count,'flag rotations with explicit marked and unmarked address vectors.')


def signed():
    cnt=0
    rng=Random(1111)
    for n in range(2,10):
        a=[F(1,i+1) for i in range(n-1)]+[F(n)]
        for bad in range(n):
            diag=[F(i+1) for i in range(n-1)]+[F(-1)]
            diag[bad],diag[-1]=diag[-1],diag[bad]
            coeff=a.copy()
            coeff[bad],coeff[-1]=coeff[-1],coeff[bad]
            terms=[x*x/d for x,d in zip(coeff,diag)]
            T=sum(terms)
            assert T<0
            for test in range(10):
                v=[F(rng.randint(-5,5),i+1) for i in range(n)]
                if test==0:
                    v=[x/d for x,d in zip(coeff,diag)]
                u=dot(v,coeff)
                surplus=dot(diag,[x*x for x in v])-u*u/T
                err=[(x-u*y/(T*d))**2 for x,y,d in zip(v,coeff,diag)]
                assert surplus==dot(diag,err) and surplus>=0
                assert dot(map(abs,diag),err)<=sum(map(abs,terms))*surplus/abs(T)
                if test==0:
                    assert surplus==0
                cnt+=1
    print('PASS.',cnt,'signed inequalities, including equality cases.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Use Python 3.10 or later with assertions enabled.')
    slices()
    rotations()
    signed()
