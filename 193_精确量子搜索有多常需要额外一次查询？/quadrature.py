"""Exact interpolatory quadrature on 128 panels, with a Cauchy tail."""
from fixed import C, I, F, PI, S, prod, radius
from math import lcm

COUNT=128
POS=[99946,99518,98664,97388,95694,93591,91086,88192,84920,81285,77301,72986,68359,63439,58248,52807,47140,41271,35225,29028,22708,16290,9802,3272]


def rule():
    # Any distinct rational nodes work, provided the computed weights
    # are all positive. The test does not rely on a trigonometric library.
    scale=100000
    points=sorted(POS+[-u for u in POS])
    m=len(points)
    assert m==48 and len(set(points))==m and max(map(abs,points))<scale
    L=lcm(*range(1,m+1))
    for x in points:
        # Numerator polynomial of the Lagrange basis in s, |s|<=1.
        p=[1]
        for y in points:
            if x==y: continue
            p=[a*scale-b*y for a,b in zip([0]+p,p+[0])]
        den=prod(x-y for y in points if x!=y)
        weight=F(sum(p[j]*(L//(j+1)) for j in range(0,m,2)),L*den)
        assert weight>0
        yield F(x,scale),weight


def nodes():
    pairs=list(rule())
    assert sum(w for x,w in pairs)==1
    for k in range(48):
        assert sum(w*x**k for x,w in pairs)==(F(1,k+1) if k%2==0 else 0)
    for j in range(COUNT):
        for x,w in pairs:
            yield I((2*j+1+x)/(2*COUNT)),I(w/COUNT)


# With |s-s0|<=1/32 and s0 in [0,1], all integrands below, including
# parameter derivatives, are analytic and bounded by 10^6 (see text).
TAIL=radius(F(2*10**6*8,7*8**48))


def periods(par,epsilon=I(0),derivatives=True):
    h,a,c,d=par
    assert all(I(l).lo<=v.lo<=v.hi<=I(u).hi for v,l,u in
               zip(par,['1.21','1.45','1.06','1.52'],
                       ['1.23','1.47','1.09','1.55']))
    assert 0<=epsilon.lo<=epsilon.hi<=S//10000
    z=C(c,d)
    imag=C(0,1)
    ncol=6 if derivatives else 1
    accum=[[I(0) for j in range(ncol)] for i in range(4)]
    roots=[I(1),I(2).sqrt()]
    for s,weight in nodes():
        y=s*s
        for k in (0,1):
            u=(k+1)*y
            J=u-c
            R=J*J+d*d
            T=1-epsilon*u
            N=u-a
            base=2*roots[k]*weight*(R*T).sqrt().inv()
            H=h*base
            v=H*N
            row=accum[k]
            row[0]+=v
            if derivatives:
                A=v/R
                row[1]+=base*N
                row[2]-=H
                row[3]+=A*J
                row[4]-=A*d
                row[5]+=v*u/(2*T)
        B=1+y
        L=B*B
        r=4*y
        W=z.conj()*L-z*r
        K=L-z*(epsilon*r)
        N=z*r-a*L
        base=(W*K).sqrt().inv()*(4*weight/B)
        H=base*h
        v=H*N
        accum[2][0]+=v.x
        accum[3][0]+=v.y
        if derivatives:
            E=v*W.inv()*I('0.5')
            G=v*K.inv()*(r/2)
            X=H*r+G*epsilon
            partials=(base*N,-H*L,X-E*(L-r),imag*(X+E*(L+r)),G*z)
            for j,P in enumerate(partials,1):
                accum[2][j]+=P.x
                accum[3][j]+=P.y
    for i,row in enumerate(accum):
        row[0]+=[PI/2,PI/2,PI,I(0)][i]
        for j in range(ncol):
            row[j]+=TAIL
    return [r[0] for r in accum],[r[1:5] for r in accum],[r[5] for r in accum if len(r)>5]
