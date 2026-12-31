"""Verify uniform bounds on the extremal detector parameters, not sample lengths.

Only the Python 3.10+ standard library is needed. Every real operation used
for an enclosure is rounded outwards. See parameters.tex for the identities.
"""
from decimal import Decimal as D, getcontext, ROUND_HALF_EVEN

getcontext().prec = 26
getcontext().rounding = ROUND_HALF_EVEN
getcontext().Emin = -100
getcontext().Emax = 100


class Empty(Exception):
    pass


class I:
    """Closed real interval. Inputs are exact integers, decimals or strings."""
    __slots__ = ('l','u')

    def __init__(self,l,u=None):
        if isinstance(l,I):
            assert u is None
            self.l,self.u = l.l,l.u
        else:
            self.l,self.u = D(l),D(u if u is not None else l)
        assert self.l <= self.u

    def cut(self,y):
        l,u = max(self.l,y.l),min(self.u,y.u)
        if l > u:
            raise Empty
        return I(l,u)

    def __add__(x,y):
        y=I(y)
        return I((x.l+y.l).next_minus(),(x.u+y.u).next_plus())

    __radd__=__add__

    def __neg__(x):
        return I(x.u.copy_negate(),x.l.copy_negate())

    def __sub__(x,y):
        return x+(-I(y))

    def __rsub__(x,y):
        return I(y)+(-x)

    def __mul__(x,y):
        y=I(y)
        v=(x.l*y.l,x.u*y.l,x.l*y.u,x.u*y.u)
        return I(min(v).next_minus(),max(v).next_plus())

    __rmul__=__mul__

    def __truediv__(x,y):
        y=I(y)
        assert y.l>0
        return x*I((1/y.u).next_minus(),(1/y.l).next_plus())

    def __rtruediv__(x,y):
        return I(y)/x

    def sq(x):
        return x*x

    def sqrt(x):
        assert x.l>=0
        return I(x.l.sqrt().next_minus(),x.u.sqrt().next_plus())

    def log(x):
        assert x.l>0
        return I(x.l.ln().next_minus(),x.u.ln().next_plus())

    def exp(x):
        return I(x.l.exp().next_minus(),x.u.exp().next_plus())

    def __repr__(x):
        return '[%s, %s]'%(x.l,x.u)


def hull(values):
    return I(min(v.l for v in values),max(v.u for v in values))


def check_pi():
    # Machin's identity using alternating arctangent series.
    def atan(m):
        s=sum(I((-1)**i)/((2*i+1)*m**(2*i+1)) for i in range(16))
        return s+I(0,1)/(33*m**33)
    z=16*atan(5)-4*atan(239)
    assert PI.l < z.l <= z.u < PI.u


PI=I('3.14159265358979323846','3.14159265358979323847')
T=129
J=16
DELTA=I(0,(1/I(11029)).u)
Z=I('5.604')
HALF=I('.5')
TARGET=I('5.55')


def g(x):
    return (x-1)*(x-2)/2


def Dlog(x):
    return 1/(x-1)+1/(x-2)


def sin_ratio(i):
    # (sin y/y)^2 for 0 <= y <= (i+3/2)*pi/(2T).
    v=(((i+I('1.5'))*PI/(2*T)).sq()/6).u
    return I((1-I(v)).sq().l,1)


def ideal_sum():
    # Sum of 1/B_i over the last t-2 Chebyshev roots, divided by h^2.
    return 2-sum(1/(((I(i)+HALF)*PI/2).sq()*sin_ratio(i-1)) for i in (0,1))


BASE=ideal_sum()
ANGLES=[(I(i)+I('1.5'))*PI/2 for i in range(1,J+1)]
RATIOS=[sin_ratio(i) for i in range(1,J+1)]
SQRT2=I(2).sqrt()


def log_tail_and_derivative(x,roots,rtail,tail):
    # W=sum(-log(1-x/r)-x/r), W'=sum x/(r(r-x)).
    # x must be strictly below the first root.
    assert x.u<roots[0].l and x.u<rtail.l
    w=dw=I(0)
    for r in roots:
        u=x/r
        # Evaluate the monotone function at each endpoint separately.
        low,high=I(u.l),I(u.u)
        w=w+I((-(1-low).log()-low).l, (-(1-high).log()-high).u)
        dw=dw+x/(r*(r-x))
    remainder=tail/(1-x/rtail)
    return w+I(0,(x.sq()*remainder/2).u),dw+I(0,(x*remainder).u)


def derivative_tail(x,roots,rtail,tail):
    u=sum(x/(r*(r-x)) for r in roots)
    return u+I(0,(x*tail/(1-x/rtail)).u)


def step(h,s,a,roots,ideal,top):
    rtail=(I(J+1)/h).sq()
    tail=h.sq().sq()/(3*J**3)
    # sigma is the ideal grid sum plus a nonnegative displacement.
    main=h.sq()*BASE
    if top is None:
        s=s.cut(I(main.l,1))
    else:
        small,tail_shift=top
        extra=sum(b/(r*u) for b,r,u in zip(small,roots,ideal))
        s=s.cut(main+extra+I(0,(tail_shift*tail).u))
    W,dW=log_tail_and_derivative(Z,roots,rtail,tail)
    height=(g(Z).log()-W)/Z
    slope=Dlog(Z)-dW
    # Concavity upper bound at the unknown first contact z; z >= 3.
    curvature=2/(I(roots[0].u)-1).sq()
    diff=slope-height
    error=(diff.sq()/(6*curvature)).u
    s=s.cut(I(height.l,(height+error).u))
    # g'(a)/g(a) = sigma + W'(a).
    d=s+derivative_tail(a,roots,rtail,tail)
    a=a.cut(I('1.5')-d/(4+2*(4+d.sq()).sqrt()))
    v1=(s+log_tail_and_derivative(I(1),roots,rtail,tail)[0]).exp()
    v2=(2*s+log_tail_and_derivative(I(2),roots,rtail,tail)[0]).exp()/SQRT2
    R0=2*h.sq()*a.sq()/(I('1.5')+s)
    R1=4*h.sq()*(a-1).sq()*v1.sq()/(1-DELTA)
    R2=4*h.sq()*(2-a).sq()*v2.sq()/(1-2*DELTA)
    R0=R0.cut(2*R1-R2+2)
    R1=R1.cut((R0+R2-2)/2)
    R2=R2.cut(2*R1-R0+2)
    c=(1+R0-R1)/2
    c=c.cut((3+R1-R2)/2)
    d2=(R0-c.sq()).cut(I(0,100))
    lam=a-c
    # If a>c is not yet certified, refine using only the elementary bounds.
    if lam.l <= 0 or c.l<=0 or c.u>=roots[0].l:
        return s,a,roots,top,None
    # Bounds for 1-(x-a)/sqrt(R), valid at x >= first free root.
    m=I(roots[0].l)
    v=1-c/m
    lo=(lam*c+HALF*d2*(1-a/m)/(1+d2/(m-c).sq())).l
    hi=(lam*c/v+HALF*d2/v.sq()).u
    coeff=I(lo,hi)
    def shift(r):
        y=lam+coeff*(1/(3*r)+2*DELTA/3)
        return y
    shifts=[]
    for i,(r,u) in enumerate(zip(roots,ideal)):
        assert (u*DELTA).u<HALF.l
        y=shift(r)
        move=I((2*(1-DELTA*r)*y).l,(2*y+y.sq()/r).u)
        if top is not None:
            move=move.cut(top[0][i])
        shifts.append(move)
    y=shift(rtail)
    tail_shift=2*y+y.sq()/rtail
    roots=[r.cut(u-b) for r,u,b in zip(roots,ideal,shifts)]
    return s,a,roots,(shifts,tail_shift),(R0,R1,R2,v1,v2,c,d2)


def certify(h):
    ideal=[(u/h).sq()*v for u,v in zip(ANGLES,RATIOS)]
    assert ideal[0].l > Z.u
    roots=[I(((SQRT2+i*PI/(2*h)).sq()*v).l,y.u)
           for i,(v,y) in enumerate(zip(RATIOS,ideal),1)]
    assert roots[0].l>Z.u
    s,a,top=I(0,'.4'),I(1,'1.5'),None
    for _ in range(12):
        s,a,roots,top,result=step(h,s,a,roots,ideal,top)
    assert result is not None,h
    R0,R1,R2,v1,v2,c,d2=result
    rtail=(I(J+1)/h).sq()
    dr=derivative_tail(TARGET,roots,rtail,h.sq().sq()/(3*J**3))
    slope=Dlog(TARGET)-s-dr
    return h,s,a,roots[0],R0,R1,R2,v1,v2,slope,c,d2


def main():
    if not __debug__:
        raise SystemExit('Enable assertions.')
    check_pi()
    # sigma<0.39 by the tangent to log g at its trial point.
    t0=I('6.70')
    assert Dlog(t0).u < D('.39')
    z=t0*Dlog(t0)-g(t0).log()
    assert z.l>0
    assert 2*I('.86').sq().u < D('1.5')
    assert (BASE*I('1.41').sq()).l > D('.39')
    kept=[]
    for i in range(860,1410):
        h=I(i,i+1)/1000
        try:
            kept.append(certify(h))
        except Empty:
            pass
    allbounds=list(map(hull,zip(*kept)))
    keys=('h','sum','a','r','R0','R1','R2','v1','v2','slope','c','d2')
    assert kept
    print('Surviving intervals',len(kept))
    for k,v in zip(keys,allbounds):
        print(k,v)
    h,s,a,r,R0,R1,R2,v1,v2,slope,c,d2=allbounds
    assert h.l>=D('1.215') and h.u<=D('1.225')
    assert slope.l>0
    assert a.l>D('1.45') and a.u<D('1.46')
    assert R0.l>3 and R1.l>D('2.3') and R1.u<D('2.4')
    assert R2.l>D('3.15') and R2.u<D('3.3')
    print('PASS. Uniform extremal detector parameters verified.')


if __name__=='__main__':
    main()
