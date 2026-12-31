"""Enclosures on a fixed decimal grid. Only integer operations in bounds."""
from fractions import Fraction as F
from math import isqrt, prod

S=10**144


def raw(lo,hi):
    assert lo<=hi
    v=object.__new__(I)
    v.lo,v.hi=lo,hi
    return v


def box(a,b):
    return raw(I(a).lo,I(b).hi)


def radius(a):
    h=I(a).hi
    return raw(-h,h)


def fmt(k,prec=44):
    sign='-' if k<0 else ''
    a=abs(k)
    return sign+str(a//S)+'.'+str(S+a%S)[1:1+prec]


class I:
    __slots__=('lo','hi')
    def __init__(self,a):
        if type(a)==I:
            self.lo,self.hi=a.lo,a.hi
        elif type(a)==int:
            self.lo=self.hi=a*S
        else:
            assert isinstance(a,(str,F))
            v=F(a)*S
            self.lo=v.numerator//v.denominator
            self.hi=-(-v.numerator//v.denominator)
    def __repr__(self):
        return f'[{fmt(self.lo,144)},{fmt(self.hi,144)}]'
    def mid(self):
        m=(self.lo+self.hi)//2
        return raw(m,m)
    def mag(self):
        return max(-self.lo,self.hi)
    def __neg__(self):
        return raw(-self.hi,-self.lo)
    def __add__(x,y):
        if type(y)==I:
            return raw(x.lo+y.lo,x.hi+y.hi)
        if type(y)==int:
            return raw(x.lo+y*S,x.hi+y*S)
        return NotImplemented
    __radd__=__add__
    def __sub__(x,y):
        return x+(-y)
    def __rsub__(x,y):
        return (-x)+y
    def __mul__(x,y):
        if type(y)==int:
            a,b=x.lo*y,x.hi*y
            return raw(min(a,b),max(a,b))
        if type(y)!=I:
            return NotImplemented
        p=(x.lo*y.lo,x.hi*y.lo,x.lo*y.hi,x.hi*y.hi)
        return raw(min(p)//S,-(-max(p)//S))
    __rmul__=__mul__
    def inv(x):
        assert x.lo*x.hi>0
        return raw(S**2//x.hi,-((-S**2)//x.lo))
    def __truediv__(x,y):
        if type(y)==int and y>0:
            return raw(x.lo//y,-((-x.hi)//y))
        return x*I(y).inv()
    def __rtruediv__(x,y):
        return y*x.inv()
    def sqrt(x):
        assert x.lo>=0,x
        return raw(isqrt(x.lo*S),isqrt(x.hi*S)+1)


class C:
    __slots__=('x','y')
    def __init__(self,x,y=0):
        self.x=x if type(x)==I else I(x)
        self.y=y if type(y)==I else I(y)
    def __neg__(a):
        return C(-a.x,-a.y)
    def conj(a):
        return C(a.x,-a.y)
    def __add__(a,b):
        if type(b)==C:
            return C(a.x+b.x,a.y+b.y)
        return C(a.x+b,a.y)
    __radd__=__add__
    def __sub__(a,b):
        return a+(-b)
    def __rsub__(a,b):
        return (-a)+b
    def __mul__(a,b):
        if type(b)==C:
            return C(a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x)
        return C(a.x*b,a.y*b)
    __rmul__=__mul__
    def inv(a):
        return a.conj()*(a.x*a.x+a.y*a.y).inv()
    def sqrt(a):
        assert a.y.hi<0
        r=(a.x*a.x+a.y*a.y).sqrt()
        return C(((r+a.x)/2).sqrt(),-((r-a.x)/2).sqrt())


def arctan_inv(d):
    k=112
    v=sum(F((-1)**j,d**(2*j+1)*(2*j+1)) for j in range(k))
    return box(v,v+F(1,d**(2*k+1)*(2*k+1)))


PI=16*arctan_inv(5)-4*arctan_inv(239)
