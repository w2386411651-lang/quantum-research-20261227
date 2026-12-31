"""Rational polynomial check for the lower width bound. Standard library."""
from fractions import Fraction as Q
from itertools import zip_longest


class Poly:
    def __init__(self,c):
        self.c=tuple(map(Q,c if isinstance(c,(list,tuple)) else [c]))

    def __add__(self,other):
        if not isinstance(other,Poly):
            other=Poly(other)
        return Poly([a+b for a,b in zip_longest(self.c,other.c,fillvalue=Q(0))])

    __radd__=__add__

    def __neg__(self):
        return Poly([-x for x in self.c])

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return other+(-self)

    def __mul__(self,other):
        if not isinstance(other,Poly):
            other=Poly(other)
        out=[Q(0)]*(len(self.c)+len(other.c)-1)
        for j,a in enumerate(self.c):
            for k,b in enumerate(other.c):
                out[j+k]+=a*b
        return Poly(out)

    __rmul__=__mul__

    def __pow__(self,n):
        p=Poly(1)
        for _ in range(n):
            p=p*self
        return p

    def __truediv__(self,n):
        return self*Q(1,n)


def check():
    x=Poly([0,1])
    d=x-x**2/12+x**3/3
    V=x*(1+d)**2
    P=(1-x+x**2/3-2*x**3/45)*(V-V**2/3+V**3/24)-x+x**2/3-2*x**3/45-x**2*(1-2*x+2*x**2/3)
    assert P.c[:6]==(0,0,0,Q(59,360),Q(-301,360),Q(161,216))
    assert len(P.c)==25 and max(map(abs,P.c[6:]))<1
    b=Q(4,25)
    margin=Q(59,360)-Q(301,360)*b-b**3/(1-b)
    assert margin>Q(1,40)
    assert b*(1+b)**2<Q(1,4)
    assert 1-b/12-b**2/60>Q(49,50)
    assert Q(12,5)*Q(49,50)**3/6-Q(1,60)>Q(1,3)
    assert Q(1,180)+b/18<=Q(1,60)
    assert Q(13,3)*Q(96,31)*Q(10,16)<9
    print('PASS. Width certificate. Polynomial degree',len(P.c)-1,'lower margin',margin)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    check()
