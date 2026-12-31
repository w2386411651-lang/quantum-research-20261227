"""Effective bounds for the motion of the minimizer, using II's interval grid."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'proofs'/'first'))
from fixed import I,F,S,box,radius,fmt
from enclose import CENTER
q=box(0,F(1,10**11))


class Line:
    """X = a+(1/n)b. The slope b is allowed to range in an interval."""
    def __init__(self,a,b=0):
        self.a,self.b=I(a),I(b)
    def value(self):
        return self.a+q*self.b
    def __neg__(self):
        return Line(-self.a,-self.b)
    def __add__(self,other):
        z=line(other)
        return Line(self.a+z.a,self.b+z.b)
    __radd__=__add__
    def __sub__(self,other):
        return self+(-line(other))
    def __rsub__(self,other):
        return (-self)+other
    def __mul__(self,other):
        z=line(other)
        return Line(self.a*z.a,self.a*z.b+self.b*z.value())
    __rmul__=__mul__
    def inv(self):
        return Line(self.a.inv(),-self.b/(self.a*self.value()))
    def __truediv__(self,other):
        return self*line(other).inv()
    def __rtruediv__(self,other):
        return self.inv()*other
    def __pow__(self,k):
        assert type(k)==int and k>=0
        out=Line(1)
        for _ in range(k):
            out=out*self
        return out
    def widen(self,m):
        return Line(self.a,self.b+radius(m))


def line(x):
    return x if isinstance(x,Line) else Line(x)


def upper(label,val,lim):
    print(label,'<',1+val.mag()//S)
    assert val.mag()<I(lim).lo,(label,val,lim)


def motion():
    h0,a0,c0,d0=[x+radius(F(1,10**35)) for x in CENTER]
    assert (2/(h0*h0)).hi<I('1.4').lo
    assert F('1.4')*F('3.2')+1<6
    h,a,c,d=[Line(x,radius('1.25')) for x in [h0,a0,c0,d0]]
    A_M=4*h*h*a/(c*c+d*d)
    sigma_M=A_M*a/2
    e=Line(0,1)
    all01=box(0,1)
    Mden=1+e*all01
    p2M=(sigma_M**2-4*sigma_M*(-1/a+c/(c*c+d*d)+e/Mden/2))/3
    # Moving the minimizer a distance <=1 to the left.
    sig=sigma_M.widen('.5')
    r=a.widen('.1')
    p2=p2M.widen(12)
    A=2*sig/r
    S1=p2/sig-1/r
    yden=1+e*all01
    ey=e/yden
    # B = y*K_y = B0 + B1 x + B2 x^2 + B3 x^3.
    B0=Line(0,box(-10,0))
    B1=2*sig+(ey+2*S1)*B0
    B2=-sig**2-p2+(ey+2*S1)*B1-(2*ey*S1+S1**2+box(0,'.34'))*B0
    B3=A**2*yden/(4*h*h*Mden)
    B=[B0,B1,B2,B3]
    for j,coef in enumerate(B):
        upper('B'+str(j)+' slope',coef.b,[11,30,282,18][j])
    Bval=B0+B1*r+B2*r**2+B3*r**3
    Bder=B1+2*B2*r+3*B3*r**2
    g=(r-1)*(r-2)/2
    delta0=S1-sig+I('1.5')
    deltar=(Bder/Bval-ey/(1-ey*r))/2-(r-I('1.5'))/g
    E=A*(1-r*ey)/((1-ey)*(1-2*ey))
    b=E/sig*(delta0-g*deltar)
    upper('logarithmic motion slope',b.b,93)
    # kappa_M=kappa+q*(kappa1+q*kappa2). Expand the denominator.
    Da,Dc,Dd=[Line(radius('1.4'),radius(6)) for _ in range(3)]
    R0=c0*c0+d0*d0
    k=2*a0/R0
    inc=2*(Dc*c0+Dd*d0)+e*(Dc**2+Dd**2)
    kprime=(2*Da-inc*k)/(e*inc+R0)
    upper('kappa quadratic remainder',kprime.b,18)
    return h0,A_M,B,b,k,kprime.b,r


def factor(first):
    """Represent 1+q*first, for first a Line with known linear part."""
    return Line(1,first.value())


def combine(*slopes):
    """For factors 1+q*X, return (product-1)/q as a Line."""
    out=Line(0)
    for x in slopes:
        out=out+x+Line(0,out.value()*x.value())
    return out


def deficit():
    h0,AM,B,b,k,k2,r=motion()
    e=Line(0,1)
    eta=radius(35)
    delta=Line(k,eta)
    minus_y=-Line(box(0,1))
    # At any y, n/y=1+q*(-l/(1+q*l)) with l=y-n.
    invy=minus_y/(1-e*minus_y)
    ey=e/(1-e*minus_y)
    # (E_y/A_y-1)/q
    fE=(3-r-2*ey)/((1-ey)*(1-2*ey)*(1-e*minus_y))
    # (A_y/A_M-1)/q = (M-y)*b0 + q*error.
    # Write log(A_y/A_M)=q*(M-y)*mean(n*b_y/y).
    beta=b/(1-e*minus_y)
    assert beta.value().mag()<I('.5').lo
    # e^X - 1 - X has magnitude <= X^2 for 0<=X<=.001.
    h=Line(box(0,1))
    fA=(h*beta).widen('.25')
    fAn=(delta*beta).widen('.25')
    # J=(-log rho)/(AM*q)=delta+q*I1.
    slope=combine(fA,fE,invy).b
    # Integrate the constant part exactly. delta in (0,1), so multiplying
    # the slope by delta retains a valid interval.
    I1=fE.a*delta-(1-b.a)*delta**2/2+Line(0,slope*delta.value())
    J=delta+e*I1
    # (rho^2-1)/(2 A_M q)=-delta+q*R.
    # R=-I1+A_M J^2+q*O(1) by the alternating exponential tail.
    assert ((AM**2*J**3).value()*2/3).mag()<10*S
    R=(-I1+AM*J**2).widen(10)
    # (w/w_infty-1)/q from F(n) and B_3.
    B0,B1,B2,B3=B
    fW=(B2/B3+6+e*(B1/B3-13)+e**2*(B0/B3+12)-4*e**3)/((1-e)**2*(1-2*e)**2)
    k1=box('-.205','-.204')  # enclosed in III by limits.py
    kpr=Line(k1,k2)
    # Avoid division by q when carrying the entire w/(2A_M) product.
    p=combine(-delta/(1+e*delta),fAn,fAn,fW)
    W1=kpr+(k+e*kpr)*p
    val=2*AM*(W1+R-eta)
    upper('deficit error coefficient',val.b,4745)
    # Remove the varying eta term before interval evaluation and check
    # the constant against the expanded expression in III, Section 2.
    a,c=CENTER[1]+radius(F(1,10**35)),CENTER[2]+radius(F(1,10**35))
    f=6-2*c
    tail=(3-a)-(1-b.a)*k/2-AM.a*k-(2*b.a-1)*k-f
    # Both representations contain k1 with coefficient 2*A_0.
    reduced=2*AM.a*(k*p.a+R.a)
    assert (reduced+2*AM.a*k*tail).mag()*10**24<S
    L0=2*AM.a*(W1.a+R.a)
    assert 16*S<L0.lo<=L0.hi<17*S
    print('PASS. Bounds for all n >= 10^11.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    deficit()
