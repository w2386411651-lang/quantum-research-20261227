"""Elementary estimates in the effective bound. Uses only exact rationals."""
from fractions import Fraction as F
from math import factorial

def mul(a,b):
    return tuple(sum(a[j]*b[i-j] for j in range(i+1)) for i in range(3))


def major(v):
    # Half the second derivative and value of II's coefficient majorant.
    def term(j,p,r,c):
        t=(F(c),0,0)
        for _ in range(j):
            t=mul(t,(v,F(1),0))
        for b in [1]*p+[2]*r:
            t=mul(t,tuple(b**i/(1-b*v)**(i+1) for i in range(3)))
        return t
    t=[term(3,2,2,'4.2'),term(2,1,2,'6.1'),term(1,0,2,'4.1'),term(0,0,1,'1.1')]
    return [4*sum(row) for row in zip(*t)]


def verify():
    eps=F(1,10**11)
    wlo,whi=F('3.9'),F('4.5')
    s=F('5.45')
    l=F('1.5')
    # Detector motion bounds at zero.
    assert F('2.637')/s<F('.5')
    assert F('2.637')*l/(8*l*(s-l))<F('.1')
    assert (l+F('.575'))**2*F('2.637')<12
    assert F('.575')**2<F('.34')
    # P(v), d and d' majorants using the four Hermite coefficient bounds.
    for v,a,b in [(F('.184'),80,1100),(F('.22'),95,1900)]:
        M=major(v)
        assert (M[0]-F('4.4'))/(v-eps)<a and M[2]<b
    assert max(1900,F(95)**2/wlo)<2400
    assert 2400/(1-95*eps/wlo)**2<2500
    assert 95/(1-95*eps/wlo)<100
    assert whi/(F('.22')-eps)<21
    assert 100/(F('.22')-1/s)<3000
    # Coefficient perturbation and the change in the contact measure.
    v=F('.184')
    J=4*(1+v+v**2+v**3)/((1-v)**2*(1-2*v)**2)
    assert (J-4)/(v-eps)<79
    assert 80**2/wlo<1642 and 80/(4*wlo)<F('5.13')
    assert 300*79+1100+F('5.13')*(4*300+80)+1642+310<35000
    assert (1+2*eps)*2*(F('.391')+F('.575')+eps)/(1-2/s)<F('3.1')
    assert F('3.1')/(1-2/s)<5
    assert (1+2*eps)*(F('.391')+F('.575')+eps)<1
    assert (1/s)/(1-2/s)**2<F('.46')
    normR=F('5.4')/F('3.4')
    assert 2*(2/F('1.2')+2/F('1.4')+normR)<F('9.4')
    assert 2*F('9.4')/3+1/(3*F('1.4')**2)+4*(1+F('1.1')*normR)/(3*F('3.4'))<8
    assert (2*F('1.5')*2*F('1.6'))/(F('3.4')*F('1.125')*F('1.5'))<2
    assert 1/F('1.4')+1/l+2/F('1.8')+normR+3/l+4/l<9
    assert 5+F('1.25')*(18+2*F('.46'))<29
    assert F('4.4')*(4*12/F('3.4')+8*l**2*29/(F('1.8')**2*3))<310
    print('PASS. Motion inputs, cubic majorants and contact averages.')
    # Upper certificate.
    assert 100**2/wlo<2565 and 2565+1000+3000+(2250000+6000)*eps<9000
    # Node coefficients and moments.
    assert (100+v*3000)/wlo<170
    assert (100+3000*2*eps)/wlo<26
    assert 2*F('2.637')*(1+26*eps)/wlo<F('1.36')
    assert F('1.36')*5<7
    assert F('4.4')+80*eps<whi
    assert 5/(1+5*eps)/whi*(1-1/(1+5*F('2.6'))**2)>F('1.01')**2
    assert 2*F('1.202')**2*(F('2.45')/F('2.51'))**2>F('2.6')
    assert 2*F('2.45')**2/whi>F('2.6')
    # sign at v=0.8 in the last unit interval (II Section 6).
    u=F('2.14')
    assert u**2<F('2.40')**2*F('.8')
    assert sum((-1)**i*u**(2*i)/factorial(2*i) for i in range(7))<-F('.53')
    assert F('1.24')*F('.9')/F('2.45')<F('.46')
    assert (1-2*eps)*9/(4*F('1.23')**2)*(1-F(3,2*129)**2/6)**2>F('1.48')
    # Use pi > 3.14 for a distance of at least 1.6.
    assert (1-2*eps)*F('3.14')**2/(4*F('1.23')**2)*(1-F('3.14')**2/(24*129**2))**2>F('1.6')
    assert F('.2699')/F('.531')*(1-2*eps)-eps>F('.5')
    assert F('2.51')/(F('1.21')*(1-170*eps)-F('2.51')*F(2,10**5))<F('2.2')
    print('PASS. Construction, last interval and moment constants.')
    # Gram error bounds: sum y z/|n-z| < 13, -T > n/2.
    # Critical node in (n-.8,n), remaining positive terms with |n-1-z|>.6.
    assert 1+4*13*2<106
    assert 13*5<9**2
    assert 106*5<24**2
    assert F('2.2')*(1+5*eps)**3<F('2.3')
    assert F('2.3')*25**2<38**2
    assert (F('2.3')+9*13*(1+5*eps)**2/F(300000))/2<2
    assert 9**2*2<13**2
    assert F('.51')*38+38+13<71
    assert F('2.1')/(F('.499')-F(71,560))<6
    assert 5*6**2<200
    # W correction for the displaced nodes.
    assert 3000*(1+170*eps)/(1-170*eps)<3100
    assert (whi*(1+1*F(1,100))*(13*100**2+
            (2*100*3000+v*3000**2)*eps)/(wlo**2*(1-170*eps)**2))<40000
    assert 5000+35000+43100+200 < F('4.9')*20000
    print('PASS. Terminal error, interpolation and effective margin.')


def identity_examples():
    """Exact-rational checks of the shared contact correction in IV, Sections 3-5."""
    from math import prod
    for nodes in [(6,13,28),(7,13,21,33,60)]:
        n=nodes[-1]
        q=F(1,n)
        mu=[F(s,sum(nodes)) for s in nodes]
        # A positive rational test function. The input data here are artificial.
        def P(v):
            return 4*(1+2*v+v*v)/((1-v)**2*(1-2*v)**2)
        w=P(q)
        def D(v):
            if v==q:
                return w*(2/(1+q)+2/(1-q)+4/(1-2*q))
            return (P(v)-w)/(v-q)
        def G(v):
            return w*D(v)/P(v)
        vnodes=[F(1,s) for s in nodes]
        avg=sum(m*G(v) for m,v in zip(mu,vnodes))
        for numerator in range(9,4*n+13,2):
            x=F(numerator,4)
            v=1/x
            d=D(v)
            f=w*d/(w+v*d)
            xi=x/n
            g=(1-x)*(1-x/2)
            J=prod(1-x/s for s in nodes[:-1])
            R=J*(1-xi)
            Q=sum(m*R/(1-x/s) for s,m in zip(nodes,mu))
            RT=sum(m*R*G(y)/(1-x/s) for s,m,y in zip(nodes,mu,vnodes))
            E=sum(m*(G(v)-G(y))/(v-y) for m,y in zip(mu,vnodes))
            assert RT==G(v)*Q-v*E*R
            a=1+(avg+(v-q)*E)/(w*n)
            H=R*(1+avg/(w*n))+xi*Q-(1-xi)*RT/(w*n)
            assert H==a*R+xi*w*Q/P(v)
            p=g*Q
            V=g*(RT-avg*Q)/2
            U=p+g*R/xi
            theta=U-d*p/(w*x+d)
            assert 2*V==(G(v)-avg)*p-q*E*(U-p)
            rho2=p*p+(1-xi)*J**2*g**2*P(v)/x
            L=n*n*(rho2-1+w/n)
            lhs=n*n*rho2*(1-(p+q*q*V)**2)-n*w*(1-xi)*(g*J-p)**2
            rhs=(f-L)*p*p+(w*x+d)*theta**2-rho2*(2*V*p+q*q*V**2)
            assert lhs==rhs
    print('PASS. Rational examples for the two contact corrections and the square identity.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    verify()
    identity_examples()
