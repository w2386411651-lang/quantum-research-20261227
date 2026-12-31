"""Numerical smoke tests of the two polynomial constructions; not interval proofs."""
import cmath
import json
import math as m


def notch(q,theta,correct):
    h=m.ceil(m.pi/(4*theta)) if correct else 0
    l=q//2-h if correct else q//2+1
    a=m.pi/(2*l)
    c,s=m.cos(a),m.sin(a)
    def U(w):
        x,y=1,0
        for _ in range(l):
            x,y=c*x-s*y,w*(s*x+c*y)
        return x,y
    w0=cmath.exp(-2j*theta)
    if not correct:
        return lambda w: U(w)[0]
    x,y=U(w0)
    g=m.asin(abs(y)/abs(m.sin(h*theta)))/2
    C,S=m.cos(g),m.sin(g)
    v=w0.conjugate()**h
    # Align the component ratio in C(w0)^* e0 with y/x.
    phase=cmath.phase(y/x)-cmath.phase((v-1)*C*S/(C*C+v*S*S))
    t=S*cmath.exp(1j*phase)
    def value(w):
        x,y=U(w)
        u=C*x-t.conjugate()*y
        v=w**h*(t*x+C*y)
        return C*u+t.conjugate()*v
    return value


def audit(q,theta,correct):
    f=notch(q,theta,correct)
    H=q*m.sin(theta)
    def G(x):
        return f(cmath.exp(2j*(x-theta)))*f(cmath.exp(-2j*(x+theta))).conjugate()
    def J(x):return (cmath.exp(-1j*q*x)*G(x)).real
    assert abs(J(theta))<1e-10
    assert not correct or abs(G(0)-1)<1e-10
    for i in range(41):
        x=m.pi*i/40
        assert abs(J(x))<1+1e-10
        assert abs(J(m.pi-x)-(-1)**q*J(x))<1e-10
    for i in range(21):
        x=m.pi*i/(40*q)
        bound=(160*q*x if correct else 52)/H**2
        assert abs(G(x)-1)<=bound+1e-10
    # Check the Fourier coefficients independently by sampling both parities.
    if q<=66:
        n=2*q+7
        samples=[J(2*m.pi*i/n) for i in range(n)]
        for j in range(n//2+1):
            a=sum(cmath.exp(-2j*m.pi*j*i/n)*v for i,v in enumerate(samples))/n
            assert abs(a.imag)<1e-10
            if j>q or (j-q)%2:
                assert abs(a)<1e-10


if __name__=='__main__':
    assert __debug__
    counts=[]
    for correction in (False,True):
        n=0
        for q in (16,17,31,32,50,51,65,66,127,128,257):
            start=m.asin((16 if correction else m.pi)/q)
            for i in range(11):
                audit(q,start+(m.pi/2-start)*i/10,correction)
                n+=1
        counts.append(n)
    print(json.dumps(dict(basic=counts[0], corrected=counts[1], numerical_only=True)))
