"""Uniform bound on a second-order Taylor remainder for 0 <= u <= 1/129^2."""
from fixed import I, F, S, C, box, radius
from quadrature import nodes,periods,TAIL
from enclose import B, CENTER, defect, mv, mm, norm


def parameters():
    # Exact first derivative of the physical branch at u = 0, by interval inclusion.
    v0=[x+radius(F(1,10**35)) for x in CENTER]
    _,J,f=periods(v0)
    R=defect(mm(B,J))
    assert norm(R)<S//10**7
    c=[-a*v0[0]*v0[0] for a in mv(B,f)]
    assert max(a.mag() for a in c)<2*S
    p=[box(-3,3)]*4
    for j in range(7):
        p=[x+y for x,y in zip(c,mv(R,p))]
    beta=-2*p[0]/(v0[0]*v0[0]*v0[0])
    print('beta by differentiation',beta,flush=True)
    assert (beta-I('0.25577455335863232594062999232405877')).mag()<S//10**33
    q=list(map(I,'-.067437 .165224 .671402 -.852757'.split()))
    u=box(0,F(1,129**2))
    v=[(a+u*(b+u*d),b+2*u*d,d) for a,b,d in zip(v0,p,q)]
    assert max((a[0]-b).mag() for a,b in zip(v,CENTER))<S//1000
    assert all(b.mag()<2*S and d.mag()<S for a,b,d in v)
    return v,u


def mul(a,b):
    return (a[0]*b[0],a[0]*b[1]+a[1]*b[0],a[0]*b[2]+a[1]*b[1]+a[2]*b[0])


def rootquotient(A,P):
    # Value of (A/sqrt(P))'' / 2 from local coefficients of A and P.
    r=P[0].inv()
    v=P[1]*r
    return (A[2]-A[1]*v*I('.5')+
            A[0]*(I('.375')*v*v-I('.5')*P[2]*r))*P[0].sqrt().inv()


def remainder(v,u):
    h,a,c,d=v
    z=tuple(C(x,y) for x,y in zip(c,d))
    e=mul((u,I(1),I(0)),mul(h,h))
    ez=mul(e,z)
    reals=[I(0),I(0)]
    comp=C(0)
    for s,w in nodes():
        y=s*s
        for k in [0,1]:
            x=y*(k+1)
            J=(x-c[0],-c[1],-c[2])
            R=tuple(x1+x2 for x1,x2 in zip(mul(J,J),mul(d,d)))
            P=mul(R,(1-e[0]*x,-e[1]*x,-e[2]*x))
            A=mul(h,(x-a[0],-a[1],-a[2]))
            reals[k]+=rootquotient(A,P)*(2*w*I(k+1).sqrt())
        H=1+y
        L=H*H
        r=4*y
        W=tuple(L*t.conj()-r*t for t in z)
        K=(L-r*ez[0],-r*ez[1],-r*ez[2])
        A=mul(h,tuple(r*b-L*g for b,g in zip(z,a)))
        comp+=rootquotient(A,mul(W,K))*(4*w/H)
    vals=[a+10**6*TAIL for a in reals+[comp.x,comp.y]]
    res=mv(B,vals)
    return res


def verify():
    v,u=parameters()
    err=max(z.mag() for z in remainder(v,u))
    assert err<I('.013').lo
    print('PASS. Second Taylor coefficient of preconditioned residual bounded by .013.')
    # Joint contraction in v for epsilon=u*h*h.
    assert F(7,100)+F(11,10)*2*F(123,100)*F(1,129**2)<F(71,1000)
    assert F(13,1000)/(1-F(71,1000))<F(15,1000)
    # h(u) = h0 + p0*u + j*u^2, j = q0 +/- .015
    h=CENTER[0]+radius(F(1,10**35))
    j=v[0][2]+radius('.015')
    p=v[0][1]-2*u*v[0][2]
    z=p+u*j
    g=h+u*z
    # (1/g^2 - 1/h^2 + 2*p*u/h^3) / u^2
    ratio=-2*j/(h*h*h)+z*z*(3*h+2*u*z)/(h*h*h*g*g)
    print('Remainder coefficient',ratio,flush=True)
    assert I('.12').lo<ratio.lo<=ratio.hi<I('.17').hi
    h,a,c,d=[x+radius(F(1,10**35)) for x in CENTER]
    k=2*a/(c*c+d*d)
    print('Transition constant',k,flush=True)
    assert (k-I('.834589126219049')).mag()<S//10**14
    width=I('.000007')
    assert (h*(k-width)).lo>I('1.017191').hi
    assert (h*(k+width)).hi<I('1.017210').lo
    # Squared Fourier error bound at a taper of .000002 and q > 10^17.
    assert 128 < F('3.14159')**3 * 10**17 * F('.000002') * F('.000005')**2
    print('PASS. Effective thresholds and frequency constants.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
