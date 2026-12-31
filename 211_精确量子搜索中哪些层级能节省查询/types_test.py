"""Rational certificates for the type drops of B={1,2} at heights 7, 16 and 27.
Self-contained. Interval and phase routines adapted from the companion
periods_test.py and example_test.py, with different subdivision and order.
No numerical optimization or external libraries are used.
"""
from math import isqrt
from fractions import Fraction as F

DIGITS = 136
UNIT = 10**DIGITS


def check(x, label):
    if not x:
        raise ArithmeticError(label)


def down(x):
    f = F(x)
    return f.numerator * UNIT // f.denominator


def interval(a, b=None):
    if b is None:
        b = a
    return I(down(a), -down(-F(b)))


def fmt(x):
    sign = '-' if x < 0 else ''
    a, b = divmod(abs(x), UNIT)
    return f"{sign}{a}.{b:0{DIGITS}d}".rstrip("0")


class I:
    """Closed interval [lo / UNIT, hi / UNIT], with directed rounding."""

    def __init__(self, lo, hi):
        check(lo <= hi, 'reversed interval')
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, x):
        if not isinstance(x, I):
            x = interval(x)
        return I(self.lo + x.lo, self.hi + x.hi)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return x + (-self)

    def __mul__(self, x):
        if not isinstance(x, I):
            x = interval(x)
        t = [a*b for a in (self.lo, self.hi) for b in (x.lo, x.hi)]
        return I(min(t)//UNIT, -((-max(t))//UNIT))

    __rmul__ = __mul__

    def inv(self):
        check(self.lo*self.hi > 0, 'division by zero')
        return I((UNIT**2)//self.hi, -((-UNIT**2)//self.lo))

    def __truediv__(self, x):
        return self * (x.inv() if isinstance(x, I) else interval(x).inv())

    def __rtruediv__(self, x):
        return self.inv() * x

    def sqrt(self):
        check(self.lo >= 0, 'negative square root')
        return I(isqrt(self.lo*UNIT), isqrt(self.hi*UNIT)+1)

    def __repr__(self):
        return '[' + fmt(self.lo) + ', ' + fmt(self.hi) + ']'

    def inside(self, l, r):
        return self.lo > interval(l).hi and self.hi < interval(r).lo


def add(x, y):
    return (x[0]+y[0], x[1]+y[1])


def mul(x, y):
    return (x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0])


def scale(x, t):
    return (x[0]*t, x[1]*t)


def norm2(x):
    return x[0]*x[0]+x[1]*x[1]


def div(x, y):
    return scale(mul(x, (y[0], -y[1])), norm2(y).inv())


def csqrt(x):
    check(x[1].lo > 0, "positive imaginary part")
    z = norm2(x).sqrt()
    return (((z+x[0])/2).sqrt(), ((z-x[0])/2).sqrt())


def pi():
    def arctan(q):
        # 44 terms, ending in a negative term.
        a = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(44))
        return interval(a, a + F(1, 89*q**89))
    return 16*arctan(5)-4*arctan(239)


PI = pi()


def parameters(q):
    z = ((1-q*q)/(1+q*q), 2*q/(1+q*q))
    z2 = mul(z, z)
    den = (2-z2[0], -z2[1])
    lam = scale(div(z2, den), -1)
    check(9*norm2(lam).hi < 4*UNIT, 'absolute value of lambda below 2/3')
    check(z[0].lo > 0 and z[1].lo > 0, 'first quadrant')
    xi = csqrt(scale(div(z, den), 2))
    # The same averages as in periods_test, with a different tail estimate.
    n = 256
    coeff = [F(1)]
    for j in range(n):
        coeff.append(coeff[-1]*F(2*j+1, 2*j+2))
    A = B = (interval(0), interval(0))
    p = (interval(1), interval(0))
    for j in range(n):
        if j % 2:
            B = add(B, scale(p, coeff[j]*coeff[(j+1)//2]))
        else:
            A = add(A, scale(p, coeff[j]*coeff[j//2]))
        p = mul(p, lam)
    tail = 3*F(2, 3)**n
    err = interval(-tail, tail)
    A, B = add(A, (err, err)), add(B, (err, err))
    U = mul(xi, A)
    V = mul(mul(xi, z), scale(add(A, scale(B, -1)), F(1, 2)))
    check(V[1].lo > 0, 'Im V positive')
    d = U[1]/V[1]
    C = U[0] - d*V[0]
    check(C.lo > 0 and d.lo > 0, 'positive real parameters')
    return d*z[0], d*z[1], 2*d.sqrt()/C


def phase(params, t):
    """Enclose Phi(t) / pi, using Taylor expansions on real subintervals."""
    a, b, tau = params
    check(t.lo > 0, 'positive integration limit')
    length, n = 56, 60
    h = t/(2*length)
    total = interval(0)
    for j in range(length):
        p = h*(2*j+1)
        A, B, C = p*p-a, 2*p*h, h*h
        D = A*A+b*b
        v = [2*A*B/D, (B*B+2*A*C)/D, 2*B*C/D, C*C/D]
        check(sum(2**(i+1)*max(abs(z.lo), abs(z.hi))
                  for i, z in enumerate(v)) < UNIT//2, 'analytic on radius 2')
        coeff = [interval(1)]
        for k in range(1, n):
            acc = interval(0)
            for i in range(1, min(4, k)+1):
                acc = acc + (2*k-i)*v[i-1]*coeff[k-i]
            coeff.append(-acc/(2*k))
        # Integral of u^k times (1-p^2-Bu-Cu^2) on [-1,1].
        val = interval(0)
        base = 1-p*p
        for k, g in enumerate(coeff):
            if k % 2:
                val = val - g*B*F(2, k+2)
            else:
                val = val + g*(base*F(2, k+1)-C*F(2, k+3))
        tail = 8*F(1, 2**n)
        err = (1+t*t)*interval(-tail, tail)
        total = total + h*(val+err)/D.sqrt()
    return tau*total/PI


def trig(t):
    """Return sin(t), cos(t) for |t|<1/2, with rigorous degree-23 errors."""
    check(t.inside(F(-1, 2), F(1, 2)), "small angle")
    sn = cs = interval(0)
    term = interval(1)
    for k in range(24):
        if k % 2:
            sn = sn + term
        else:
            cs = cs + term
        term = term * t * F((-1)**k, k+1)
    # Taylor's theorem. 24! alone exceeds 10**20.
    err = interval('-1e-20', '1e-20')
    return sn + err, cs + err


def certify_phase():
    qc, xc = F('.52095049322735'), F('.82803611717524')
    dq, dx = F('1e-12'), F('1e-9')
    X = interval(xc-dx, xc+dx)
    check(0 < qc-dq and qc+dq < F('.55'), 'below double-root parameter')
    check(X.inside(0, 1) and (X*interval(2).sqrt()).lo > UNIT, 'opposite branches')
    pars = parameters(interval(qc-dq, qc+dq))
    peak = phase(pars, interval(1))
    check(peak.inside('.524', '.525'), 'phase peak')
    for side in (-1, 1):
        pp = parameters(interval(qc+side*dq))
        for t in (1, 2):
            gap = phase(pp, interval(xc)*interval(t).sqrt()) - F(1, 2)
            check((side*gap).inside('-8e-13','-6e-13'), 'common point signs')
        gap = phase(pars, interval(xc+side*dx)) - F(1, 2)
        check((side*gap).inside('2e-10', '4e-10'), 'first solution interval')
    def p(t):
        return phase(pars, X*interval(t).sqrt())
    check((X*pars[2]).inside('2.43760','2.43761'), 'extremal type')
    bounds = [("5.60480","5.60481"),("14.08161","14.08162"),("25.75284","25.75285")]
    for j,(l,r) in enumerate(bounds):
        check((p(l)+j).lo > 0 and (p(r)+j).hi < 0, 'contact interval')
    check((p('40.7')+3).lo > 0, 'further contacts above 40.7')
    a,b,tau = pars
    v = 1/X/X
    norm = tau*tau*X*X/(2*(a*a+b*b)*v)
    check(a.inside(0,1), 'phase derivative bound')
    check((a/X/X).inside(0,2), 'shift estimate')
    check((tau*tau*X*X/(8*norm)).inside(0,'.6'), 'kernel coefficient')
    print('PASS. T_1 in (2.43760,2.43761). Contact bounds', bounds, 'and s_3 > 40.7.')
    return X, pars, [interval(l,r) for l,r in bounds]


def sample(u, X, pars):
    a,b,tau = pars
    j = 0 if u == 6 else (1 if u < 25 else 2)
    angle = PI*(phase(pars, X*interval(u).sqrt())+j)
    sn,cs = trig(angle)
    sn,cs = sn*((-1)**j), cs*((-1)**j)
    v = 1/X/X
    D = (X*X*u-a)*(X*X*u-a)+b*b
    L = tau*X*(1-u*X*X)/(2*interval(u).sqrt()*D.sqrt())
    L2 = L*(1/(u-v)-F(1,2*u)-X*X*(X*X*u-a)/D)
    P, P1, P2 = cs, -sn*L, -cs*L*L-sn*L2
    norm = tau*tau*X*X/(2*(a*a+b*b)*v)
    C = (u-1)*(u-2)*P1/(2*(u-v)*norm)
    C1 = C*(F(1,u-1)+F(1,u-2)-1/(u-v)+P2/P1)
    return P, P1, C, C1


def verify():
    X, pars, (s0,s1,s2) = certify_phase()
    bounds = {
        6:  (('.9847','.985'), ('-.077','-.075'), ('2','2.2'), ('0','1')),
        14: (('-.99968','-.999'), ('-.009','-.008'), ('0','7'), ('-1.5','0')),
        15: (('-.961','-.96'), ('.085','.086'), ('-1.5','7'), ('-2','0')),
        25: (('.984','.985'),('.042','.043'),('-14','1'),('-1','2')),
        26: (('.998','.999'),('-.014','-.01365'),('-14','1'),('-.49','1.69'))
    }
    for u,(p0,p1,k0,k1) in bounds.items():
        P, P1, C, C1 = sample(u, X, pars)
        check(P.inside(*p0) and P1.inside(*p1), 'P and derivative')
        # The three intervals cover reciprocal contact positions for all j>=1.
        for i,r in enumerate((1/s1, 1/s2, interval(0,F(10,407)))):
            Z = s0/(s0-u)-1/(1-r*u)
            Z1 = s0/(s0-u)/(s0-u)-r/(1-r*u)/(1-r*u)
            K, K1 = C*Z, C1*Z+C*Z1
            if u == 14:
                check(K.inside('6.97',7) if i == 0 else K.inside(0,'.12'), 'separate groups')
            if u == 26 and i == 0:
                check(K1.inside('-.49',0),'separate first derivative')
            check(K.inside(*k0) and K1.inside(*k1), 'K and derivative')
        print('PASS. u =',u,'P, P prime, K_j, K_j prime for every j >= 1.')
    t = PI*(phase(pars,X*4)+1)
    check(t.inside('-1','1'), 'sample at 16')
    # At 16 use cos(t)=1−2 sin²(t/2).
    sn,_ = trig(t/2)
    check((2*sn*sn-1).inside('-.835','-.834'),'P at 16')
    cap = (F('.0153')+F('2.2')*F('.00033')/F('6.97'))/(2-F('2.2')*F('.12')/F('6.97'))
    check(cap < F('.0079') and (F('.00033')+F('.12')*cap)/F('6.97')<F('.00019'),'coefficient bounds')
    check(F('.49')*F('.00019')+F('1.69')*F('.0079')<F('.01365'),'derivative at 26')
    check(F('.961')+F('.00019')*F('10.3')+F('.0079')*F('4.1')<1,'near 15')
    check(F('.835')+F('.00019')*F('10.3')+F('.0079')*F('18.2')<1,'above 16')
    check(F('.6')*F('1.5')*F('20.2')<F('18.2'), 'kernel bound from 16')
    check((F(2)/F('9.75'))**2*F(16,14)<F('.22')**2, 'ratio below 16')
    check(F('18.2')*F('.22')<F('4.1'), 'kernel bound below 16')
    check((F('.6')*F('1.5')*F('8.5'))**2*F(25,14)<F('10.3')**2,'first kernel bound')
    # Cauchy derivative bound on G(6+z^2). T_1<5/2, e<3.
    check(F(283,100)**2 > 8 and F(282,100)**2 < 8, 'sqrt(8)')
    check(F(15,2)*F(18,100) < F(94+90,100), 'no intermediate root')
    check(F(15,2)*F(16,100)<F(174,100) and F(1,40)<F(16,100)**2,'third lobe has no root')


if __name__ == '__main__':
    verify()
