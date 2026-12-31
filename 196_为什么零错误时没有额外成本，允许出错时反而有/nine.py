"""Integer interval certificates for the two-layer bounded-error limit.
The fixed point interval arithmetic and moment recurrence are adapted
from limit/check.py.
No external dependencies. Run with Python 3.12 without -O.
"""
from math import isqrt
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Run without -O. The interval certificate requires assertions.")

S = 10**26


class I:
    """Endpoints in units of 1/S. All rounding directed outwards."""
    __slots__ = ("l", "h")

    def __init__(self, low, high=None):
        self.l = low
        self.h = low if high is None else high
        assert isinstance(self.l, int) and isinstance(self.h, int) and self.l <= self.h

    def __add__(self, x):
        if isinstance(x, int):
            x = I(S*x)
        return I(self.l+x.l, self.h+x.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, x):
        return self+(-x)

    def __rsub__(self, x):
        return -self+x

    def __mul__(self, x):
        if isinstance(x, int):
            return I(min(self.l*x, self.h*x), max(self.l*x, self.h*x))
        vals = self.l*x.l, self.l*x.h, self.h*x.l, self.h*x.h
        return I(min(vals)//S, -((-max(vals))//S))

    __rmul__ = __mul__

    def __truediv__(self, x):
        if isinstance(x, int):
            assert x > 0
            return I(self.l//x, -((-self.h)//x))
        assert x.l > 0
        return self*I(S*S//x.h, -((-S*S)//x.l))

    def __repr__(self):
        return f"[{self.l},{self.h}] / {S}"


def dec(x):
    val = Fraction(x)*S
    assert val.denominator == 1
    return I(val.numerator)


def atan_inv(d):
    # Alternating atan(1/d) with rigorously bounded remainder.
    a = Fraction()
    for j in range(25):
        a += Fraction((-1)**j, (2*j+1)*d**(2*j+1))
    b = a - Fraction(1, 51*d**51)
    return I((S*b)//1, -((-S*a)//1))


PI = 16*atan_inv(5) - 4*atan_inv(239)
ONE = I(S)


def error(den):
    u = -((-S)//den)
    return I(-u,u)


def parameters(k):
    kk = k*k
    assert kk.h < S//4
    U = 1-2*kk
    K = E = term = ONE
    for j in range(1, 41):
        term = term*kk*(2*j-1)**2/(2*j)**2
        K += term
        E -= term/(2*j-1)
    # Both omitted tails <= sum_{j>=41} 4**(-j) = 1/(3*4**40).
    e = error(3*4**40)
    T = 2*(E+e)/(K+e)-1
    assert dec("0.77").l < U.l <= U.h < dec("0.93").l
    assert dec("0.88").l < T.l <= T.h < dec("0.97").l
    return T,U


def J(v,T,U):
    # On 0 <= y <= v <= 1.32, |s(y)| <= 7/8 by concavity in y**2.
    assert 0 < v.l <= v.h < dec("1.32").l
    v2 = v*v
    s = v2*(2*U-v2)
    assert 8*(U*U).h < 7*S and 8*s.l > -7*S
    M,L = v, v*v2/3
    total = T*M-L
    a = power = ONE
    for j in range(1, 513):
        a = a*(2*j-1)/(2*j)
        power *= s
        M = (v*power + 4*j*U*L)/(4*j+1)
        L = (v*(v2-4*j*U/(4*j+1))*power
             + 4*j*U*U*(4*j+2)*L/(4*j+1))/(4*j+3)
        total += a*(T*M-L)
    # |T-y^2|<1 and v<2. Tail < 16*(7/8)**513 < 1/S.
    assert 16 * 7**513 * S < 8**513
    return total+I(-1, 1)


def sqrt(x):
    assert x.l >= 0
    return I(isqrt(x.l*S),isqrt(x.h*S)+1)


def inv(seed,T,U,target):
    """Certify increasing-branch inverse for every k in the box."""
    if seed == "0":
        assert target.l == target.h == 0
        return I(0)
    mid = dec(seed)
    r = dec("0.000001")
    assert J(mid-r,T,U).h < target.l <= target.h < J(mid+r,T,U).l
    bracket = I((mid-r).l,(mid+r).h)
    assert 0 < bracket.l and (bracket*bracket).h < T.l
    for _ in range(3):
        v = I((bracket.l+bracket.h)//2)
        x = bracket*bracket
        derivative = (T-x)/sqrt(1-x*(2*U-x))
        result = v-(J(v,T,U)-target)/derivative
        bracket = I(max(result.l,bracket.l),min(result.h,bracket.h))
    return bracket


def box(k,d,b,t_seed,u_seed):
    T,U = parameters(k)
    p = J(ONE,T,U)+k
    t = inv(t_seed,T,U,d*p)
    u = inv(u_seed,T,U,b*p)
    assert t.h < u.l
    X = sqrt(9*u*u - 8*t*t)
    H = J(X,T,U)-(1-b)*p
    sigma = PI*sqrt((u*u-t*t)/2)/p
    return H,sigma



def third():
    # arcsin(1/sqrt(3)) = atan(1/sqrt(2))
    t=sum(Fraction((-1)**i,(2*i+1)*2**i) for i in range(96))
    v=t+Fraction(1,193*2**96)
    return I((S*t)//1,-((-S*v)//1))/sqrt(2*ONE)/PI


def certify(n,k_seed,t_seed,u_seed,lo,hi,lo1,hi1):
    d = third() if n==3 else ONE/n
    b = ONE/2-d
    assert d.l>0 and 5*d.h<S
    center = dec(k_seed)
    r = dec("0.000000000001")
    left,right = center-r, center+r
    args=d,b,t_seed,u_seed
    lval=box(left,*args)[0]
    rval=box(right,*args)[0]
    assert lval.l>0 and rval.h<0, (lval,rval)
    sigma=box(I(left.l,right.h),*args)[1]
    sig1=PI*sqrt((ONE/4-d)/2)
    assert dec(lo).l < sigma.l <= sigma.h < dec(hi).h, sigma
    assert dec(lo1).l < sig1.l <= sig1.h < dec(hi1).h, sig1
    print(n,lo,hi,lo1,hi1)


if __name__=="__main__":
    certify(3,"0.198530537651584","0.20230309655","0.31484555070",
            "0.54132211","0.54132212","0.51663070","0.51663071")
    certify(6,"0.326629357021948","0.18242081919","0.36978280335",
            "0.73483178","0.73483179","0.64127491","0.64127492")
    certify(8,"0.299876039825470","0.13455940531","0.41048483709",
            "0.88189554","0.88189555","0.78539816","0.78539817")
    certify(12,"0.242496124176787","0.08729512336","0.44258597275",
            "0.97852336","0.97852337","0.90689968","0.90689969")
