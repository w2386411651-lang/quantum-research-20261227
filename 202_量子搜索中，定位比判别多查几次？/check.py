"""Offline arithmetic cross-checks and simulation of the rotating-axis construction.

Only phase_on_addresses() reads the input during the simulation. Branches
are evaluated separately and represent orthogonal controls of the same
query. Floating-point tests are diagnostics. See singleton.tex for proofs.
"""
from fractions import Fraction as Q
from itertools import chain, combinations
from math import sqrt, asin, acos, sin, cos, fsum, pi, hypot
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent
sturm = runpy.run_path(str(ROOT/'exact.py'))['solve']
interval = runpy.run_path(str(ROOT/'fast.py'))['bracket']


def local_certificate():
    # For k=5, derive n^4 F_2(x) directly from T_2(z)=2z^2-1.
    def f(n,x):
        A = 2*(n-10-2*(n-5)*x)**2-n*n
        B = 2*(1-2*x)**2-1
        return A*A+5*n**3*(B*B-1)
    assert f(29,Q(1,36)) == Q(-199751,26244)
    # Five evaluations prove equality for two polynomials of degree <= 4.
    for x in range(5):
        assert f(28,x)==18496-855296*x+x*x*(18599040-42082048*x+24934464*x*x)
    assert 18599040-Q(42082048,6)>11000000
    assert 4*18496*11000000-855296**2==82292752384
    # sin^2(pi/8)=(2-sqrt(2))/4 lies strictly between 1/36 and 1/6.
    assert (2-Q(4,6))**2<2<(2-Q(4,36))**2
    print('PASS. Hand certificates for n=28 and n=29 at k=5.')


def compare():
    count = 0
    for n in range(1,101):
        for k in range(1,n+1):
            got = interval(n,k)
            assert got is not None and got == sturm(n,k), (n,k,got)
            count += 1
    for n in range(21,35):
        assert interval(n,5)==(2,2 if n<=28 else 3)
    for n in [231,232,233,234,360,364,365,415]:
        assert interval(n,1)==sturm(n,1)
        count += 1
    assert interval(10**12,1)==(785399,785399)
    assert interval(33151,1)==(143,144)
    print('PASS. Independent arithmetic paths agree on',count,'pairs.')


def phase_on_addresses(L, upper, X):
    n = len(upper)
    root = sqrt(n)
    # The input-independent minus sign on u-perp precedes the phase call.
    wave = [L/root-w for w in upper]
    for i in X:
        wave[i] = -wave[i]
    updated = fsum(wave)/root
    return updated, [w-updated/root for w in wave]


def angles(n,k,t):
    b = sqrt(k/n)
    alpha = asin(b)
    a = cos(alpha)
    xi = pi/(4*t)
    assert xi < alpha < pi/(4*t-2)
    def closed(eta):
        omega = acos(a*cos(eta))
        lam = a*sin(eta)/sin(omega)
        mu = b/sin(omega)
        turn = complex(cos(2*t*eta),sin(2*t*eta))
        z = turn*complex(cos(2*t*omega),-lam*sin(2*t*omega))
        return z, mu*sin(2*t*omega)
    # This solves Re(Z_t)=0. The minimizer of H has a different role.
    lo,hi = 0.0,xi
    assert closed(lo)[0].real < 0 < closed(hi)[0].real
    for _ in range(70):
        mid = (lo+hi)/2
        if closed(mid)[0].real < 0:
            lo = mid
        else:
            hi = mid
    eta = (lo+hi)/2
    z,y = closed(eta)
    g = -z.imag
    assert abs(z.real)<1e-10 and g>=b
    c,s = cos(2*alpha),sin(2*alpha)
    v = 2*(t-1)*alpha
    r = c*cos(v)/(s*sin(v))
    assert 0.0 <= r <= 1.0
    w = sqrt(1-r*r)
    m = b/g
    h = sqrt(1-m*m)
    # Known upper output label direction. The parked component is negative.
    label = (m*y/a,h*(s*cos(v)+c*r*sin(v))/a,-h*w*sin(v)/a)
    assert abs(hypot(*label)-1)<1e-10
    return eta, r, w, m, h, label


def simulate(n,t,recipe,X):
    eta,r,w,m,h,label = recipe
    # Start with amplitudes m and h in the two branches.
    x,y,L = m,0.0,h
    U,V = [0.0]*n,[0.0]*n
    for j in range(1,t+1):
        C,S = cos((2*j-1)*eta),sin((2*j-1)*eta)
        R,U = phase_on_addresses(C*x+S*y,U,X)
        idle = -S*x+C*y
        x,y = C*R-S*idle,S*R+C*idle
        if j==t:
            W = [-w*v for v in V]
            V = [r*v for v in V]
        L,V = phase_on_addresses(L,V,X)
    # Decode in known bases. Account for norm outside the selected labels.
    flag,unused = m*x+h*L,-h*x+m*L
    address = []
    leakage = [unused]
    for uvw in zip(U,V,W):
        projected = fsum(d*q for d,q in zip(label,uvw))
        leakage.extend(q-d*projected for d,q in zip(label,uvw))
        address.append(-y/sqrt(n)-projected)
    return flag,address,leakage


def check_gates():
    worst = 0.0
    total = 0
    # Include every placement and zero, plus two larger sparse cases.
    cases = [(5,1),(10,2),(11,2),(16,3),(17,3),(12,1),(13,1),
             (25,2),(26,2),(23,1),(24,1),(25,1),(232,1),(28,5)]
    for n,k in cases:
        t,s = sturm(n,k)
        assert t==s and t>=2
        recipe = angles(n,k,t)
        for X in chain([()],combinations(range(n),k)):
            flag, address, leakage = simulate(n,t,recipe,X)
            err = hypot(flag-float(not X),*leakage,
                        *(u-float(i in X)/sqrt(k) for i,u in enumerate(address)))
            assert err<1e-10,(n,k,X,err)
            worst = max(worst,err)
            total += 1
    print('PASS. Cases',len(cases),'promised inputs',total,'max L2 error',format(worst,'.3g'))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    local_certificate()
    compare()
    check_gates()
