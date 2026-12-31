"""An end-to-end rational example with an intentionally nonoptimal decision path.

Only final table formatting uses floating point.  All equalities, signs,
norm caps and budgets are checked with exact arithmetic.
"""
from fractions import Fraction as Q
from itertools import count
from math import isqrt

Y = (1, 2, 4)
E = (Q(1),) + (Q(0),)*len(Y)
ZERO = (Q(0),)*len(E)


def cheb(c,k):
    """cos(k theta), given c=cos(theta)."""
    a,b = Q(1),c
    for _ in range(k):
        a,b = b,2*c*b-a
    return a


def stage(n,y):
    # First odd m for which cos(m theta_0(y))<0.
    c = 1-Q(2*y,n)
    u,v = Q(1),c
    for m in count(1):
        if m%2 and v < 0:
            return m,-v
        u,v = v,2*c*v-u


def plus(x,z):
    return tuple(a+b for a,b in zip(x,z))


def times(k,x):
    return tuple(k*a for a in x)


def project(x,j,l2):
    # Basis e, R_j = lambda_j r_j, with squared norm l2 on R_j.
    v = (x[0]+l2*x[j])/(1+l2)
    J = tuple(v if k in (0,j) else Q(0) for k in range(len(E)))
    P = plus(x,times(-1,J))
    return J,P


def pulse_check(c,x,r,j,l2,m):
    # Check the odd-block collapse by running single paid pulses.  y is
    # the active upper amplitude divided by sin(theta), mapped back by B*.
    s2 = 1-c*c
    y = ZERO
    for _ in range(m):
        J,P = project(x,j,l2)
        Jr,Pr = project(r,j,l2)
        x,y,r = (plus(times(c,x),times(s2,plus(Pr,times(-1,y)))),
                 plus(J,times(c,y)),plus(Jr,plus(P,times(-c,Pr))))
    return x,r


def run(n,w,stages):
    # Each stage uses a fresh upper coordinate.  Old upper amplitudes are
    # never used again.  The new auxiliary D is stored in the moving frame
    # U and divided by sin(theta_0(w)), so no irrational radicals remain.
    c = 1-Q(2*w,n)
    x,r = E,ZERO
    plain = E
    product_value = Q(1)
    for j,(m,l2) in enumerate(stages,1):
        g = cheb(c,m)
        J,P = project(plain,j,l2)
        plain = plus(times(g,J),P)
        product_value *= (g+l2)/(1+l2)
        assert plain[0] == product_value
        # An odd number of completed pulses gives a rotation by m*theta
        # on J and by -theta on P, then changes the auxiliary frame by J-P.
        if n <= 4096:
            check = pulse_check(c,x,r,j,l2,m)
        J,P = project(x,j,l2)
        Jr,Pr = project(r,j,l2)
        x = plus(times(g,J),plus(times(c,P),times(1-c*c,Pr)))
        r = plus(Jr,plus(P,times(-c,Pr)))
        if n <= 4096:
            assert check == (x,r)
    assert plain[0] == 0
    assert any(plain[1:])  # the original decision really has residuals
    return x[0]


def solve(A,y):
    rows = [list(row)+[z] for row,z in zip(A,y)]
    for j in range(len(rows)):
        k = next(k for k in range(j,len(rows)) if rows[k][j])
        rows[j],rows[k] = rows[k],rows[j]
        rows[j] = [v/rows[j][j] for v in rows[j]]
        for i,row in enumerate(rows):
            if i != j:
                rows[i] = [a-row[j]*b for a,b in zip(row,rows[j])]
    return tuple(row[-1] for row in rows)


def example(n):
    stages = [stage(n,y) for y in Y]
    t = sum(m for m,l2 in stages)
    g = [run(n,w,stages) for w in Y]
    peak = max(map(abs,g))
    assert 0 < peak < 1
    L = isqrt(n)//8
    assert L>0 and (len(Y)-1)*L <= t
    A = [[cheb(1-Q(2*(w-1),n-2),j*L) for j in range(len(Y))]
         for w in Y]
    # q theta_0(max Y) < pi/2 follows from arcsin(z)<=z/sqrt(1-z^2)
    # and pi>31/10.  Try positive q in increasing order.
    for q in count(1):
        assert (40*q)**2*max(Y) < 31**2*(n-max(Y))
        C = [cheb(1-Q(2*w,n),q)**2 for w in Y]
        assert all(0 < z < 1 for z in C)
        rhs = [r*z/(1-z) for r,z in zip(g,C)]
        coeff = solve(A,rhs)
        norm = sum(map(abs,coeff))
        if norm <= 1:
            break
    for row,r,z,h in zip(A,g,C,rhs):
        out = sum(v*c for v,c in zip(row,coeff))
        assert out == h
        assert z*r-(1-z)*out == 0
    # At weight zero all lower rotations and both splitters are identities.
    assert all(cheb(Q(1),k)==1 for k in [q]+[m for m,l2 in stages])
    return t,L,q,peak,norm,t+2*q+1


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    print('n       t    L    q    max|g|        coefficient_l1   queries')
    for exponent in range(10,17):
        n = 2**exponent
        t,L,q,peak,norm,cost = example(n)
        print(f'{n:5d} {t:4d} {L:4d} {q:4d}    {float(peak):.7e}   {float(norm):.9f}   {cost:4d}')
    print('PASS. Exact cancellation for all positive weights in all examples.')
