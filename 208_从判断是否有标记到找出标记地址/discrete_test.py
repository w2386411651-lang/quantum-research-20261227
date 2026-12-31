"""Exact checks for the discrete decision-to-search construction.

The local reflection is checked as a polynomial identity over Q.  The
multi-step completion and the endpoint interpolation are finite examples.
No time-asymptotic, reachability or circuit-complexity assertion is inferred
from finitely many examples.  Uses only the Python standard library.
"""
from fractions import Fraction as Q
from math import isqrt
from itertools import product


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def tr(A):
    return [list(row) for row in zip(*A)]


def dot(a, b):
    assert len(a) == len(b)
    return sum(x*y for x, y in zip(a, b))


def mul(A, B):
    cols = tr(B)
    return [[dot(r, c) for c in cols] for r in A]


def scale(c, A):
    return [[c*x for x in row] for row in A]


def add(A, B):
    return [[x+y for x, y in zip(r, s)] for r, s in zip(A, B)]


def block(*rows):
    return [sum(lines, []) for blocks in rows for lines in zip(*blocks)]


class Poly:
    """Reduced Q[x,c,a,s] modulo a^2=1-2*x^2 and s^2=1-c^2."""

    def __init__(self, data):
        if isinstance(data, Poly):
            self.d = data.d
        elif isinstance(data, dict):
            self.d = {k:v for k,v in data.items() if v}
        else:
            self.d = {(0,0,0,0):Q(data)} if data else {}

    def __eq__(self, rhs):
        return self.d == Poly(rhs).d

    def __neg__(self):
        return Poly({k:-v for k,v in self.d.items()})

    def __add__(self, rhs):
        d = self.d.copy()
        for k,v in Poly(rhs).d.items():
            d[k] = d.get(k,0)+v
        return Poly(d)

    __radd__ = __add__

    def __sub__(self, rhs):
        return self+(-Poly(rhs))

    def __rsub__(self, lhs):
        return (-self)+lhs

    def __mul__(self, rhs):
        d = {}
        for p,v in self.d.items():
            for q,w in Poly(rhs).d.items():
                i,j,k,l = [u+t for u,t in zip(p,q)]
                # Normal inputs have k,l <= 1, hence at most one
                # substitution per radical in each product.
                assert k <= 2 and l <= 2
                for b,e in product(range(1+k//2),range(1+l//2)):
                    key = (i+2*b,j+2*e,k%2,l%2)
                    d[key] = d.get(key,0)+v*w*(-2)**b*(-1)**e
        return Poly(d)

    __rmul__ = __mul__

    def first_weight(self):
        # At w=1, c=1, s=0.  n remains a parameter.
        return sum((Poly({(i,0,k,0):v}) for (i,j,k,l),v in self.d.items()
                    if l == 0), Poly(0))


def reflection():
    # x=1/sqrt(n), a=sqrt(1-2/n), c=cos(theta_1), s=sin(theta_1).
    # Coordinate order is (b,p,p',z).  The first three are at level 1,
    # the last is at level 2.  Only b,z participate in a paid reflection.
    x,c,a,s = [Poly({tuple(row):Q(1)}) for row in eye(4)]
    J = [[a,-x,-x,0],
         [x,(a+1)*Q(1,2),(a-1)*Q(1,2),0],
         [x,(a-1)*Q(1,2),(a+1)*Q(1,2),0],
         [0,0,0,1]]
    O = [[c,0,0,s],[0,1,0,0],[0,0,-1,0],[s,0,0,-c]]
    F = [[1,0,0,0],[0,-1,0,0],[0,0,-1,0],[0,0,0,-1]]
    M = mul(tr(J),mul(O,J))
    assert mul(tr(J),J) == eye(4)
    assert mul(M,M) == eye(4) and M == tr(M)
    # (w-1)/(n-2)=(1-c)/2.  These identities include arbitrary n>2.
    lam = x*x+(1-2*x*x)*(1-c)*Q(1,2)
    C = 1-2*lam
    S2 = 4*lam*(1-lam)
    assert C == a*a*c and C*C+S2 == 1

    # v is the encoded residual coordinate multiplied by sin(theta_0).
    b = [1,0,0,0]
    v = [0,x*(1-a*c),-x*(1+a*c),a*s]
    assert dot(v,b) == 0 and dot(v,v) == S2
    assert tr(M)[0] == [C]+v[1:]
    # In the non-unit basis (b,v), physical action is the old pulse
    # from r to b.  Checking both columns detects a reversed rotation.
    encode = tr([b,v])
    target = mul(encode,[[C,S2],[-1,C]])
    R = mul(F,M)
    assert mul(R,encode) == target
    assert mul(M,encode) != target
    assert mul(mul(M,F),encode) != target
    wrong = [row[:] for row in O]
    wrong[2][2] = 1
    assert mul(tr(J),mul(wrong,J))[0][0] != C

    # The level-2 coordinate is physically absent at w=1.
    def first(A):
        return [[Poly(t).first_weight() for t in row] for row in A]
    assert first([v])[0] == [0,x*(1-a),-x*(1+a),0]
    assert C.first_weight() == 1-2*x*x
    assert S2.first_weight() == 4*x*x*(1-x*x)
    assert first(R)[3][:3] == [0,0,0]
    low = [row[:3] for row in first(R)[:3]]
    assert mul(low,first(encode[:3])) == first(target[:3])
    assert mul(tr(low),low) == eye(3)
    print('PASS. Symbolic one-query lift, w=1 restriction and sign controls.')


def completion():
    # Two old coordinates on each of levels 0,1 and two new ones D on
    # level 1.  Exact Pythagorean half angles use w/n=b^2.  The unused
    # original coordinates and the active subspaces change every step.
    I = eye(2)
    Z = scale(0,I)
    u = [[1,0],[0,1]]
    p = [Q(3,5),Q(4,5)]
    q = [Q(-5,13),Q(12,13)]
    choices = [mul(tr([l]),[r]) for l,r in
               [(p,q),(q,p),(p,p),(q,q),(q,u[0]),(u[0],u[1])]]
    choices += [Z,I,[p,[-p[1],p[0]]]]
    steps = 0
    for m,r in [(4,3),(12,5),(24,7),(40,9),(112,15)]:
        n,w = m*m+r*r,r*r
        m0 = isqrt(n)
        a,b = Q(m,m0),Q(r,m0)
        assert m0*m0 == n and a*a+b*b == 1 and 0 < 2*w <= n
        c,s = 1-2*Q(w,n),2*a*b
        def H(U):
            return block([scale(a,I),Z,scale(-b,tr(U))],
                         [Z,I,Z],[scale(b,U),Z,scale(a,I)])
        U = I
        raw = dressed = old = eye(6)
        first = H(U)
        for B in choices:
            J = mul(tr(B),B)
            P = add(I,scale(-1,J))
            V = mul(U,add(I,scale(-2,P)))
            assert mul(tr(V),V) == I
            T = scale(-1,mul(U,P))
            A = B+T  # vertical stack
            assert mul(tr(A),A) == I
            def pulse(E):
                return block([add(I,scale(c-1,mul(tr(E),E))),scale(-s,tr(E))],
                             [scale(s,E),add(eye(4),scale(c-1,mul(E,tr(E))))])
            R,K,full = pulse(B+Z),pulse(Z+T),pulse(A)
            assert K == mul(H(V),tr(H(U)))
            assert full == mul(K,R) == mul(R,K)
            G = mul(tr(H(V)),mul(full,H(U)))
            assert G == mul(tr(H(U)),mul(R,H(U)))
            D00 = scale(b*b*(1-c),J)
            D01 = scale((1-a)*s,tr(B))
            D02 = scale(a*b*(1-c),mul(J,tr(U)))
            D12 = scale(-b*s,mul(B,tr(U)))
            D22 = scale(-1,mul(U,mul(D00,tr(U))))
            delta = block([D00,D01,D02],[scale(-1,tr(D01)),Z,D12],
                          [tr(D02),scale(-1,tr(D12)),D22])
            assert add(R,delta) == G
            raw = mul(full,raw)
            old = mul(R,old)
            dressed = mul(G,dressed)
            U = V
            steps += 1
        assert raw == mul(H(U),mul(dressed,tr(first)))
        assert raw[0][0] != old[0][0]   # boundary and hidden errors matter
    print('PASS. Completion, exact conjugated blocks and endpoint frames:',steps)


def cosk(x,k):
    a,b = Q(1),x
    for _ in range(k):
        a,b = b,2*x*b-a
    return a


def solve(A,y):
    n = len(y)
    T = [r+[b] for r,b in zip(A,y)]
    for i in range(n):
        j = next(j for j in range(i,n) if T[j][i])
        T[i],T[j] = T[j],T[i]
        T[i] = [x/T[i][i] for x in T[i]]
        for j in range(n):
            if j != i:
                T[j] = [a-T[j][i]*b for a,b in zip(T[j],T[i])]
    return [r[-1] for r in T]


def combine():
    # The residuals here are test inputs, not algorithm performance data.
    # All Chebyshev evaluations and the Vandermonde solve are rational.
    cases = 0
    for n,m in [(16000,32),(64000,64),(256000,128)]:
        for Y in [(1,),(1,2),(2,5,8),(1,2,3,4),(1,5,6,9)]:
            r = len(Y)
            C = [1-2*Q(w,n) for w in Y]
            X = [1-2*Q(w-1,n-2) for w in Y]
            assert all((n-2)*x == n*c for c,x in zip(C,X))
            A = [[cosk(x,j*m) for j in range(r)] for x in X]
            assert all(row == [cosk(cosk(x,m),j) for j in range(r)]
                       for row,x in zip(A,X))
            if 1 in Y:
                assert A[0] == [1]*r
            q = 24
            # pi>31/10 and arcsin(x)<=x/sqrt(1-x^2).
            # The longest interpolation path fits even the single-weight
            # lower bound, and each splitter angle lies in (0,pi/2).
            k,K = min(Y),max(Y)
            assert (40*(r-1)*m)**2*k < 31**2*(n-k)
            assert (40*q)**2*K < 31**2*(n-K)
            # cos(q theta)^2 and sin(q theta)^2 are the two weights.
            U = [cosk(c,q)**2 for c in C]
            assert all(0 < u < 1 for u in U)
            for signs in product((-1,1),repeat=r):
                g = [Q(v,n) for v in signs]
                target = [u*z/(1-u) for u,z in zip(U,g)]
                coeff = solve(A,target)
                assert sum(map(abs,coeff)) <= 1
                for u,z,row,h in zip(U,g,A,target):
                    v = dot(row,coeff)
                    assert v == h
                    assert u*z-(1-u)*v == 0
                    assert u*z+(1-u)*v != 0
                cases += 1
    print('PASS. Parallel interpolation and splitter cancellation:',cases)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    reflection()
    completion()
    combine()
