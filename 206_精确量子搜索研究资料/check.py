"""Finite exact tests for area.md. Python 3.10+, standard library only."""
from fractions import Fraction as Q


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def tr(A):
    return [list(row) for row in zip(*A)]


def mul(A, B):
    return [[dot(a,b) for b in tr(B)] for a in A]


def eye(d):
    return [[Q(i==j) for j in range(d)] for i in range(d)]


def invert_positive(A):
    """Symmetric positive definiteness by leading pivots, then inverse."""
    d = len(A)
    assert A == tr(A)
    M = [a+b for a,b in zip(A,eye(d))]
    for j in range(d):
        assert M[j][j] > 0
        M[j] = [x / M[j][j] for x in M[j]]
        for i in range(d):
            if i != j:
                M[i] = [x - M[i][j]*y for x,y in zip(M[i],M[j])]
    result = [row[d:] for row in M]
    assert mul(A,result) == eye(d)
    return result


def skew(x):
    # The proof normalizes the operator norm to 2.
    return [2*(-x[i-1] if i%2 else x[i+1] if i+1 < len(x) else Q(0))
            for i in range(len(x))]


def triangles(d):
    basis = eye(d)
    directions = []
    total = [Q(0)]*d
    cost = Q(0)
    for i in range(0,d-1,2):
        e,f = basis[i:i+2]
        for v in (e,[-x-y for x,y in zip(e,f)],f):
            directions.append(v)
            cost += dot(total,skew(v))
            total = [x+y for x,y in zip(total,v)]
            assert dot(total,total) <= 1
        assert not any(total)
    assert cost == -2*(d//2)
    return directions


def check(directions,eps):
    d = len(directions[0])
    L = Q(100*d*d)/(eps*eps)
    P0 = [[-L*x for x in row] for row in eye(d)]
    maximum = Q(0)
    for j,v in enumerate(directions):
        V = directions[:j+1]
        # K is the symmetric matrix for the time-ordered area.
        K = [[dot(V[min(a,b)],skew(V[max(a,b)]))/2
              for b in range(j+1)] for a in range(j+1)]
        D = [[L*dot(x,y)-K[a][b]+eps*(a==b)
              for b,y in enumerate(V)] for a,x in enumerate(V)]
        H = invert_positive(D)
        U = [[L*q for q in row] for row in mul(H,V)]
        SU = mul(tr(V),U)
        P = [[L*(x-(a==b)) for b,x in enumerate(row)] for a,row in enumerate(SU)]
        assert P == tr(P)
        assert mul([[x-eps*(a==b) for b,x in enumerate(row)]
                    for a,row in enumerate(K)],U) == mul(V,P)
        # A one-coordinate maximization adds a positive semidefinite
        # matrix of rank at most one.
        diff = [[x-y for x,y in zip(a,b)] for a,b in zip(P,P0)]
        diagonal = [row[k] for k,row in enumerate(diff)]
        assert min(diagonal) >= 0
        t = max(range(d),key=diagonal.__getitem__)
        if diagonal[t]:
            assert diff == [[x*y/diagonal[t] for y in diff[t]] for x in diff[t]]
        else:
            assert not any(x for row in diff for x in row)
        P0 = P
        # Squared distance from (v,Omega v/2) to graph(P).
        A = [[Q(a==b)+dot(x,y) for b,y in enumerate(P)] for a,x in enumerate(P)]
        residual = [p/2-dot(row,v) for p,row in zip(skew(v),P)]
        dist2 = dot(residual,[dot(row,residual) for row in invert_positive(A)])
        assert dist2 >= 0
        maximum = max(maximum,dist2)
    return maximum


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    for d in range(2,11):
        triangles(d)
    cases = [triangles(d) for d in (2,3,4,5,6)]
    e,f = eye(2)
    # The closed vector (1,0,-1) has zero area. Coupling to f is
    # nonzero so the unpenalized prefix maximum can be infinite.
    cases.append([e,f,e])
    for case in cases:
        data = [check(case,Q(1,2**k)) for k in (2,4,6)]
        assert data[0] > data[1] > data[2]
        assert all(v < 16*Q(1,2**k) for v,k in zip(data,(2,4,6)))
        print('d',len(case[0]),'segments',len(case),'max residual squared',
              [f'{float(v):.6g}' for v in data])
    print('PASS. Exact triangle, penalized prefix and graph checks.')
