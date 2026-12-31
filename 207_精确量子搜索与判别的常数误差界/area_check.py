"""Exact finite examples for the ordered alternating-area lemma. Python 3.10+."""
from fractions import Fraction as Q
from math import prod


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mv(A, x):
    return [dot(row, x) for row in A]


def omega(x):
    # Diagonal 2-by-2 blocks [[0,1],[-1,0]], last coordinate idle in odd d.
    return [-x[i-1] if i % 2 else x[i+1] if i+1 < len(x) else Q(0)
            for i in range(len(x))]


def solve(A, B):
    """Gauss-Jordan elimination of A X = B with all right sides at once."""
    n = len(A)
    rows = [a+b for a, b in zip(A, B)]
    for i in range(n):
        j = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [u / rows[i][i] for u in rows[i]]
        for j in range(n):
            if i != j and rows[j][i]:
                rows[j] = [u-rows[j][i]*v for u, v in zip(rows[j], rows[i])]
    return [row[n:] for row in rows]


def pairing(u, v):
    d = len(u)//2
    return dot(u[:d],v[d:])-dot(u[d:],v[:d])


def subtract(u, v):
    return [a-b for a,b in zip(u,v)]


def normal(P, z):
    """Orthogonal residual from graph(P) by solving (I+P^2)x=u+Pv."""
    d = len(P)
    u,v = z[:d],z[d:]
    A = [[Q(i==j)+dot(a,b) for j,b in enumerate(P)] for i,a in enumerate(P)]
    b = [[p+q] for p,q in zip(u,mv(P,v))]
    x = [row[0] for row in solve(A,b)]
    return subtract(z,x+mv(P,x))


def check_middle(V, graphs):
    d = len(V[0])
    direct = projected = correction = Q(0)
    z = [Q(0)]*(2*d)
    b = None
    for i,(v,P) in enumerate(zip(V,graphs)):
        e = Q((-1)**i*(i+3),2*i+1)
        delta = [e*x for x in v]+[e*x/2 for x in omega(v)]
        assert not any(normal(P,delta))
        bnew = normal(P,z)
        if b is not None:
            assert b == normal(graphs[i-1],z)
            correction += pairing(subtract(bnew,b),z)
        b = bnew
        direct += e*dot(z[:d],omega(v))
        projected += pairing(b,delta)
        z = [x+y for x,y in zip(z,delta)]
        assert direct == projected == pairing(b,z)-correction
    assert direct != 0


def run(d):
    # Moment curve v(t)=(1,t,...). Each symplectic pair contributes
    # (t_j-t_i) t_i^(2r) t_j^(2r) to the ordered interaction.
    n = 2*d+4
    t = [Q(0), Q(1), 1+Q(1,10**12)] + list(map(Q, range(2,n-1)))
    V = [[s**j for j in range(d)] for s in t]
    M = [[dot(V[min(i,j)], omega(V[max(i,j)])) for j in range(n)]
         for i in range(n)]   # action = u^T M u / 2
    eye = [[Q(i == j) for j in range(d)] for i in range(d)]

    # A basis for every endpoint-zero loop: arbitrary tail, solve for head.
    W = [list(row) for row in zip(*V)]
    heads = solve([row[:d] for row in W], [row[d:] for row in W])
    loops = [[-row[k] for row in heads]+[Q(j == k) for j in range(n-d)]
             for k in range(n-d)]
    for x in loops:
        assert not any(mv(W,x))
    # Verify the entire loop quadratic form by polarization. The r=0
    # partial sums make the right-hand form strictly negative off zero.
    for x in loops:
        for y in loops:
            loss = Q(0)
            for r in range(0,d-1,2):
                a = b = Q(0)
                for j in range(n-1):
                    a += x[j]*V[j][r]
                    b += y[j]*V[j][r]
                    loss += (t[j+1]-t[j])*a*b
            assert dot(x,mv(M,y)) == -2*loss
            if x == y:
                assert loss > 0

    prev = None
    graphs = []
    for k in range(d, n-d+2):
        # Maximize u^T M u / 2 subject to V^T u=x. The multiplier is 2P x.
        A = [M[i][:k]+[-a for a in V[i]] for i in range(k)]
        A += [row[:k]+[Q(0)]*d for row in W]
        B = [[Q(0)]*d for _ in range(k)]+eye
        X = solve(A,B)
        assert [mv(A,col) for col in zip(*X)] == list(map(list,zip(*B)))
        P = [[u/2 for u in row] for row in X[k:]]
        assert P == list(map(list,zip(*P)))
        v = V[k-1]
        assert [2*u for u in mv(P,v)] == omega(v)
        if prev is not None:
            R = [[a-b for a,b in zip(x,y)] for x,y in zip(P,prev)]
            z = mv(R,v)
            s = dot(v,z)
            assert s > 0 and R == [[a*b/s for a in z] for b in z]
            assert dot(V[k-2],z) == dot(V[k-2],omega(v)) > 0
        prev = P
        graphs.append(P)
    check_middle(V[d-1:n-d+1],graphs)

    # One adjacent swap breaks the hypothesis. Barycentric weights
    # annihilate all powers up to d-1 on any d+1 distinct nodes.
    order = [0,2,1]+list(range(3,d+1))
    u = [1/prod(t[i]-t[j] for j in order if j != i) for i in order]
    assert not any(mv([[row[i] for i in order] for row in W],u))
    assert sum(u[i]*u[j]*dot(V[order[i]],omega(V[order[j]]))
               for i in range(d+1) for j in range(i+1,d+1)) > 0
    print(f"PASS d={d}: {(n-d)**2} loop entries, {n-2*d+2} prefixes and projected area identities, "
          f"{n-2*d+1} positive rank-one increments, one violating swap")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so checks remain enabled.")
    for dimension in (2,3,4,6):
        run(dimension)
