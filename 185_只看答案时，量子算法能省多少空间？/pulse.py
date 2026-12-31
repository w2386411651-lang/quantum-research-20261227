"""Exercise the unitary in pulse.md, including every flag and the inverse.
The interpolation and gate simulation use floating point. The Jacobian
block ranks (after nonzero row factors are removed) use fractions.
"""
from math import sqrt, sin, pi, asin, cos
from fractions import Fraction as F
import json


def polynomial(limit,n):
    nodes = [1-t/n for t in range(1,limit+1)]
    a = [0.]*limit
    for p in nodes:
        b = [1/sqrt(p)]
        for q in nodes:
            if p == q:
                continue
            b = [((b[j-1] if j else 0)-(q*b[j] if j<len(b) else 0))/(p-q)
                 for j in range(len(b)+1)]
        a = [x+y for x,y in zip(a,b)]
    return a


def unitary_test(limit,n,t):
    a = polynomial(limit,n)
    assert sum(abs(x) for x in a) < 4**limit
    # One and the same d works for all t at fixed L, n.
    d = 1
    while 1/sin(pi/(4*d+2)) < sum(abs(x) for x in a):
        d += 1
    c = 1/sin(pi/(4*d+2))
    weights = [abs(x)/c for x in a]
    weights.append(max(0,1-sum(weights)))
    z = sqrt(t/n)
    y = sqrt(1-t/n)
    u = [z,y]
    w = [y,-z]
    # Flatten (path, flags, marked/unmarked). Path limit is the zero block.
    flags = 1<<(2*limit-1)
    stride = 2*flags
    dim = stride*(limit+1)
    v = [0.]*dim
    v[0] = 1.
    direction = [float(i==0)-sqrt(weight) for i,weight in enumerate(weights)]
    length = sqrt(sum(x*x for x in direction))
    direction = [x/length for x in direction]

    def prepare():
        for b in range(stride):
            val = 2*sum(l*v[j*stride+b] for j,l in enumerate(direction))
            for j,l in enumerate(direction):
                v[j*stride+b] -= val*l

    def apply(inverse=False):
        prepare()
        for j in range(limit+1):
            start = j*stride
            if j == limit:
                for b in range(0,stride,4):
                    i = start+b
                    v[i:i+4] = v[i+2:i+4]+v[i:i+2]
                continue
            if a[j]<0:
                v[start:start+stride] = [-x for x in v[start:start+stride]]
            steps = list(range(2*j+1))
            if inverse:
                steps.reverse()
            for step in steps:
                # Flip a fresh flag on I-P (u) or I-Q (unmarked).
                r,s = u if step%2==0 else (0.,1.)
                mask = 1<<step
                for b in range(flags):
                    if b & mask:
                        continue
                    i = start+2*b
                    h = i+2*mask
                    val = r*(v[i]-v[h])+s*(v[i+1]-v[h+1])
                    v[i] -= r*val
                    v[i+1] -= s*val
                    v[h] += r*val
                    v[h+1] += s*val
        prepare()

    apply()
    entry = max(abs(v[i]-w[i]/c) for i in (0,1))
    for _ in range(d):
        v[0],v[1] = -v[0],-v[1]
        apply(True)
        for j in range(1,dim):
            v[j] = -v[j]
        apply()
    diff = sqrt(sum((v[i]-(w[i] if i<2 else 0.))**2 for i in range(dim)))
    # Erased label, both logical input basis directions, full Grover step.
    for basis,(a0,a1) in enumerate((u,w)):
        for m in range(30):
            angle = 2*m*asin(z)+basis*pi/2
            diff = max(diff,abs(z*a0+y*a1-cos(angle)),abs(y*a0-z*a1-sin(angle)))
            a0 = -a0
            dot = z*a0+y*a1
            a0,a1 = 2*z*dot-a0, 2*y*dot-a1
    assert max(entry,diff) < 5e-10
    return max(entry,diff)


def cheb(x, count, second=False):
    row = [F(1),2*x if second else x]
    for _ in range(2,count):
        row.append(2*x*row[-1]-row[-2])
    return row[:count]


def check_det(a, det):
    m = [row[:] for row in a]
    prod = 1
    for j in range(len(m)):
        assert m[j][j]
        prod *= m[j][j]
        for k in range(j+1,len(m)):
            coeff = m[k][j]/m[j][j]
            m[k] = [x-coeff*y for x,y in zip(m[k],m[j])]
    assert prod == det != 0


def chart(limit,n,m):
    nodes = [cheb(1-F(2*i,n),m+1)[-1] for i in range(limit+1)]
    assert nodes[0] == 1 and all(F(1,2)<x<1 for x in nodes[1:])
    blocks = 0
    for r in range(limit+1):
        for s in range(r,limit+1):
            cross = s!=r
            xs = nodes[int(cross):int(cross)+limit-s+1]
            # sin(theta_t) factors are nonzero by the test on the nodes.
            mat = [cheb(x,len(xs),cross) for x in xs]
            det = F(1)
            for j,x in enumerate(xs):
                det *= 2**max(0,j-1+int(cross))
                for y in xs[:j]:
                    det *= x-y
            check_det(mat,det)
            blocks += 1
    return blocks


if __name__ == "__main__":
    errors = [unitary_test(L,n,t) for L in range(1,5)
              for n in (2*L+1,17,31) for t in range(1,L+1)]
    blocks = sum(chart(L,n,m) for L in range(1,10)
                 for n,m in ((64*L,1),(1024*L+1,5),(99991,11)))
    print(json.dumps(dict(unitary_cases=len(errors), max_float_error=max(errors),
                          rational_blocks=blocks)))
