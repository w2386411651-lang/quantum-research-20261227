"""Bit-level checks of pair encodings, virtual oracles and the final readout.

No square-root approximations are needed. We work with raw columns before
division by the positive normalizers in the paper. Python 3.10+.
"""
from fractions import Fraction as Q
from itertools import product, permutations, combinations
from math import gcd, prod


def harmonic_coefficients(n,j):
    # A leading-subset triangular family of harmonic multilinear forms on
    # n-1 coordinates. Each column is a product of j disjoint differences.
    # Address n-1 is distinguished; other addresses follow by relabeling.
    cols=[]
    for B in combinations(range(n-1),j):
        if any(b<2*i+1 for i,b in enumerate(B)):
            continue
        A=[a for a in range(n-1) if a not in B][:j]
        coeff={():1}
        for a,b in zip(A,B):
            coeff={tuple(sorted(I+(i,))):v*sign for I,v in coeff.items()
                   for i,sign in ((a,-1),(b,1))}
        cols.append(coeff)
    return cols


def down_zero(col):
    result={}
    for I,v in col.items():
        for i in range(len(I)):
            J=I[:i]+I[i+1:]
            result[J]=result.get(J,0)+v
    assert not any(result.values())


def lifted(col,n,j):
    # (n-1-2j) times the harmonic lift.
    out={}
    for A,v in col.items():
        out[A+(n-1,)]=-(n-1-2*j)*v
        for i in range(n-1):
            if i not in A:
                B=tuple(sorted(A+(i,)))
                out[B]=out.get(B,0)+v
    return out


def exact_rank(columns):
    # Fraction-free elimination, rescaling by the gcd where useful.
    rows={}
    for col in columns:
        r=col[:]
        for i in range(len(r)):
            if not r[i]:
                continue
            if i not in rows:
                g=gcd(*r)
                rows[i]=[v//g for v in r]
                break
            u=rows[i]
            a,b=r[i],u[i]
            r=[b*v-a*w for v,w in zip(r,u)]
    return len(rows)


def reference_check(n):
    count=0
    for w in range(n+1):
        Xs=[set(A) for A in combinations(range(n),w)]
        columns=[]
        h=min(w,n-w)
        for j in range(min((n-1)//2,h)+1):
            N=n-2*j
            k=w-j
            for coeff in harmonic_coefficients(n,j):
                down_zero(coeff)
                f=[sum(v for A,v in coeff.items() if X.issuperset(A)) for X in Xs]
                assert any(f)
                columns.append(f)
                if j<h:
                    other=lifted(coeff,n,j)
                    down_zero(other)
                    g=[sum(v for A,v in other.items() if X.issuperset(A)) for X in Xs]
                    assert dot(f,g)==0 and dot(g,g)==k*(N-k)*dot(f,f)
                    columns.append(g)
                else:
                    g=[0]*len(f)
                for X,F,G in zip(Xs,f,g):
                    sign=1-2*int(n-1 in X)
                    assert N*sign*F == (N-2*k)*F + 2*G
                    assert N*sign*G == 2*k*(N-k)*F - (N-2*k)*G
        assert len(columns)==len(Xs)==exact_rank(columns)
        count+=len(columns)
    return count


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def check_cell(bits):
    # For N remaining addresses, use u_raw[i]=1 and
    # z_raw[i]=k-N*bits[i]. The second norm is zero at endpoints.
    n,k = len(bits),sum(bits)
    z = [k-n*b for b in bits]
    assert sum(z)==0 and sum(y*y for y in z)==n*k*(n-k)
    c = n-2*k
    for b,y in zip(bits,z):
        sign = 1-2*b
        assert n*sign == c+2*y
        assert n*sign*y == 2*k*(n-k)-c*y
    pairs = [(i,j) for i in range(n) for j in range(n) if i!=j]
    # Pair map and its transpose on the physical signed column.
    energy = 0
    back = [0]*n
    for i,j in pairs:
        diff = bits[i]-bits[j]
        assert z[j]-z[i] == n*diff
        back[i] -= diff
        back[j] += diff
        energy += diff*diff
    assert back == [2*y for y in z]
    assert energy == 2*k*(n-k)
    # Coefficients X,Y below mean X*u + s0*Y*z in unit columns.
    # Since s0*z_unit = 2*z_raw/(n*sqrt(n)), failure is a rational sum.
    for X,Y in [(1,0),(0,1),(3,-5),(-2,7)]:
        a = [Q(X)+Q(2*Y*y,n) for y in z]
        assert sum(t*t for t in a)/n == X*X+Q(4*k*(n-k),n*n)*Y*Y
        miss = sum(t*t for t,b in zip(a,bits) if not b)/n
        assert miss == Q(n-k,n)*(X+Q(2*k*Y,n))**2
    return len(pairs)


def check_virtual(bits):
    n,w = len(bits),sum(bits)
    calls = 0
    for a,b in permutations(range(n),2):
        if bits[a]==bits[b]:
            continue
        left = [i for i in range(n) if i not in (a,b)]
        virt = tuple(bits[i] for i in left)+(0,1)
        assert sum(virt)==w
        # Same for either orientation of a stored outer pair.
        assert bits[a if bits[a] else b] == 1
        for i in range(n):
            physical = 1-2*bits[left[i]] if i < n-2 else (1 if i==n-2 else -1)
            assert physical == 1-2*virt[i]
            calls += 1
    assert calls==2*w*(n-w)*n
    return calls


def walk(bits,left):
    # Recursively enumerate all ordered lists on a given actual input.
    yield left
    for i in left:
        for j in left:
            if bits[i]!=bits[j]:
                yield from walk(bits,tuple(t for t in left if t not in (i,j)))


def check_lists(bits):
    n,w = len(bits),sum(bits)
    h = min(w,n-w)
    tally = [0]*(h+1)
    for left in walk(bits,tuple(range(n))):
        j = (n-len(left))//2
        assert sum(bits[i] for i in left)==w-j
        tally[j]+=1
        if j==h and left:
            sign = 1 if w==j else -1
            assert all(1-2*bits[i]==sign for i in left)
    assert tally == [prod(2*(w-i)*(n-w-i) for i in range(j)) for j in range(h+1)]
    return sum(tally)

def coupling(n,w):
    # One active lower direction u and its perpendicular idle, with
    # nontrivial rational frame changes. Upper coefficients are in units
    # s=2*sqrt(p*(1-p)). The second copy is also scaled by s as a whole.
    p = Q(w,n)
    c = 1-2*p
    s2 = 1-c*c
    state = (Q(1),Q(0),Q(0))
    x = state
    y = (Q(0),)*3

    def step(z,u,v):
        l,r,h = z
        active = l*u+r*v
        idle = -l*v+r*u
        a = c*active-s2*h
        return (u*a-v*idle,v*a+u*idle,active+c*h),idle

    def bump(z,u,v,d):
        return (z[0]-d*v,z[1]+d*u,z[2])

    for a,b,g in [(3,4,5),(4,-3,5),(-5,12,13),(8,15,17),(7,-24,25)]*2:
        u,v = Q(a,g),Q(b,g)
        state,_ = step(state,u,v)
        x,A = step(x,u,v)
        y,B = step(y,u,v)
        # Reflection on the two copies of the idle component.
        x = bump(x,u,v,(c-1)*A+s2*B)
        y = bump(y,u,v,A-(1+c)*B)
        assert tuple(l+2*p*r for l,r in zip(x,y)) == state
        def mass(z):
            return z[0]**2+z[1]**2+s2*z[2]**2
        assert mass(x)+s2*mass(y)==1
        # Verify all n unnormalized output amplitudes on one weight.
        miss = sum((x[0]+2*(p-int(i<w))*y[0])**2 for i in range(w,n))/n
        assert miss == (1-p)*state[0]**2
    return 10


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    columns=sum(reference_check(n) for n in range(2,9))
    print('Exact reference ranks and phase blocks, total dimension',columns)
    inputs = paths = calls = cells = prefix = 0
    for n in range(2,9):
        for bits in product((0,1),repeat=n):
            inputs+=1
            cells+=check_cell(bits)
            paths+=check_lists(bits)
            calls+=check_virtual(bits)
        for w in range(1,n):
            prefix+=coupling(n,w)
    check_cell((0,))
    check_cell((1,))
    print('PASS. Exact checks for n=2..8')
    print('inputs',inputs,'ordered pair coordinates',cells,'lists including empty',paths)
    print('virtual phase calls',calls,'two-copy product prefixes',prefix)
