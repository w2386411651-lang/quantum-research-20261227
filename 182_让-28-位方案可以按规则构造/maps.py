"""Concrete middle-query maps for the real 28-qubit construction.

Input columns are in the ordered orthonormal bases of construction.md.
Each signed permutation is stored as its 1-based signed image list.
All module generators and capacity counts use integers only.
"""
from functools import cache
from math import comb, sqrt
import json


def h(n, r):
    return comb(n,r) - (comb(n,r-1) if r else 0)


def splits(n,r,p):
    q = n-p
    parts = [(a,b) for a in range(min(p//2,r)+1)
             for b in range(min(q//2,r-a)+1) if r-a-b <= min(p-2*a,q-2*b)]
    assert sum(h(p,a)*h(q,b) for a,b in parts) == h(n,r)
    return parts


def ident(n):
    return tuple(range(1,n+1))


def kron(x,y):
    return tuple((1 if a*b>0 else -1)*((abs(a)-1)*len(y)+abs(b))
                 for a in x for b in y)


def skew(d):
    pairs = {1:[],2:[(1,1)],4:[(1,1),(2,3),(3,2)],
             8:[(1,1),(2,3),(3,6),(4,7),(5,4),(6,5),(7,2)]}
    for a,b in pairs[d]:
        yield tuple((1+(x^a))*(-1)**((b&x).bit_count()%2) for x in range(d))


def order(m):
    for w,d in [(1,1),(2,2),(4,4),(8,8),(9,16),(12,64),(16,128)]:
        if m <= w:
            return d
    raise ValueError(m)


@cache
def matrices(m):
    d = order(m)
    if d<=8:
        return (ident(d),*skew(d))[:m]
    z,x,e = (1,-2),(2,1),(2,-1)
    k = [kron(z,j) for j in skew(8)] + [kron(e,ident(8))]
    h0 = kron(x,ident(8))
    return tuple([ident(d)]+[kron(j,ident(d//16)) for j in k]
                 +[kron(h0,j) for j in skew(d//16)])[:m]


@cache
def hadamard(s):
    if s in (4,8,16):
        return tuple(tuple((-1)**((i&j).bit_count()%2) for j in range(s)) for i in range(s))
    if s != 12:
        raise ValueError(s)
    residues = {(x*x)%11 for x in range(1,11)}
    return tuple([(1,)*12]+[(1,)+tuple(1 if (j-i)%11 in residues else -1
                                       for j in range(11)) for i in range(11)])


def varying_basis(s, i, length):
    """Columns for the one-extra-index module, as (c, E1 coefficient).

    C is the local address group of size s, i is omitted. length=|B|-2b
    for the outside set B and its harmonic degree b. The E1 direction
    here is unnormalized and has squared norm length.
    """
    H = hadamard(s)
    # A fixed orthonormal basis of 1-perp in frequency coordinates.
    for a in range(1,s):
        g = [1/sqrt(a*(a+1))]*a+[-a/sqrt(a*(a+1))]+[0.]*(s-a-1)
        c = [sum(g[j]*H[i][j]*H[k][j] for j in range(s))/sqrt(s) for k in range(s)]
        assert abs(c[i])<1e-12
        c[i] = 0.
        alpha = (1/sqrt(1+(s-1)/length)-1)/(s-1)
        delta = alpha*sum(c)
        c = [val+delta if k!=i else 0. for k,val in enumerate(c)]
        yield c,-sum(c)/length


def ceildiv(n,d):
    return (n+d-1)//d


def module(mode, group, m, y, copies=1):
    """Return (kind, group size, rows, width, copies).
    Plain means identity. Shared uses signs. Varying uses varying_basis.
    """
    if mode=='varying':
        assert m==group-1
    if mode=='shared':
        assert m<=group
    assert copies>0 and y>0
    return mode,group,m,y,copies


def block_cost(block):
    _,_,m,y,copies=block
    d=order(m)
    return copies*d*ceildiv(y,d)


def cost(plan):
    return sum(map(block_cost,plan))


def input_count(plan):
    return sum(m*y*z for _,_,m,y,z in plan)


def stripe(x,y,s,cap):
    ans=[]
    q,r=divmod(x,cap)
    if q:
        ans.append(module('shared',s,cap,y,q))
    if r:
        ans.append(module('shared',s,r,y))
    return tuple(ans)


def scale(plan,factor):
    return tuple((a,b,c,d,e*factor) for a,b,c,d,e in plan)


@cache
def common(n,r,s):
    # Each return value is (the packed layout, the reproducible split tree).
    if r<2:
        return (module('plain',1,1,h(n,r)),), {'n':n,'r':r,'leaf':True}
    p=n//2
    q=n-p
    plan=()
    tree=[]
    for a,b in splits(n,r,p):
        x,y=h(p,a),h(q,b)
        left,lsub=common(p,a,s)
        right,rsub=common(q,b,s)
        options=[
            ('rows',stripe(x,y,s,12),None),
            ('cols',stripe(y,x,s,12),None),
            ('recurse-right',scale(right,x),rsub),
            ('recurse-left',scale(left,y),lsub)
        ]
        tag,chosen,child=min(options,key=lambda o:cost(o[1]))
        assert input_count(chosen)==x*y
        tree.append((a,b,tag,child))
        plan+=chosen
    assert input_count(plan)==h(n,r)
    return plan,{'n':n,'r':r,'parts':tree}


def sectors(s,r):
    N=124-s
    sections=[]
    sections.append(common(N,r,s)[0])
    sections.append((module('varying',s,s-1,h(N,r-1)),))
    y=h(N,r-2)
    outside=s-4
    split1=stripe(comb(outside,2),y,4,4)
    split2=(module('varying',4,3,y,outside),)
    split3=(module('plain',1,1,3*y),)
    sections.append(split1+split2+split3)
    sections.append((module('plain',1,1,sum(comb(s-1,r-b)*h(N,b)
                                                  for b in range(r-2))),))
    for d,section in enumerate(sections[:3]):
        assert input_count(section)==comb(s-1,d)*h(N,r-d)
    assert sum(map(input_count,sections))==h(123,r)
    return sections


def layout(s):
    offset=0
    # The first entries reserve dimensions 1,1,C(123,1),C(123,2).
    for r,section,plan in [(0,0,(module('plain',1,1,7628),))]+[
            (r,d,p) for r in (3,4) for d,p in enumerate(sectors(s,r))]:
        for block in plan:
            yield (offset,r,section,block)
            offset+=block_cost(block)


def signed_map(block,i,column):
    """One input column -> (output index, sign), all indices local to block.
    The column number runs through (copy, row, within-row position).
    i is the omitted address relative to its 12/16-member group.
    """
    mode,s,m,y,copies=block
    assert 0<=column<copies*m*y
    copy,z=divmod(column,m*y)
    a,t=divmod(z,y)
    d=order(m)
    pos=matrices(m)[a][t%d]
    sign=(1 if pos>0 else -1)
    if mode=='shared':
        sign*=hadamard(s)[i%s][a]
    return (copy*ceildiv(y,d)+t//d)*d+abs(pos)-1,sign


def forward(block,i,vector):
    out=[0]*block_cost(block)
    assert len(vector)==input_count([block])
    for z,value in enumerate(vector):
        j,t=signed_map(block,i,z)
        out[j]+=t*value
    return out


def backward(block,i,vector):
    """Adjoint of the linear block. A block need not itself be isometric."""
    assert len(vector)==block_cost(block)
    out=[]
    for z in range(input_count([block])):
        j,t=signed_map(block,i,z)
        out.append(t*vector[j])
    return out


def group(i):
    if not 0<=i<124:
        raise ValueError(i)
    if i<112:
        return 16,i%16
    return 12,i-112


def sample_column(address, r, col):
    """One address and one basis coordinate -> absolute working index and sign.
    Use r=0 for the combined low-edge buffer and r=3 or 4 otherwise.
    col is relative to the edge, not to the entire buffer.
    """
    s,i=group(address)
    for base,edge,_,block in layout(s):
        if r!=edge:
            continue
        size=input_count([block])
        if col<size:
            j,t=signed_map(block,i,col)
            return base+j,t
        col-=size
    raise ValueError('coordinate out of bounds')


def budget(s):
    by_edge={str(r):list(map(cost,sectors(s,r))) for r in (3,4)}
    total=7628+sum(sum(v) for v in by_edge.values())
    assert 2**19<total<=2**20
    assert sum(block_cost(v) for _,_,_,v in layout(s))==total
    return dict(work=total, edges=by_edge, blocks=sum(1 for _ in layout(s)))


if __name__=='__main__':
    import sys
    if len(sys.argv)==4:
        print(json.dumps(sample_column(*map(int,sys.argv[1:]))))
    else:
        print(json.dumps({s:budget(s) for s in (12,16)},indent=2))
