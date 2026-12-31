"""Independent finite checks for the real packing and the one-index lemma."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import maps as m
from itertools import product
from math import comb, sqrt
from random import Random
import json


def dot(a,b):
    assert len(a)==len(b)
    return sum(x*y for x,y in zip(a,b))


def matrices():
    cases=0
    for width in (1,2,4,8,9,12,16):
        perms=m.matrices(width)
        assert len(perms)==width
        n=len(perms[0])
        for p in perms:
            assert sorted(map(abs,p))==list(range(1,n+1))
        for a,p in enumerate(perms):
            inverse={abs(k):(j+1 if k>0 else -j-1) for j,k in enumerate(p)}
            for q in perms[:a]:
                # p^T q must square to -I.
                t=[inverse[abs(k)]*(1 if k>0 else -1) for k in q]
                for j,k in enumerate(t):
                    assert t[abs(k)-1]*(1 if k>0 else -1)==-j-1
                    cases+=1
    return cases


def signs_and_basis():
    tested=0
    error=0.
    for s in (4,12,16):
        H=m.hadamard(s)
        assert all(row[0]==1 and set(row)<={1,-1} for row in H)
        assert all(dot(row,col)==s*(j==k) for j,row in enumerate(H)
                   for k,col in enumerate(H))
        # Exact identity for any two unwhitened vectors alpha and beta and
        # any whitening parameter: frequency columns diagonalize the sum.
        for f,g in product(range(s),repeat=2):
            assert sum(row[f]*row[g] for row in H)==s*(f==g)
        for length in ((114,116) if s==4 else (124-s-4,124-s-6)):
            raw=[]
            for i in range(s):
                mat=[]
                for c,z in m.varying_basis(s,i,length):
                    assert c[i]==0.
                    error=max(error,abs(sum(c)+length*z))
                    mat.append(c+[z*sqrt(length)])
                for j,u in enumerate(mat):
                    for k,v in enumerate(mat):
                        error=max(error,abs(dot(u,v)-int(j==k)))
                raw.append(mat)
            # Sum over addresses of each cross-row outer product is symmetric.
            for j in range(s-1):
                for k in range(j):
                    for p in range(s+1):
                        for q in range(p):
                            skew=sum(R[j][p]*R[k][q]-R[j][q]*R[k][p] for R in raw)
                            error=max(error,abs(skew))
                            tested+=1
    assert error<1e-11
    return tested,error


def module_checks():
    # Check a different vector in each slot. Inputs use integers for
    # identical-coordinate modules. The varying modules also exercise
    # the whitening and omitted-address basis, in floating point.
    rng=Random(124)
    def rand(n):
        return [rng.randrange(-4,5) for _ in range(n)]
    mixerror=0.
    tests=0
    for s in (4,12,16):
        for mode in ('shared','varying'):
            for width in (range(1,min(s,12)+1) if mode=='shared' else [s-1]):
                y=2*m.order(width)+3
                b=m.module(mode,s,width,y)
                f,g=rand(y),rand(y)
                A,B=rand(s+1),rand(s+1)
                old=new=0
                for i in range(s):
                    if mode=='varying':
                        rows=[c+[e] for c,e in m.varying_basis(s,i,107)]
                        aa,bb=[dot(z,A) for z in rows],[dot(z,B) for z in rows]
                    else:
                        aa,bb=A[:width],B[:width]
                    u=[a*t for a in aa for t in f]
                    v=[a*t for a in bb for t in g]
                    p,q=m.forward(b,i,u),m.forward(b,i,v)
                    old+=dot(u,v)
                    new+=dot(p,q)
                    if mode=='shared':
                        assert dot(u,u)==dot(p,p)
                    else:
                        mixerror=max(mixerror,abs(dot(u,u)-dot(p,p))/max(1,dot(u,u)))
                    probe=rand(len(p))
                    mixerror=max(mixerror,abs(dot(p,probe)-dot(u,m.backward(b,i,probe)))/
                                 max(1,dot(u,u)))
                    tests+=1
                if mode=='shared':
                    assert old==new
                mixerror=max(mixerror,abs(old-new)/max(1,abs(old)))
    assert mixerror<1e-10
    return tests,mixerror


def count():
    addresses={i:m.group(i) for i in range(124)}
    assert [t[0] for t in addresses.values()]==[16]*112+[12]*12
    totals={}
    for s in (12,16):
        report=m.budget(s)
        pos=0
        for offset,r,d,block in m.layout(s):
            assert pos==offset
            kind,grp,rows,y,copies=block
            w=len(m.matrices(rows)[0])
            assert rows<=16 and w==m.order(rows)
            assert grp in (1,4,s)
            if kind=='shared':
                assert rows<=grp
            elif kind=='varying':
                assert rows==grp-1
            else:
                assert kind=='plain' and rows==1
            # Independent input/output length calculation.
            sz=((y+w-1)//w)*w*copies
            assert sz==m.block_cost(block)
            for col in (0,rows*y*copies-1):
                a,t=m.signed_map(block,s-1,col)
                assert 0<=a<sz and abs(t)==1
            pos+=sz
        assert report['work']==pos==(950419 if s==12 else 961014)
        for r in (3,4):
            N=124-s
            dim=comb(123,r)-comb(123,r-1)
            parts=m.sectors(s,r)
            assert sum(m.input_count(p) for p in parts)==dim
            for d in range(3):
                assert m.input_count(parts[d])==comb(s-1,d)*m.h(N,r-d)
            # Cross-check the coefficient dimensions after recoupling
            # outside the 4-address subgroup (only d=2 is split).
            x=s-4
            b=r-2
            for j in (0,1,2):
                total=sum(m.h(x,v) for v,u in m.splits(N+x,b+j,x) if u==b)
                assert total==comb(x,j)
                local=sum(m.h(3,v) for v,u in m.splits(N+x+3,r,3) if u==b+j)
                assert local==comb(3,2-j)
            for i in (0,1,2,3,s-1):
                address=i if s==16 else i+112
                for col in (0,dim//2,dim-1):
                    slot,sign=m.sample_column(address,r,col)
                    assert 7628<=slot<pos and sign in (-1,1)
        totals[str(s)]=report
    return totals


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("assertions required")
    signed=matrices()
    tested,err=signs_and_basis()
    paths,err2=module_checks()
    totals=count()
    print(json.dumps(dict(exact_skew_columns=signed, varying_cross_checks=tested,
        varying_float_error=err, maps_tested=paths, module_float_error=err2,
        layouts=totals, real_coordinates=True, total_qubits=28)))
