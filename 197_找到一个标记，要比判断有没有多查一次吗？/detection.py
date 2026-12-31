"""Verify the detection thresholds with integers.
No floating-point numbers or third-party packages. See boundary.tex.
"""
from math import prod
from pathlib import Path
import json,sys


def primal(row,t,B):
    M=row['n']*B
    roots=[B,2*B]+row['roots']
    points=row['peaks']
    assert len(roots)==t and len(points)==t-1 and roots[-1]<M
    assert all(a<b for a,b in zip(roots,roots[1:]))
    denom=prod(roots)**2
    for j,(a,r) in enumerate(zip(points,roots[1:])):
        last=j==len(points)-1
        right=M if last else roots[j+2]
        assert r<a<=right
        if last:
            assert a==M
        else:
            assert a<right
        # F(z)=prod(z-r) in the coordinate z=B*x.
        # U=F^2. Track U and U' exactly.
        F,D=1,0
        for q in roots:
            F,D=F*(a-q),D*(a-q)+F
        U,V=F*F,2*F*D
        # Log-concavity gives U(z)<=U(a)*exp(h/U(a)) with
        # h=max(0,U'(a)*(right-a),U'(a)*(r-a)).
        h=max(0,V*(right-a),V*(r-a))
        assert U>h and U*U<=denom*(U-h),(row['n'],j)
    return row['n']


def dual(row,t,B):
    M=(row['n']+1)*B
    points=row['next_nodes']
    assert len(points)==t-1 and 2*B<points[0] and points[-1]==M
    assert all(p<=M-B for p in points[:-1])
    assert all(a<b for a,b in zip(points,points[1:]))
    P=prod(points)
    Z=10**22
    acc=0
    for a in points:
        factor=Z
        # |ell_i(0)| divided by the known weight at node a/B.
        den=(a-B)*(a-2*B)*prod(abs(a-c) for c in points if c!=a)
        num=(P//a)*2*B*B*factor
        acc+=(num+den-1)//den
    assert acc<Z,(row['n'],acc)
    return Z-acc


def main(root):
    data=json.loads((root/'detection.json').read_bytes())
    B=data['den']
    assert type(B)==int and B>0
    prev=0
    assert len(data['rows'])==127
    sizes={}
    for t,item in enumerate(data['rows'],2):
        assert item['t']==t
        row=item['D']
        values=[row['n']]+row['roots']+row['peaks']+row['next_nodes']
        assert all(type(i)==int for i in values)
        n=primal(row,t,B)
        dual(row,t,B)
        assert n>prev and n>=3
        prev=sizes[t]=n
    assert sizes[2]==3 and sizes[128]==11029
    print('PASS. Detection thresholds',len(sizes),'final length',prev)
    return sizes


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main(Path(__file__).resolve().parent)
