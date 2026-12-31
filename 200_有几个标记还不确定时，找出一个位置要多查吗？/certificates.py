"""Verify three families of polynomial thresholds with integers.
No floating-point numbers or third-party packages. See sparse.tex.
"""
from math import prod, isqrt
from pathlib import Path
import json,sys


def primal(row,t,weighted,B):
    M=row['n']*B
    roots=[B,2*B]+row['roots']
    points=row['peaks']
    assert len(roots)==t and len(points)==t-1 and roots[-1]<M
    assert all(a<b for a,b in zip(roots,roots[1:]))
    denom=prod(roots)**2*(M if weighted else 1)
    if weighted==2:
        denom*=(2*M)**2
    for j,(a,r) in enumerate(zip(points,roots[1:])):
        last=j==len(points)-1
        right=M if last else roots[j+2]
        assert r<a<=right
        if last and not weighted:
            assert a==M
        else:
            assert a<right
        # F(z)=prod(z-r) in the coordinate z=B*x.
        # U=F^2 or (M-z)*F^2. Track U and U' exactly.
        F,D=1,0
        for q in roots:
            F,D=F*(a-q),D*(a-q)+F
        if weighted==2:
            F,D=F*(a-2*M),D*(a-2*M)+F
        U,V=F*F,2*F*D
        if weighted:
            U,V=U*(M-a),V*(M-a)-U
        # Log-concavity gives U(z)<=U(a)*exp(h/U(a)) with
        # h=max(0,U'(a)*(right-a),U'(a)*(r-a)).
        h=max(0,V*(right-a),V*(r-a))
        assert U>h and U*U<=denom*(U-h),(row['n'],j)
    return row['n']


def dual(row,t,weighted,B):
    M=(row['n']+1)*B
    points=row['next_nodes']
    assert len(points)==t-1 and 2*B<points[0] and points[-1]<=M
    assert all(a<b for a,b in zip(points,points[1:]))
    P=prod(points)
    Z=10**22
    acc=0
    for a in points:
        assert not weighted or a<M
        factor=(isqrt(M*Z*Z//(M-a))+1) if weighted else Z
        # |ell_i(0)| divided by the known weight at node a/B.
        den=(a-B)*(a-2*B)*prod(abs(a-c) for c in points if c!=a)
        num=(P//a)*2*B*B*factor
        if weighted==2:
            num*=2*M
            den*=2*M-a
        acc+=(num+den-1)//den
    assert acc<Z,(row['n'],acc)
    return Z-acc


def main(path,expected=None):
    data=json.loads(path.read_text('ascii'))
    B=data['den']
    assert type(B)==int and B>0
    prev=0
    old=both=0
    total=0
    margins=[]
    for t,item in enumerate(data['rows'],2):
        assert item['t']==t
        if t==2:
            assert item['W'] is item['R'] is None
        for key,d,w in [('D',t,False),('W',t-1,True),('R',t-1,2)]:
            row=item[key]
            if row is None:
                assert key in ('W','R') and t==2
                continue
            values=[row['n']]+row['roots']+row['peaks']+row['next_nodes']
            assert all(type(i)==int for i in values)
            primal(row,d,w,B)
            margins.append(dual(row,d,w,B))
        n=item['D']['n']
        assert n>prev and n>=3
        if t==2:
            assert n==3
            old=both=1  # n=2 by direct inspection
        else:
            m=item['R']['n']
            assert prev<item['W']['n']<=m<=n
            old+=item['W']['n']-prev
            both+=m-prev
        if t<10 or t%20==0 or t==len(data['rows'])+1:
            print('queries',t,'last detection length',n,'verified search through',
                  2 if t==2 else m)
        total+=1
        prev=n
    if expected:
        assert (total+1,prev,old,both)==expected
    print('PASS. Threshold pairs',len(margins),'n_max',prev,
          'original',old,'improved equal-cost lengths',both,'minimum dual margin in 1e-22 units',min(margins))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('sparse.json'))
