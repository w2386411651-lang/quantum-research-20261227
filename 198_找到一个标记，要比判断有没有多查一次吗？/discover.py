"""Find contacts for the first-layer search test. Discovery only.
Uses NumPy for linear algebra. No numerical result is trusted by the verifier.
"""
import numpy as np
import json,sys
from pathlib import Path


def calc(x,n):
    d=n-x
    z=x[:,None]-x
    np.fill_diagonal(z,np.inf)
    E=1/z
    Z=np.abs(E)*x
    np.fill_diagonal(Z,1)
    c=np.prod(Z,axis=1)*2/((x-1)*(x-2))
    def du(l):
        return (c/(d*np.sqrt(1+l/d))).sum()
    l,r=0,-d[-1]
    if du(0)>0:
        for _ in range(55):
            m=(l+r)/2
            if m==r or m==l:
                break
            if du(m)>0:
                l=m
            else:
                r=m
    v=c*np.sqrt(1+l/d)
    J=1/x+E
    G1=1/(x-1)
    G2=1/(x-2)
    np.fill_diagonal(J,-E.sum(axis=1)-G1-G2+.5*(1/d-1/(d+l)))
    A=v@J
    Q=E**2*(v[:,None]+v)
    H=(J.T*v)@J-Q
    H[np.diag_indices(len(c))]+=Q.sum(axis=1)-(v.sum()-v)/x**2+v*(G1**2+G2**2+.5*(1/d**2-1/(d+l)**2))
    if l>0:
        cross=(.5*v/(d+l))@J+.5*v/(d+l)**2
        H+=np.outer(cross,cross)/(.25*v/(d+l)**2).sum()
    return v.sum(),l,A,H,c


def optimize(n,x,debug=False):
    x=x.copy()
    for it in range(40):
        s,l,A,H,c=calc(x,n)
        h=np.linalg.solve(H,-A)
        if debug:
            print(it,'L',s,'u',l,'end',x[-1]-n,'h',np.linalg.norm(h),'A',np.linalg.norm(A))
        if max(abs(h))<1e-11:
            break
        if h@A>0:
            h=-A/np.diag(H).clip(min=1e-8)
        for j in range(35):
            y=x+h*(.5**j)
            if y[0]<=2 or not np.all(np.diff(y)>0) or y[-2]>=n or y[-1]<=n:
                continue
            if calc(y,n)[0]<=s+max(0,1e-14+(.5**j)*.01*h@A):
                x=y
                break
        else:
            break
    return s,l,x,c


def init(n,t,row):
    p=row['D']
    x=np.array(p['peaks'],dtype=float)*n/(1e12*p['n'])
    x[-1]=n+4.13
    return x


from decimal import Decimal as D, localcontext
from math import prod

BASE=10**30
XDEN=10**16


def candidates(n,x,u):
    """Canonical interpolation amplitudes at rounded contact points."""
    z=[round(float(v)*XDEN) for v in x]
    A=D(n)
    with localcontext() as ctx:
        ctx.prec=66
        nodes=[D(v)/XDEN for v in z]
        d=[A-v for v in nodes]
        c=[2*prod(y/abs(y-v) for y in nodes if y!=v)/((v-1)*(v-2)) for v in nodes]
        l=D(float(u))
        for _ in range(5):
            a=[f/(1+l/e).sqrt() for f,e in zip(c,d)]
            delta=sum(v/e for v,e in zip(a,d))
            slope=-sum(v/(e*(e+l)) for v,e in zip(a,d))/2
            l-=delta/slope
        a=[f/(1+l/e).sqrt() for f,e in zip(c,d)]
        s=sum(a)
        b=[(l*A).sqrt()*v/e for v,e in zip(a,d)]
        a=[round(v*BASE/s) for v in a]
        b=[round(v*BASE/s) for v in b]
        a[0]+=BASE-sum(a)
        b[0]-=sum(b)
        r=round((1/s**2+D('1e-11'))*BASE)
        return dict(n=n,nodes=z,alpha=a,beta=b,r=r)


def produce(rows):
    from collections import Counter
    answer=[]
    for t,row in enumerate(rows[1:],3):
        assert row['t']==t
        n=row['D']['n']
        rowout=dict(t=t)
        for nn in (n,n-1):
            s,l,x,c=optimize(nn,init(nn,t,row))
            if s>1:
                rowout['upper']=candidates(nn,x,l)
                break
            rowout['restrict']=dict(n=nn,nodes=[round(float(v)*XDEN) for v in x],
                                    u=round(float(l)*XDEN))
        assert 'upper' in rowout,t
        answer.append(rowout)
        if t<10 or t%20==0:
            print(t,n,rowout['upper']['n'],flush=True)
    print(Counter('restrict' in row for row in answer))
    return dict(B=BASE,Z=XDEN,rows=answer)


if __name__=='__main__':
    src=Path(sys.argv[1])
    out=Path(sys.argv[2])
    if out.exists():
        raise SystemExit('Choose an unused name for the candidate witnesses.')
    rows=json.loads(src.read_bytes())
    assert rows['den']==10**12 and len(rows['rows'])==127
    data=produce(rows['rows'])
    with out.open('x',encoding='ascii') as f:
        f.write(json.dumps(data,separators=(',',':'))+'\n')
