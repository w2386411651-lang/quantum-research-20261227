"""General all-algorithm lower bound, proved by decreasing potentials.
The verifier reconstructs the actual query action on scalar directions.
It needs neither a solver nor the linear-map code used for discovery.
"""
from math import lcm
from fractions import Fraction as Q
from pathlib import Path
import json, sys


def quadratic(row,v):
    if len(row)==7:
        a,b,c,d,e,f=v
        return (row[0]*a*b+row[1]*b*b+row[2]*a*c+row[3]*b*c+
                row[4]*c*c+row[5]*d*e+row[6]*f*f)
    if len(row)==4:
        a,b,c=v
        return row[0]*a*a+row[1]*a*b+row[2]*b*b+row[3]*c*c
    assert len(row)==10
    a,b,c,d,e,f=v
    return (row[0]*a*a+row[1]*a*b+row[2]*b*b+row[3]*a*c+
            row[4]*b*c+row[5]*c*c+row[6]*d*d+row[7]*d*e+
            row[8]*e*e+row[9]*f*f)


def positive(d,form):
    # 2 times the symmetric matrix by polarization, then exact
    # fraction-free elimination. All leading minors must be positive.
    E=[[int(i==j) for j in range(d)] for i in range(d)]
    v=[form(e) for e in E]
    H=[[form([a+b for a,b in zip(x,y)])-v[i]-v[j]
        for j,y in enumerate(E)] for i,x in enumerate(E)]
    prev=1
    for i in range(d):
        h=H[i][i]
        assert h>0,(d,i,h)
        for j in range(i+1,d):
            for k in range(i+1,d):
                entry=h*H[j][k]-H[j][i]*H[i][k]
                assert entry%prev==0
                H[j][k]=entry//prev
        prev=h


def audit(t,n,certificate):
    assert t>=3 and n>=4
    assert list(map(len,certificate))==[1,4]+[10]*(t-2)+[7,2]
    y=[[Q(v) for v in row] for row in certificate]
    L=lcm(*(v.denominator for row in y for v in row))
    y=[[int(L*v) for v in row] for row in y]
    mu,nu=y[-1]
    assert y[0][0]+mu+nu<0
    assert y[0][0]>quadratic(y[1],(1,0,0))
    assert y[0][0]>quadratic(y[1],(0,1,1))
    H=n*n*(n-2)

    def pair(a,b,w,j):
        den=n-2*j
        r=w-j
        c=den-2*r
        upper=c*a+2*r*(den-r)*b
        lower=2*a-c*b
        assert upper%den==lower%den==0
        return upper//den,lower//den

    def loss(k,branch,v):
        if k==1:
            if branch=='ab':
                a,b,c=v
            elif branch=='a':
                a,b=v
                c=0
            else:
                a=b=0
                c=v[0]
            before=(a*H,b*H,c*H)
            rows=[(a+b)*H,a*H+(n-2)*b*(H//n),a*H+(n-4)*b*(H//n),
                  2*c*(H//n),2*c*(H//n),0]
        else:
            indices={'ab':(0,1,2,3,4),'bc':(3,4,5),
                     'a':(0,1,2),'b':(3,4),'c':(5,)}[branch]
            rows=[0]*6
            for idx,w in zip(indices,v):
                rows[idx]=H*w
            before=tuple(rows)
        if branch=='ab':
            rows[1],rows[3]=pair(rows[1],rows[3],1,0)
            rows[2],rows[4]=pair(rows[2],rows[4],2,0)
        if branch=='bc':
            rows[4],rows[5]=pair(rows[4],rows[5],2,1)
        return quadratic(y[k],before)-quadratic(y[k+1],rows)

    count=2
    for k in range(1,t):
        dims=(3,1,2,1) if k==1 else (5,3,3,2,1)
        for key,d in zip(('ab','bc','a','b','c'),dims):
            positive(d,lambda v:loss(k,key,v))
            count+=1

    # At exact output use the mean pair vector and the residual variance.
    z=y[t]
    positive(2,lambda v:(z[1]+n*mu)*v[0]**2+(2*z[3]+z[5])*v[0]*v[1]
                         +(4*z[4]+2*n*nu)*v[1]**2)
    assert z[6]+2*(n-2)**2*nu>0
    return count+2


def main(root):
    allrows=json.loads((root/'lower.json').read_bytes())
    total=0
    seen={}
    for entry in allrows:
        t,n=entry['t'],entry['n']
        assert t not in seen
        total+=audit(t,n,entry['y'])
        seen[t]=n
    print('PASS. General lower certificates',len(seen),'positive blocks',total)
    return seen


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main(Path(__file__).resolve().parent)
