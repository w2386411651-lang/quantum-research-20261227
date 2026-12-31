"""Exact three-query search for the promise w in {0,1,2} on five addresses.
All vectors use a known nonorthogonal label basis. Address entries are
scaled by sqrt(5). The only input-dependent operation is a phase call.
"""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import combinations
import json,sys

G=((800,0,0,0,0),
   (0,13600,-9000,1800,-103),
   (0,-9000,8208,-1934,120),
   (0,1800,-1934,486,-31),
   (0,-103,120,-31,2))


def dot(a,b):
    return sum(u*g*v for u,row in zip(a,G) for g,v in zip(row,b) if u and v)/Q(800)


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def factor(a,h):
    return tuple(x*h for x in a)


def diff(a,b):
    return add(a,factor(b,-1))


def combine(values,coeff):
    return tuple(sum(a*x for a,x in zip(row,coeff)) for row in zip(*values))


def positive():
    H=[[Q(v) for v in row] for row in G]
    for i in range(5):
        assert H[i][i]>0
        for k in range(i+1,5):
            scale=H[k][i]/H[i][i]
            for j in range(i,5):
                H[k][j]-=scale*H[i][j]


def target(z):
    x=Q(5,2)*(1-z)
    l=x/5
    g=(1-x)*(1-x/2)
    a=(0,1,x,x*x,x**3)
    b=(0,0,0,0,2*x*g)
    f=((1-l)*g,0,0,0,0)
    d=diff(a,b)
    return add(add(f,b),factor(d,l)),factor(d,Q(-1,2))


def leading(values,m):
    return combine(values[:m+1],[Q((-1)**(m-j)*comb(m,j),factorial(m)) for j in range(m+1)])


def synthesize():
    positive()
    # Degree at most 6. Seven equalities certify the polynomial identity.
    for z in range(7):
        A,B=target(z)
        assert dot(A,A)+(1-z*z)*dot(B,B)==1
    gates=[]
    bank=[target(z) for z in range(4)]
    for m in [3,2,1]:
        AA,BB=zip(*bank)
        p=leading(AA,m)
        q=leading(BB,m-1)
        h=dot(p,p)
        assert h==dot(q,q)>0
        gates.append((p,q))
        for z,(A,B) in enumerate(bank):
            a=dot(p,A)/h
            b=dot(q,B)/h
            bank[z]=(add(A,factor(p,(z-1)*a+(1-z*z)*b)),
                     add(B,factor(q,a-(z+1)*b)))
    initial=bank[0][0]
    assert all(A==initial and not any(B) for A,B in bank)
    assert dot(initial,initial)==1
    return initial,list(reversed(gates))


def call(rows,p,q,X):
    # Address-uniform component along p, zero-sum component along q.
    mean=combine(rows,[Q(1,5)]*5)
    h=dot(p,p)
    active=[(dot(mean,p)+dot(diff(a,mean),q))/h for a in rows]
    # The sole oracle operation in the step.
    delta=[-2*x if i in X else Q(0) for i,x in enumerate(active)]
    center=sum(delta,Q(0))/5
    return [add(add(a,factor(p,center)),factor(q,d-center)) for a,d in zip(rows,delta)]


def run():
    initial,gates=synthesize()
    total=0
    for w in (0,1,2):
        for X in combinations(range(5),w):
            rows=[initial]*5
            for p,q in gates:
                rows=call(rows,p,q,X)
                assert sum(dot(a,a) for a in rows)==5
            for i,a in enumerate(rows):
                if w==0:
                    assert a==(1,0,0,0,0)
                elif i in X:
                    assert a==(0,1,w,w*w,w**3)
                    assert dot(a,a)/5==Q(1,w)
                else:
                    assert not any(a)
            total+=1
    if '--gates' in sys.argv:
        print(json.dumps(dict(initial=initial,gates=gates),default=str,indent=2))
    print('PASS. Exact phase calls',len(gates),'per input. All',total,'promised lists.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    run()
