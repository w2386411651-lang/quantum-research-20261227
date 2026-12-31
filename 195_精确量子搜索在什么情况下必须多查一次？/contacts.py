"""Integer checks for address-state constructions and restricted obstructions.

All interval endpoints are integer multiples of 1/P. Input polynomial
parameters are exact rationals. No floating-point operation or optimizer.
"""
from math import isqrt, prod
from pathlib import Path
import json,sys

P=1<<192


def ceil(a,b):
    return -((-a)//b)


class I:
    __slots__=('lo','hi')

    def __init__(self,a,b=None):
        self.lo=a
        self.hi=a if b is None else b
        assert self.lo<=self.hi

    def __add__(x,y):
        if type(y)==int:
            return I(x.lo+P*y,x.hi+P*y)
        return I(x.lo+y.lo,x.hi+y.hi)

    __radd__=__add__

    def __neg__(x):
        return I(-x.hi,-x.lo)

    def __sub__(x,y):
        return x+(-y)

    def __rsub__(x,y):
        return -x+y

    def __mul__(x,y):
        if type(y)==int:
            a,b=x.lo*y,x.hi*y
            return I(min(a,b),max(a,b))
        a,b=x.lo,x.hi
        c,d=y.lo,y.hi
        z=a*c,a*d,b*c,b*d
        return I(min(z)//P,ceil(max(z),P))

    __rmul__=__mul__

    def __truediv__(x,y):
        if type(y)==int and y>0:
            return I(x.lo//y,ceil(x.hi,y))
        if type(y)==int:
            y=I(y*P)
        assert y.lo*y.hi>0
        return x*I(P**2//y.hi,ceil(P**2,y.lo))

    def __rtruediv__(x,y):
        return I(y*P)/x

    def sq(x):
        return x*x

    def sqrt(x):
        assert x.lo>=0
        return I(isqrt(x.lo*P),isqrt(x.hi*P)+1)


def exact(u,v=1):
    return I(u*P//v,ceil(u*P,v))


def lagrange(nodes,i):
    a=nodes[i]
    d=prod(b-a for b in nodes if a!=b)
    return exact(prod(nodes)//a,d)


def sums(nodes,i,alpha,beta,B,Z):
    # Enclose sum 1/(x_i-x_j), and the two regular parts of the
    # barycentric expressions at x_i by adding floor values and units.
    a=nodes[i]
    L=S=T=0
    for b,f,h in zip(nodes,alpha,beta):
        if b==a:
            continue
        L+=P*Z//(a-b)
        S+=P*b*f//((b-a)*B)
        T+=P*b*h//((b-a)*B)
    m=len(nodes)-1
    return I(L,L+m),I(S,S+m),I(T,T+m)


def shape(record,t,Z):
    n=record['n']
    nodes=record['nodes']
    assert type(n)==int and n>=4
    assert len(nodes)==t-1 and all(type(z)==int for z in nodes)
    assert 2*Z<nodes[0] and nodes[-2]<n*Z<nodes[-1]
    assert all(a<b for a,b in zip(nodes,nodes[1:]))
    return n,nodes


def upper(record,t,B,Z):
    n,nodes=shape(record,t,Z)
    alpha,beta=record['alpha'],record['beta']
    assert len(alpha)==len(beta)==len(nodes)
    assert all(type(z)==int for z in alpha+beta+[record['r']])
    assert sum(alpha)==B and sum(beta)==0
    r=exact(record['r'],B)
    assert 0<r.lo<=r.hi<P
    terms=[]
    penalty=exact(0)
    for i,num in enumerate(nodes):
        a,b=exact(alpha[i],B),exact(beta[i],B)
        x=exact(num,Z)
        c=1-x/n
        g=(x-1)*(x-2)/2
        L2=lagrange(nodes,i).sq()
        L,S,T=sums(nodes,i,alpha,beta,B,Z)
        q=a.sq()+c*b.sq()
        A=x*(r*L2-g.sq()*q)
        H=-A/x-2*x*r*L2*L-x*g.sq()*(2*(1/(x-1)+1/(x-2))*q-b.sq()/n)
        H=H+2*g.sq()*(a*S+c*b*T)
        assert A.lo>0,(t,'double pole',i)
        penalty=penalty+H.sq()/(4*A)
        terms.append((x,A,H))

    def remaining(v):
        H=exact(prod(z-v*Z for z in nodes),prod(nodes))
        h=sum(exact(Z,v*Z-z) for z in nodes)
        a=r/(v*H.sq())
        val=a+(1-r)/v
        deriv=a*(-exact(1,v)-2*h)-(1-r)/(v*v)
        for x,A,C in terms:
            y=1/(v-x)
            val=val-y*(y*A+C)
            deriv=deriv+y.sq()*(2*y*A+C)
        return val,deriv

    c,b=remaining(1)
    a=remaining(2)[0]-c-b
    assert a.lo>0,(t,'quadratic')
    # Large poles are far from the interval x<=64. For x>=64
    # the growing quadratic dominates even the separate square bounds.
    local=exact(0)
    for x,A,H in terms:
        if x.lo>128*P:
            local=local+I(max(abs(H.lo),abs(H.hi)))/(x-64)
        else:
            local=local+H.sq()/(4*A)
    assert (2*a*63+b).lo>0
    left=c-b.sq()/(4*a)-local-(1-r)
    right=c+b*63+a*63*63-penalty-(1-r)
    lower=I(min(left.lo,right.lo))
    assert lower.lo>0,(t,'global minimum',lower.lo*1000//P)
    return lower.lo

def restrict(record,t,Z):
    n,nodes=shape(record,t,Z)
    assert type(record['u'])==int and record['u']>0
    u=exact(record['u'],Z)
    w=y=d=exact(0)
    for i,z in enumerate(nodes):
        x=exact(z,Z)
        g=(x-1)*(x-2)/2
        c=lagrange(nodes,i)/g
        if i+1<len(nodes):
            a=(c.sq()/(1+u/(n-x))).sqrt()
            d=d+a/(n-x)
        else:
            # Enforce the single negative direction constraint exactly.
            a=(x-n)*d
        assert a.lo>0
        w=w+c.sq()/a
        y=y+a
    margin=1-w*y
    assert margin.lo>0,(t,'obstruction',margin.lo*10**10//P)
    return margin.lo


def main(path,report=True):
    data=json.loads(Path(path).read_bytes())
    Z,B=data['Z'],data['B']
    assert type(Z)==type(B)==int and min(Z,B)>0
    rows=data['rows']
    table={}
    us=[]
    ls=[]
    for t,item in enumerate(rows,3):
        assert item['t']==t
        us.append(upper(item['upper'],t,B,Z))
        table[t]=item['upper']['n']
        if 'restrict' in item:
            assert item['restrict']['n']==table[t]+1
            ls.append(restrict(item['restrict'],t,Z))
        if report and t%32==0:
            print('Checked through budget',t,flush=True)
    if report:
        print('PASS. Positive witnesses',len(us),'restricted obstructions',len(ls))
        print('Minimum margins in units of 1e-9',min(us)*10**9//P,min(ls)*10**9//P)
    return table


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('contacts.json'))
