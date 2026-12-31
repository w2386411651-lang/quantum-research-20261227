"""Floating-point certificate discovery. Acceptance uses only certificates.py.
Run 'python generate.py 40 candidate.json'. No third-party packages.
"""
from math import pi, sin, sqrt, prod, fsum
from pathlib import Path
import sys, json

DEN = 10**12


def grid(t,n,weighted):
    # The j-th peak to the right of both prescribed roots.
    L = t+0.5*bool(weighted)
    return [max(2.001, n*sin(pi*j/(2*L))**2) for j in range(2,t+1)]


def half(a,b,positive):
    for _ in range(54):
        m=(a+b)/2
        if a==m or b==m:
            break
        if positive(m):
            a=m
        else:
            b=m
    return (a+b)/2


def discover(t,n,weighted):
    xs=grid(t,n,weighted)
    if not weighted:
        xs[-1]=float(n)
    def mass(x):
        return (x-1)*(x-2)/2*(sqrt(1-x/n) if weighted else 1.)*(1-x/(2*n) if weighted==2 else 1.)
    for step in range(18):
        # Barycentric interpolation of alternating values for q at the peaks.
        u=[1/(mass(x)*prod(abs((x-y)/n) for y in xs if x!=y)) for x in xs]
        rs=[1.,2.]+[half(a,b,lambda v:fsum(z/(v-x) for x,z in zip(xs,u))>0)
                     for a,b in zip(xs,xs[1:])]
        def pos(v):
            return fsum(1/(v-r) for r in rs)>(0.5/(n-v) if weighted else 0.)+(1/(2*n-v) if weighted==2 else 0.)
        ys=[half(a,b,pos) for a,b in zip(rs[1:],rs[2:])]
        ys.append(half(rs[-1],float(n),pos) if weighted else float(n))
        if max(abs(y-x) for x,y in zip(xs,ys))<2e-13*n:
            xs=ys
            break
        xs=ys
    size=max(abs(prod((1-x/r) for r in rs))*(sqrt(max(0,1-x/n)) if weighted else 1)
             *(1-x/(2*n) if weighted==2 else 1.) for x in xs)
    return size,[round(r*DEN) for r in rs[2:]],[round(x*DEN) for x in xs]


def find(t,weighted):
    # Only a starting guess. Neither this number nor float sizes are
    # trusted by the separate integer verifier.
    n=max(3,int(.6731819491*(t+.5*bool(weighted)+.2929*(weighted==2))**2+.25577455))
    for _ in range(30):
        size,roots,xs=discover(t,n,weighted)
        if size>1+1e-11:
            n-=1
            continue
        size2,_,ds=discover(t,n+1,weighted)
        if size2<=1+1e-11:
            n+=1
            continue
        return dict(n=n,roots=roots,peaks=xs,next_nodes=ds)
    raise ValueError((t,weighted))


def main(limit,path):
    rows=[]
    for t in range(2,limit+1):
        D=find(t,False)
        W=find(t-1,True) if t>=3 else None
        R=find(t-1,2) if t>=3 else None
        rows.append(dict(t=t,D=D,W=W,R=R))
        if t<10 or t%10==0:
            print(t, D['n'],W and W['n'],flush=True)
    path.write_text(json.dumps(dict(den=DEN,rows=rows),separators=(',',':'))+'\n','ascii')


if __name__=='__main__':
    main(int(sys.argv[1]),Path(sys.argv[2]))
