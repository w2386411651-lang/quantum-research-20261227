"""Optional floating point search. Use verify.py to check supplied evidence without SciPy."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'

import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
from scipy.special import logsumexp
from math import sqrt
def init(d,k,g):
    i=np.arange(d+1.)
    alpha=2*k-.55
    t=eigvalsh_tridiagonal(2*i+alpha+1, np.sqrt(i[1:]*(i[1:]+alpha)))/(2*g)+k/2.
    return t

def dual(x,g,k):
    b=np.arange(1,k+1.)
    gaps=abs(x[:,None]-x[None,:])
    np.fill_diagonal(gaps,x)
    logl=g*x-(np.log(x[:,None]-b)-np.log(b)).sum(1)+np.log(x).sum()-np.log(gaps).sum(1)
    m=logsumexp(logl)
    return -m,np.exp(logl-m)

def roots(x,w):
    lo=x[:-1]
    hi=x[1:]
    a=x*w
    with np.errstate(divide='ignore'):
        for _ in range(48):
            t=(lo+hi)/2
            s=(a/(x-t[:,None])).sum(1)
            flag=s<0
            lo,hi=np.where(flag,t,lo),np.where(flag,hi,t)
    return (lo+hi)/2

def maxpts(r,k,g,h):
    z=np.r_[np.arange(1.,k+1.),r]
    l=z[k-1:]
    u=np.r_[r,z[-1]+len(z)/g+1.]
    lo,hi=l,u
    with np.errstate(divide='ignore'):
        for _ in range(49):
            mid=(lo+hi)*.5
            flag=(1/(mid[:,None]-z)).sum(1)>g
            lo,hi=np.where(flag,mid,lo),np.where(flag,hi,mid)
    t=(lo+hi)/2
    if h<=k+1:return t
    x=np.stack([np.floor(t),np.ceil(t),t])
    with np.errstate(divide='ignore'):
        vals=np.log(abs(x[:,:,None]-z)).sum(2)-g*x
    vals[(x<=l)|(x>=u)]=-np.inf
    vals[2,t<h-1]=-np.inf
    assert np.isfinite(vals.max(0)).all()
    return x[vals.argmax(0),np.arange(len(t))]

def solve(d,k,g,h,x0=None,verbose=False):
    if x0 is None:x0=init(d,k,g)
    x=x0
    for j in range(50):
        v,w=dual(x,g,k)
        r=roots(x,w)
        p=maxpts(r,k,g,h)
        if verbose: print(j,round(v,9),x[:5],r[:5],p[:5])
        if np.max(abs(x-p)/p)<1e-11:return v,x,r,w
        x=p
    raise ValueError('no converge')

def thresh(d,k,h,verbose=False):
    g0=(.30*k+.05)/(d+k)
    x0=None
    for i in range(24):
        v,x,r,w=solve(d,k,g0,h,x0)
        if verbose:print(i,g0,v,x[:4],r[:4],w[:4])
        if abs(v)<1e-10:return g0,x,r,w
        g1=g0+v/(w@x)
        g1=max(g1,g0*.3)
        x0=x*g0/g1 if h<=k+1 and x[0]*g0/g1>k else None
        g0=g1
    raise ValueError('no thresh')
def make_cert():
    import json
    from pathlib import Path
    out=Path("candidate.json")
    data={}
    def toint(t):
        return [int(round(float(v)*10**10)) for v in t]
    for d,h in [(362,1),(361,6),(361,7),(360,15),(360,16),(359,10**11)]:
        upper=h in (1,7,16)
        g=.00204545 if upper else .00204551
        v,x,r,w=solve(d,2,g,h)
        print(d,h,"primal" if upper else "dual",v,x[:4])
        key=('U' if upper else 'L')+str(d)
        data[key]={'nodes':toint(x)}
        if upper:data[key]['roots']=toint(r)
    with out.open('x', encoding='ascii') as f:
        json.dump(data,f,indent=1)
        f.write('\n')

if __name__=='__main__':
    make_cert()
