"""Finite checks for the analytic formulas and the threshold lookup."""
from pathlib import Path
from math import prod,comb
from fractions import Fraction as F
import runpy,json
base=Path(__file__).resolve().parent
impl=runpy.run_path(str(base/'query.py'))
angle,ideal,bounds,solve,adv=[impl[s] for s in ('first_angle','ideal_grid','analytic_bounds','solve','bound_fraction')]

def angle_case(m,r):
    q=angle(m,r)
    poly=[F(1),F(m-r,m)]
    while len(poly)<=q:
        poly.append(2*poly[1]*poly[-1]-poly[-2])
    assert poly[-1]<=0<min(poly[:-1])
    lam=poly[q-2]/(poly[q-2]-poly[q])
    assert 0<lam<=1 and lam*poly[q]+(1-lam)*poly[q-2]==0

def finite():
    n=0
    for m in range(3,105):
        for a in range(1,(m+1)//2):
            x,y=adv(m,a)
            assert x==1+2*sum(comb(2*m,w) for w in range(1,2*a,2)) and y==2**(2*m)-2
            assert 2*x<y
            angle_case(m,2*a-1)
            lo,hi=bounds(m,a)
            assert 2*a<=lo<=hi<m
            assert (hi==2*a)==(m<=3*a)
            n+=1
    return n

def exact_test():
    for a in range(1,301):
        m=8*a
        A=F(prod(m*m-r*r for r in range(m-2*a+1,m,2)),
            prod(r*r for r in range(m-2*a+1,m,2)))
        # Recurrence at x=4/3, clearing denominators by 3^j.
        x,y=1,4
        for _ in range(2*a):
            x,y=y,8*y-9*x
        assert A*y>3**(2*a+1)
    return a

def sample():
    data=json.loads((base/'compare'/'thresholds.json').read_bytes())
    count=excess=monotone=0
    for m,table in data.items():
        m=int(m)
        assert len(table)==(m-1)//2 and table==sorted(table)
        monotone+=1
        for a,q in enumerate(table,1):
            lo,hi=bounds(m,a)
            assert lo<=q<=hi
            if a==1:assert lo==hi==q==angle(m,1)
            if m<=8*a:assert q<=4*a+1
            if q>2*a:excess+=1
            count+=1
    assert count==1788 and excess==1189
    return count,monotone

def critical():
    for m in (3,4,5,9,60,120,180,298,360,420,600):
        for a in {1,m//3,(m-1)//2}:
            q=ideal(m,a)
            assert 2*a<=q<=m
            if m<=3*a:assert q==2*a
            if m<=60:assert q==(ideal(m,a,25)+24)//25
    t=ideal(298,50,100)
    assert t==13294
    for m,a,q in [(350,65,166),(160,18,59),(153,8,38),(517,10,77),(125,12,42),(514,85,228)]:
        b=solve(m,a,True)
        assert b['plateau_first_budget']==q and b['evidence']=='verified new certificate'
    assert solve(298,50)['plateau_first_budget']==134
    assert solve(12,5)['plateau_first_budget']==10
    assert solve(1000,100)['plateau_first_budget_bounds'][0]>=201
    return t

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    print(json.dumps(dict(angle_and_probability=finite(),m8a=exact_test(),
                          lookup=sample(),tau_596_ceil_times_100=critical(),
                          new_certificates=6),sort_keys=True))
