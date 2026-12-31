"""614-bit tolerance lookup from finite interval certificates. Python 3.12 standard library."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import json,runpy,argparse

ROOT=Path(__file__).resolve().parent


def interval_rows():
    d=runpy.run_path(str(ROOT/'example/check.py'))['audit']()
    n=d['denominator']
    assert n==10**45
    return ([[0,n//2,n//2,n//2,n//2]]+
       [[r['q'],r['lo'],r['hi'],r['single_lo'],r['single_hi']] for r in d['rows']]+
       [[28,0,0,0,0]])


def tolerance(s):
    x=F(s[:-1])/100 if s.endswith('%') else F(s)
    if x<0 or x>1:
        raise ValueError('probability must be in [0,1]')
    return x


def find(rows,p,idx=1):
    target=p*10**45
    # Intervals with unequal endpoints are open on the left.
    first_possible=next(q for q,*r in rows if
        (r[idx-1]<target or r[idx-1]==r[idx]==target))
    sufficient=next(q for q,*r in rows if r[idx]<=target)
    return [first_possible,sufficient]


def poly(m,a):
    # Product in stages.md. Check absolute values and parity-orthogonality
    # for all moments needed by the layer-averaged squared vector.
    n=2*m
    middle=range(2*a+1,n-2*a,2)
    assert len(middle)==m-2*a
    vals=[]
    for i in range(n+1):
        v=F(1)
        for j in middle:
            v*=F(j-i,j)
        vals.append(v)
    assert vals[0]==1 and abs(vals[-1])==1
    assert all(abs(vals[i])<=1 for i in range(n+1) if i%2==1)
    assert all(vals[i]==0 for i in middle)
    weights=[(-1)**i*comb(n,i)*v*v for i,v in enumerate(vals)]
    for _ in range(4*a-1):
        assert sum(weights)==0
        weights=[v*i for i,v in enumerate(weights)]
    return 4*a-1


def audit():
    rows=interval_rows()
    points={'1/2':0,'1/3':10,'1/4':12,'1/10':18,'1%':25,'0.1%':27,'1e-7':27,'1e-8':28,'0':28}
    for k,q in points.items():
        assert find(rows,tolerance(k))==[q,q]
    assert find(rows,F(0),3)==[20,20]
    q,lo,hi,*_=rows[27]
    assert find(rows,F(2*lo+1,2*10**45))==[27,28]
    assert find(rows,F(lo,10**45))==[28,28]
    assert find(rows,F(hi,10**45))==[27,27]
    p=lambda z:F(z*(z*z-91),330)
    assert p(11)==1 and p(10)==-p(1)==F(3,11)
    assert all(abs(p(z))<=1 for z in range(-11,12))
    assert p(F(11,2))==-F(81,80)
    x=F(10,11)
    assert 4*x**3-3*x==F(370,1331)>p(10)
    def before(q,m,b,L):
        # q<=q_c iff cos(pi/(2q)) <= 1-(L+b)/(2m).
        # For these q all earlier T_j must be positive.
        x=F(2*m-L-b,2*m)
        a,c=1,x
        for j in range(q):
            if c<0:
                return False
            a,c=c,2*x*c-a
        return True
    assert [q for q in range(1,29) if before(q,307,1,3)]==list(range(1,14))
    assert [q for q in range(1,29) if before(q,307,1,1)]==list(range(1,20))
    trials=[poly(m,a) for m in range(3,27) for a in range(1,(m-1)//2+1)]
    assert F(10477,10000)<F(54132211,51663071)<F(54132212,51663070)<F(10479,10000)
    assert F(11458,10000)<F(73483178,64127492)<F(73483179,64127491)<F(11460,10000)
    return dict(lookups=points,split_after=13,counterexample_grid=23,
                moment_sets=len(trials),moments=sum(trials))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('requires assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('target',nargs='?',default='1/3',help='rational probability, decimal, or percentage')
    cli.add_argument('--check',action='store_true',help='run finite cross-checks')
    opts=cli.parse_args()
    if opts.check:
        print(json.dumps(audit()))
    else:
        rows=interval_rows()
        x=tolerance(opts.target)
        print("614 位，允许最坏错误概率",str(x))
        for label,idx in [('例外数量为 1 或 3',1),('仅允许 1 位例外',3)]:
            l,h=find(rows,x,idx)
            msg=f'最少 {l} 次' if l==h else f'现有证书只能确定在 {l} 到 {h} 次之间'
            print(label,msg)
