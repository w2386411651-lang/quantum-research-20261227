"""Test VI's sufficient inequalities for one fixed error rule, offline."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from collections import Counter
import runpy
import sys
import hashlib

ROOT=Path(__file__).resolve().parent
BASE=ROOT/'VI'
FIRST,START,LAST=129,100000,100000000
B=runpy.run_path(str(BASE/'bounds.py'))
P=B['P']
A,G,D=P['A'],P['B'],P['DIV']
OUT=['fit','fail','separated','only_free_known','only_safe_known','unresolved']


def margins():
    # For t >= START the true phase before reduction mod 1 is within 1e-10
    # of both rounded phases. This includes the correction in M_t.
    assert P['endpoint'](START)[0]>=6*10**9
    assert F(A,D)>F('.67') and 0<G<D
    assert F(17,100*START**2)+F(LAST**2+1,10**32)+F(LAST**2+1,D)<F('1e-10')
    # For the larger-t branch in IV the absolute correction is below .17/t^2.
    assert F(P['G']+1,D)+F(150000,10**12)<F('.17')
    u=F(1,77000)
    q=F(1,6*10**9)
    assert u*u>q
    k0,k1=F(P['K'],D),F(P['K']+1,D)
    x=k0-F('.260128')-F('1e-10')
    y=k1-F('.260168')+F('1e-10')
    assert B['C_LOW']*(1-8*q)*(x-35*q)/(1+70*q+F('1.42')*u)>F(1,4)
    assert B['C_HIGH']*(1+20*q)*(y+33*q)<F(1,4)
    assert 2**112>10**32 and 10**100%10**32==0


def scan(direct):
    # Count the two coarsely decided classes. Re-evaluate all others.
    m=10**32 if direct else 2**112
    a,b=[c*m//D+int(direct) for c in (A,G)]
    lo=m*260128//10**6
    hi=(m*260168+10**6-1)//10**6
    edge=m//10**9
    bad=[]
    fail=fit=0
    v=(a*START**2+b)%m
    dv=a*(2*START+1)%m
    jump=2*a%m
    mask=m-1
    for t in range(START,LAST+1):
        if direct:
            v=(a*t*t+b)%m
        if edge<v<lo:
            fail+=1
        elif hi<v<m-edge:
            fit+=1
        else:
            bad.append(t)
        if not direct:
            v=(v+dv)&mask
            dv=(dv+jump)&mask
    assert fit+fail+len(bad)==LAST-START+1
    return Counter(fit=fit,fail=fail),bad


def classify(flags):
    ordinary_ok,ordinary_fails,safe_ok,safe_fails=flags
    assert not (ordinary_ok and ordinary_fails or safe_ok and safe_fails)
    assert not safe_ok or ordinary_ok
    assert not ordinary_fails or safe_fails
    if safe_ok: return 'fit'
    if ordinary_fails: return 'fail'
    if ordinary_ok and safe_fails: return 'separated'
    if ordinary_ok: return 'only_free_known'
    if safe_fails: return 'only_safe_known'
    return 'unresolved'


def rational(t):
    n,tag,x,y,L,U,L0,U0=B['estimate'](t)
    cap=F(1,16*n*n)
    return classify((U<=cap,L>cap,U0<=cap,L0>cap))


def integer(t):
    # Separate comparison using no Fraction arithmetic for the endpoints.
    # Amplitudes are nonnegative so comparing n*r with 1/4 suffices.
    lo,hi,d=P['bracket'](t)
    n=lo//d
    assert n==(hi-1)//d
    x=max(0,(P['K']*(d//D)-hi+n*d)*n-35*d)
    y=max(0,((P['K']+1)*(d//D)-lo+n*d)*n+33*d)
    scale=10**55
    m=isqrt(scale**2//n)
    rot=n>=10**10 and (P['K']*(d//D)-hi+n*d)*scale>=1000*(m+1)*d
    common=10**15*d*n
    up=4*435205643462754*(n+20)*y
    low=4*435205643462752*(n-8)*x
    unrot=up<=common*n or P['endpoint'](t)[1]=='equal'
    ordinary=unrot or (rot and up*(5*scale-m)<=common*n*5*scale)
    reject=low*100*scale>common*((n+70)*100*scale+142*n*(m+1))
    return classify((ordinary,reject,unrot,low>common*(n+70)))


def main(direct):
    margins()
    hits,edge=scan(direct)
    print('Coarse',hits,'recheck',len(edge),'plus',START-FIRST,'earlier budgets',flush=True)
    test=integer if direct else rational
    unusual={k:[] for k in OUT[2:]}
    h=hashlib.sha256()
    for group in (range(FIRST,START),edge):
        for t in group:
            label=test(t)
            hits[label]+=1
            if label in unusual:
                unusual[label].append(t)
            h.update(f'{t} {label}\n'.encode('ascii'))
    print('direct' if direct else 'recurrence',h.hexdigest(),flush=True)
    print('Counts',hits,'total',sum(hits.values()))
    assert sum(hits.values())==LAST-FIRST+1
    for k,v in unusual.items():
        print(k,v[:100])
    for t in unusual['separated']:
        n,_,x,y,L,U,L0,U0=B['estimate'](t)
        cap=F(1,16*n*n)
        assert U<cap<L0
        print('SEPARATION',t,n,B['sci'](U,True),B['sci'](cap),B['sci'](cap,True),B['sci'](L0))
    assert hits==Counter(fit=73991460,fail=26008399,only_safe_known=13)
    assert unusual['only_safe_known']==[468,610,3976,10221,57608,84270,430508,521004,1234598,8121791,8250184,30034765,79099463]
    assert h.hexdigest()=='ae6eac8e98bb0a1a01d077b13a8a2282251ee2cdffd765cdcf1b034e9e82852b'
    assert len(edge)==3907
    return hits,unusual,h.hexdigest()


if __name__=='__main__':
    if not __debug__ or sys.argv[1:] not in ([],['--direct']):
        raise SystemExit('Run with assertions enabled and optional --direct.')
    main('--direct' in sys.argv)
