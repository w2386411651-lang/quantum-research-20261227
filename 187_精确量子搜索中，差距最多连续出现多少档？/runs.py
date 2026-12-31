"""Integer and rational checks for runs of endpoint costs in draft V."""
from fractions import Fraction as F
from pathlib import Path
import runpy

ROOT=Path(__file__).resolve().parent
E=runpy.run_path(str(ROOT/'prior'/'effective.py'))
DIV=E['DIV']
A,B,K=[E[x] for x in ('A','B','K')]
endpoint=E['endpoint']


def geometry():
    assert DIV==10**100
    assert endpoint(129)[0]==11202
    assert F(35,11202)<F('.0032') and F(17,100*129**2)<F('.00002')
    assert F(K+1,DIV)+F('.00322')<F('.838')
    assert 1-F(K,DIV)+F('.00322')<F('.169')
    assert 2*F('.169')<F('.346')<2*F(A,DIV)-1<2*F(A+1,DIV)-1<F('.5')
    D=10**12
    a=A*D//DIV
    assert a==673181949097
    def gap(m):
        points=sorted((a*j*j+10**8*m*j)%D for j in range(-21,22))
        return max(y-x for x,y in zip(points,points[1:]+[D]))
    largest,m=max((gap(m),m) for m in range(4995))
    assert (largest,m)==(157689484416,4994)
    assert F(largest,D)+2*(F(21,20000)+F(441,D))<F('.160')
    print('PASS. Maximum grid gap',largest,'/ 10^12 at m =',m)
    # At slope 1/2, outward rational bounds on all distinct residues.
    xs=[]
    for j in range(22):
        lo=(A*j*j+DIV*j//2)%DIV
        hi=lo+j*j
        assert hi<DIV
        xs.append((F(lo,DIV),F(hi,DIV),j))
    xs.sort()
    gaps=[]
    for (l,h,i),(m,b,j) in zip(xs,xs[1:]+[(F(1),F(1),0)]):
        assert h<m
        if i==4:
            assert j==12 and F('.16728')<m-h<=b-l<F('.16730')
        else:
            gaps.append(b-l)
    assert max(gaps)<F('.1341')
    assert F('.162')-42*F('.0006')>F('.1341')
    residues={j:(l,h) for l,h,j in xs}
    a4,b4=residues[4]
    a12,b12=residues[12]
    assert F('.7709')<a4<b4<F('.7710') and F('.9382')<a12<b12<F('.9383')
    assert F('.16730')/2+21*F('.0006')<F('.162')
    assert F('.16728')/2>12*F('.0006')
    assert 2*F('.0006')<F('.346')
    assert a12-b4<=128*F(A,DIV)-86<128*F(A+1,DIV)-86<=b12-a4
    Hlo=F(K+128*A,DIV)-87
    Hhi=Hlo+F(129,DIV)
    assert F('.0018786')<Hlo<Hhi<F('.0018787') and Hhi/16<F('.000118')
    for j,(l,h) in residues.items():
        if j not in (4,12):
            assert h<b4-F('.00546') or l>b12+F('.00546')
    assert 21*F('.000118')<F('.00546')
    print('PASS. Unique large gap between indices 4 and 12.')
    # The next test checks the final arithmetic of the rectangle estimate.
    err=F(4,10**24)+F(1,4*10**52)+38*F(5,10**23)
    assert err<F(2,10**21)
    assert 1+F(2,1)*57/F('3.14')<38
    for low,high,decimal in [
        (Hlo**2/16,Hhi**2/16,'0.00000022057362329837510'),
        ((1-F(K+1,DIV))**2,(1-F(K,DIV))**2,'0.02736075716497769288')]:
        tol=4*err+F(2,4*10**52)
        assert 0<low-tol<=high+tol
        assert max(abs(low-F(decimal)),abs(high-F(decimal)))+tol<F(12,10**21)
        print('PASS. Limiting density within 1.2e-20 of',decimal)


def extra(t):
    n,tag=endpoint(t)
    assert tag in ('extra','equal'),(n,t,tag)
    return tag=='extra'


def prefix():
    length=0
    previous=None
    best=[0,0]
    starts=[None,None]
    for t in range(2,1461932):
        flag=extra(t)
        length=length+1 if previous==flag else 1
        if length>best[flag]:
            best[flag]=length
            starts[flag]=t-length+1
        previous=flag
    assert best==[2,43] and starts==[134,1461888]
    assert extra(133) and extra(136) and not extra(1461887) and not extra(1461931)
    print('PASS. First longest runs start at',starts,flush=True)


def scan(stop=10**8):
    # Cheap necessary condition on the phase of any center >=150.
    # Round 2*alpha downward to a multiple of 2^-90, losing <2 grid units.
    scale=1<<90
    step=2*A*scale//DIV
    assert 2*(A+1)*scale<(step+2)*DIV and 2*stop*10**6<scale
    mask=scale-1
    center=scale//2
    pad=scale*601//10**6+1
    low,high=center-pad,center+pad
    v=(150*step)&mask
    starts=[]
    candidates=0
    for t in range(150,stop-20):
        if low<=v<=high:
            candidates+=1
            # Discard quickly if just one of the four extreme offsets fails.
            if (extra(t-12) and extra(t+12) and extra(t-4) and extra(t+4)
                    and all(extra(w) for w in range(t-21,t+22))):
                starts.append(t-21)
        v=(v+step)&mask
    assert v==((stop-20)*step)&mask
    print('Candidate centers',candidates,'runs',len(starts),starts,flush=True)
    return starts


def independent():
    # Direct evaluation at every t. Use the validated 10^-32 guard in IV.
    m=10**32
    a,b,k=[x*m//DIV+1 for x in (A,B,K)]
    guard=m//10**10
    lower,upper,stop=k-guard,k+guard,m-guard
    length=0
    previous=None
    hits=[]
    pairs=total=0
    for t in range(2,100000001):
        if t<10**6:
            flag=extra(t)
        else:
            v=(a*t*t+b)%m
            flag=guard<v<lower
            assert flag or upper<v<stop
        total+=flag
        length=length+1 if previous==flag else 1
        previous=flag
        if length>=2:
            if not flag:
                assert length==2
                pairs+=1
            elif length>=43:
                assert length==43
                hits.append(t-42)
    print('Total extras',total,'double zeros',pairs,'starts',hits)
    assert total==83460874 and hits==[1461888,1472325,5683552,14540881,15634566,15686751,16235333,19492035,20124113,26686223,28877072,29401301,34876684,41071120,42102183,42713387,48709520,56722552,58503979,64747121,72954977,77930484,83759625,84349955,92068372,93367318,94943484]
    assert pairs==2733386
    return hits


def table(starts):
    """Generate the printed run list. Bound the rounding of the plot coordinates."""
    rows=['first_t,last_t,first_N,last_N,center_t,X,Y']
    H=K+128*A-87*DIV
    def fixed(z):
        n=round(z*10**9)
        return ('-' if n<0 else '')+str(abs(n)//10**9)+'.'+str(abs(n)%10**9).zfill(9)
    for t in starts:
        m=t+21
        assert all(extra(t+j) for j in range(43))
        assert not extra(t-1) and not extra(t+43)
        u=(A*m*m+B)%DIV
        v=(2*A*m)%DIV
        assert u+m*m+1<DIV and v+2*m<DIV
        x=16*(v-DIV//2)
        y=u+144*A-97*DIV
        xs=[F(i,d) for i in (x,x+32*m) for d in (H,H+129)]
        ys=[F(i,d) for i in (y,y+m*m+145) for d in (H,H+129)]
        assert F(3,4)*max(map(abs,xs))<min(ys)<=max(ys)<1-max(map(abs,xs))/4
        assert len(set(map(fixed,xs)))==len(set(map(fixed,ys)))==1
        rows.append(','.join(map(str,[t,t+42,endpoint(t)[0],endpoint(t+42)[0],
                                     m,fixed(xs[0]),fixed(ys[0])])))
    return '\n'.join(rows)+'\n'


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    geometry()
    prefix()
    starts=scan()
    assert starts==independent()
    assert (ROOT/'runs.csv').read_text('ascii')==table(starts)
    print('PASS. Both methods give all 27 starts in the same order.')
