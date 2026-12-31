from grid144 import I,F,S,fmt,box,radius,raw
from panels96 import periods
B=[[I(t) for t in line.split()] for line in [
 '-.7668636567 .6333981889 -.3212245376 .2887263486',
 '1.6486876038 -1.6464396554 -.0011239742 .0237788025',
 '.8208511943 -1.4823688824 .3307588441 .8189027897',
 '2.5377136640 -1.1659657625 -.6858739507 .0983544175']]
def mv(mat,v):
    return [sum(a*b for a,b in zip(row,v)) for row in mat]
def mm(A,B):
    return [list(row) for row in zip(*(mv(A,v) for v in zip(*B)))]
def norm(A):
    return max(sum(x.mag() for x in row) for row in A)
def defect(M):
    return [[int(i==j)-a for j,a in enumerate(row)] for i,row in enumerate(M)]

CENTER=list(map(I,'1.218803713900949502100302992245702852711044359963 1.458483229121446949284369384868609391058049949997 1.071386673720118912837499065789002238244619145270 1.532065080222289526749903639291152512952915868929'.split()))


from grid144 import C
from panels96 import nodes,TAIL
CENTER2=list(map(I,'1.2188037139009495021003029922457028527110445952116381910688642536554623666683896477283760118409370808323690989 1.4584832291214469492843693848686093910580496024252173043798742065103037788193956443272548629505557441627184187 1.0713866737201189128374990657890022382446188891369667372706254686915184534008502522646466751800924611347078641 1.5320650802222895267499036392911525129529155497029009907885148112780835965266267762393234701667868855908832995'.split()))

def mul(a,b):
    return (a[0]*b[0],a[0]*b[1]+a[1]*b[0],a[0]*b[2]+a[1]*b[1]+a[2]*b[0])


def rootquotient(A,P):
    # Value of (A/sqrt(P))'' / 2 from local coefficients of A and P.
    r=P[0].inv()
    v=P[1]*r
    return (A[2]-A[1]*v*I('.5')+
            A[0]*(I('.375')*v*v-I('.5')*P[2]*r))*P[0].sqrt().inv()


def remainder(v,u):
    h,a,c,d=v
    z=tuple(C(x,y) for x,y in zip(c,d))
    e=mul((u,I(1),I(0)),mul(h,h))
    ez=mul(e,z)
    reals=[I(0),I(0)]
    comp=C(0)
    for s,w in nodes():
        y=s*s
        for k in [0,1]:
            x=y*(k+1)
            J=(x-c[0],-c[1],-c[2])
            R=tuple(x1+x2 for x1,x2 in zip(mul(J,J),mul(d,d)))
            P=mul(R,(1-e[0]*x,-e[1]*x,-e[2]*x))
            A=mul(h,(x-a[0],-a[1],-a[2]))
            reals[k]+=rootquotient(A,P)*(2*w*I(k+1).sqrt())
        H=1+y
        L=H*H
        r=4*y
        W=tuple(L*t.conj()-r*t for t in z)
        K=(L-r*ez[0],-r*ez[1],-r*ez[2])
        A=mul(h,tuple(r*b-L*g for b,g in zip(z,a)))
        comp+=rootquotient(A,mul(W,K))*(4*w/H)
    vals=[a+10**6*TAIL for a in reals+[comp.x,comp.y]]
    res=mv(B,vals)
    return res


def solve(R,rhs):
    assert norm(R)<S//10**7 and max(x.mag() for x in rhs)<2*S
    v=[box(-3,3)]*4
    for _ in range(17):
        v=[x+y for x,y in zip(rhs,mv(R,v))]
    return v


def enclosures():
    assert norm(B)<5*S
    assert max((x-y).mag() for x,y in zip(CENTER2,CENTER))<S//10**35
    f,_,_=periods(CENTER2,derivatives=False)
    residual=max(x.mag() for x in mv(B,f))
    assert residual*10**107<S
    print('PASS. Refined preconditioned residual below 1e-107.',flush=True)
    v=[x+radius(F(1,10**106)) for x in CENTER2]
    h,a,c,d=v
    _,J,ep=periods(v)
    R=defect(mm(B,J))
    p=solve(R,[-x*h*h for x in mv(B,ep)])
    assert max(x.mag() for x in p)<2*S
    alpha=1/(h*h)
    beta=-2*p[0]/(h*h*h)
    kappa=2*a/(c*c+d*d)
    for label,j in [('alpha',alpha),('beta',beta),('kappa',kappa),('h',h)]:
        print(label,j,flush=True)
    trial=[(x,y,I(0)) for x,y in zip(v,p)]
    c2=solve(R,[-x for x in remainder(trial,I(0))])
    assert max(x.mag() for x in c2)<S
    gamma=3*p[0]*p[0]/(h*h*h*h)-2*c2[0]/(h*h*h)
    print('gamma',gamma,flush=True)
    return alpha,beta,kappa,gamma,h



def certify():
    alpha,beta,kappa,gamma,h=enclosures()
    import effective as E
    from math import prod,isqrt
    def check(z,c):
        assert c*S<z.lo*E.DIV<=z.hi*E.DIV<(c+1)*S
    assert E.DIV==10**100 and E.START==10**6
    for z,c in [(alpha,E.A),(beta,E.B),(kappa,E.K),(gamma,E.G)]:
        check(z,c)
    assert E.UNIT==10**30
    # The following tighter interval is asserted by verify.py from the III computation.
    assert E.ETA==285441356836809181106034224506
    print("PASS. One hundred decimal places for alpha, beta, kappa and gamma.",flush=True)
    # Remainder of the analytic Taylor trial on |u| <= 1/8.
    eps=F(1,8)*F('1.49')**2
    assert eps<F('.28')
    assert F('1.532')-2*F(17,64)>1
    assert F('1.415')**2>2 and F('1.532')-F('1.415')*F(17,64)>F('1.15')
    assert F('1.87')+F('1.415')*F(17,64)<F('2.25')
    assert 1-eps*F('2.25')>F('.37')
    assert (4*F('1.49')*(F('2.25')+F('1.73')))**2<40**2*F('.37')
    assert (2*F('1.415')*F('1.49')*(2+F('1.73')))**2<22**2*F('.44')*F('1.15')**2
    u=F(1,10**12)
    assert 5*44*8**3/(1-8*u)/(1-F('.071'))<125000
    assert 125000*2/F('1.21')**3+8**3/(1-8*u)/F('.95')**2<150000
    # If alpha is rational, its reduced denominator exceeds 8e52.
    x=F(55576808602194103300853500430262800908513765654762179,
        82558376196413071760958943004306670950143413658059188)
    lower=8*10**52
    assert x.denominator>lower
    assert max(abs(x-F(v,S)) for v in (alpha.lo,alpha.hi))*x.denominator*lower<1
    primes=[p for p in range(2,140) if all(p%d for d in range(2,isqrt(p)+1))]
    assert len(primes)>=33 and prod(primes[:33])>4*10**52
    prod_bound=prod(1+F(10**8,isqrt(p*10**16)) for p in primes[:33])
    assert prod_bound<256
    # log(1/(pi b)) < 55 with b=10^-24, using exp(1)>2.71.
    assert F('2.71')**55*3>10**24
    err=F(1,10**24)+F(2*57*256,2*10**26)/F('3.14')
    assert err<F(5,10**23)
    cc=h*(kappa+radius(err))
    print('C',cc)
    assert (cc-I('1.01720032661712526741894')).mag()<7*S//10**23
    print('PASS. Uniform frequency error below 5e-23.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    certify()
