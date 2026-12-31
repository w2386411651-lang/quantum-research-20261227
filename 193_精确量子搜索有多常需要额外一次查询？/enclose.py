from fixed import I,F,S,fmt,box,radius,raw
from quadrature import periods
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


def verify():
    tiny=F(1,10**35)
    f0,_,_=periods(CENTER,derivatives=False)
    e0=max(x.mag() for x in mv(B,f0))
    print('Residual upper bound scaled by 10^72:',e0,flush=True)
    assert e0*10**36<S
    _,J,ep=periods([x+radius('.001') for x in CENTER],box(0,'.0001'))
    k=norm(defect(mm(B,J)))
    v=max(x.mag() for x in mv(B,ep))
    assert k<I('.07').lo and v<I('1.1').lo
    print('Jacobian defect below .07. Parameter derivative below 1.1.',flush=True)
    assert e0+v//10000+k//1000+2<S//1000
    assert 10**35*e0+k<S
    h,a,c,d=[x+radius(tiny) for x in CENTER]
    alpha=(h*h).inv()
    print('alpha',alpha,flush=True)
    assert (alpha-I('0.67318194909711364507291068481010113')).mag()<S//10**34
    # A single separating rational. Any different p/q lies at least 1/(q*den) away.
    u=F(424529410064699599,630631006422688145)
    L,H=F(alpha.lo,S),F(alpha.hi,S)
    assert u.denominator>10**17
    assert max(abs(u-L),abs(u-H)) < F(1,10**17*u.denominator)
    print('PASS. If rational, the leading coefficient has denominator > 10^17.')
    return alpha


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    verify()
