"""Rational enclosures for the sixth layer and the repeated-contact example."""
from fractions import Fraction as Q
from math import isqrt, factorial


def root(x):
    scale=10**23
    z=isqrt(x.numerator*scale**2//x.denominator)
    a,b=Q(z,scale),Q(z+1,scale)
    assert a*a<=x<b*b
    return a,b


def log12(x):
    assert 1<=x<=2
    v=(x-1)/(x+1)
    l=2*sum(v**(2*j+1)/(2*j+1) for j in range(24))
    return l,l+2*v**49/(49*(1-v*v))


L2,H2=log12(Q(2))


def logs(x):
    assert x>=1
    k=0
    while x>2:
        k+=1
        x/=2
    a,b=log12(x)
    return a+k*L2,b+k*H2


def atanh_pair(x):
    a,b=root(x)
    return a,b,logs((1+a)/(1-a))[0]/2,logs((1+b)/(1-b))[1]/2


def I_gamma(c,a):
    R,S,U,V=atanh_pair(1-1/a)
    r,s,u,v=atanh_pair(1-(1+c)/a)
    return a*(R-s)+U-(1+c)*v,a*(S-r)+V-(1+c)*u,2*(U-v),2*(V-u)


def verify():
    assert __debug__
    threshold=(2*L2/5,2*H2/5)
    assert Q('0.27725887222397812')<threshold[0]<threshold[1]<Q('0.27725887222397813')
    ends=[('0.26014105742659','3.70012193456580373',-1),
          ('0.26014105742660','3.70012193456581991',1)]
    for c,a,side in ends:
        b=Q(a)+Q(1,10**17)
        assert 1+Q(c)<Q(a)<b<4*(1+Q(c))
        low,high=I_gamma(Q(c),Q(a)),I_gamma(Q(c),b)
        assert low[0]>0>high[1]
        if side<0:
            assert high[2]<low[3]<threshold[0]
        else:
            assert threshold[1]<high[2]<low[3]
        print('c =',c,'gamma is',('below' if side<0 else 'above'),'log(4)/5')
    assert 2**5<4**3 and 3**5<4**4
    assert Q(1,4)<threshold[0]<threshold[1]<Q(1,3)
    def E(n,x):
        return sum(x**j/factorial(j) for j in range(n+1))
    a=Q(277,1000)
    assert a<threshold[0]
    assert E(4,3*a)>Q('2.29') and E(4,4*a)>Q('3.01')
    assert E(8,5*a)+(5*a)**9/(factorial(9)*(1-5*a/10))<Q('3.995')
    assert 8*a*E(4,1+a)>7 and 2*(a*Q(8,3))**2>1
    # Any 0.277 <= gamma <= log(4)/5 admits q=1-x/8 on R_+.
    print('PASS. One-sided derivative, lower contacts and degree-one repair.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
