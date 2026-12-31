"""Rational bounds for the one-position theorem. No external packages."""
from fractions import Fraction as Q
from math import prod


def prove():
    def atan(m):
        s=sum(Q((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(10))
        return s,s+Q(1,21*m**21)
    p,q=atan(5)
    r,s=atan(239)
    lo,hi=Q('3.14159'),Q('3.14160')
    assert lo<16*p-4*s<16*q-4*r<hi
    h=Q('1.202')
    t=129
    C=(hi/(2*h))**2
    def low(j):
        return (j*lo/(2*h))**2*(1-(j*hi/(2*t))**2/6)**2
    A=low(1)
    assert Q('1.70')<A<Q('1.71') and low(2)>6
    ratio=lambda x:x*(x-A)/((x-1)*(x-2))
    assert low(6)>low(5)
    small=sum(ratio(low(j))/low(j) for j in range(2,6))
    tail=2*h*h/3-sum(1/(j*j*C) for j in range(1,6))
    total=4*(small+ratio(low(6))*tail)/A
    assert tail>0 and total<Q('.994')
    print('PASS. Interpolation sum below .994.')
    n=11028
    assert 1/((1-Q(3,2*(n+1)))*(1-Q(3,n+1)))<1+Q(5,n)
    # (1+5/n)(n-1/2)(n-2) - (n+1)^2 = n/2-25/2+5/n
    assert n>25 and 1-Q(5,n)>Q('.999')
    z=Q('5.45')
    F=z/(z-1)+z/(z-2)
    g=(z-1)*(z-2)/2
    L=[z/(Q('.002')+C*(j+Q(3,2))**2-z) for j in range(2,128)]
    assert min(L)>0 and sum(L)<F and F<Q('2.805')
    ratio=(1-Q(5,n))*(1+F-sum(L))*prod(1+x for x in L)/g
    assert ratio>Q('1.02')
    print('PASS. First-contact test exceeds 1.02.')

    from math import factorial, isqrt
    def sqrtlo(x):
        return Q(isqrt(x.numerator*10**24//x.denominator),10**12)
    def sqrthi(x):
        return sqrtlo(x)+Q(1,10**12)
    tau=Q('.93')
    assert tau*(Q(n,n+3))*(1-Q(3,2*(n+3)))>Q('.929')
    x=Q('6.7')
    slope=1/(x-1)+1/(x-2)
    assert slope<Q('.39')
    assert sum((x*slope)**i/factorial(i) for i in range(11))>(x-1)*(x-2)/2
    assert Q('.39')+5/((n-5)*z)<Q('.391')
    assert F/z<Q('.515')<1/Q('.435')-1/Q('.565')
    assert Q(n*n,(n-1)*(n-2))<Q('1.0003')
    assert 2*Q('1.891')*Q('1.0003')/Q('1.435')<Q('2.637')
    lam=2*h*h*Q(128,129)**2*(1-(hi/512)**2)
    assert lam>Q('2.844') and Q('2.637')/Q('2.844')<Q('.929')
    assert 2*Q('2.637')**2/Q('2.844')<6
    print('PASS. Upper bound with length reduction .93.')

    B=Q('5.76')
    roots=[Q('.943'),Q('1.778'),Q('5.3')]
    for j in (1,2):
        y=j/B
        assert y/(1-y/43**2)<1
        assert j*(1-y/6+y**2/120-y**3/5040)**2>roots[j-1]
    assert 2/roots[0]-1<Q('1.13')
    assert max(1-roots[0],2/roots[1]-1)<Q('.13')
    f=lambda u:prod(1-u/r for r in roots)
    x=Q('4.01')
    v=f(x)*sum(1/(x-r) for r in roots)
    assert sum(1/(3-r) for r in roots)>0 and sum(roots)<9
    for y in (3,roots[2]):
        assert f(x)+(y-x)*v<Q('.997')
    assert abs(f(B))<Q('.994')
    alpha=Q('.62')
    assert B*Q(43,131)**2>alpha
    assert Q(9,2)/(alpha*Q(3,2))<9
    assert alpha*(lo/2)**2*(1-(hi/258)**2/6)**2>Q('1.52')
    pi_sum=sum(Q(4,(2*j-1)**2) for j in range(3,6))+Q(2,11)-Q(2,259)
    assert 4*pi_sum/hi**2>Q('.18')
    assert 2*sqrtlo(alpha)+Q('.24')/sqrthi(alpha)>Q('1.87')
    print('PASS. Cubic construction and contact spacing.')

    # Bounds on the moved final node. Use M=11029 for worst-case ratios.
    M=11029
    d,h=Q(1,2),Q(4,5)
    lowU=M-d
    assert sqrthi(M/(M-d))*(1+3/lowU)/((1-1/lowU)*(1-2/lowU))<Q('1.001')
    assert sqrtlo(M/(M+h))*(1-3/lowU)>Q('.999')
    assert Q(3,2)*((M-Q(3,2))/(M+3))**2>Q('1.4')
    assert 2*sqrthi(d/(alpha*(1-d/M)))<Q('1.8')
    u=Q('1.8')
    def series(i,k):
        return sum((-1)**j*u**(2*j+i)/factorial(2*j+i) for j in range(k+1))
    assert series(1,3)>0 and series(0,5)+Q('.24')*series(1,3)>0
    assert (1-d/M)*Q('.999')>Q('.998')
    assert (1+h/M)*Q('1.001')<Q('1.002')
    assert Q('1.87')*(Q('.98')*Q('.998')*sqrtlo(h)-
                       Q('.24')*Q('1.002')*sqrthi(d))>Q('1.31')>d+h
    assert 1/(2/sqrtlo(Q(3))+Q('.98'))>Q('.45')
    assert (1-Q('.98')**2)/2*Q('1.87')*sqrtlo(h)*Q('.999')*Q('.45')>Q('.014')
    assert 3/(1-Q('.078'))**10/(1-Q(2,M))<7
    assert 98*M/(M-Q('2.5'))**2<Q('.014')
    print('PASS. Separation with endpoint distance at most .5.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    prove()
