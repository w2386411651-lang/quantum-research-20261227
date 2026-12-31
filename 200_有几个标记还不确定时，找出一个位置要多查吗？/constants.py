"""Rational bounds used in Sections 5 and 6, and the length-five example."""
from fractions import Fraction as F
from math import factorial


def sqsin(x2,k):
    return x2*sum((-1)**i*x2**i/factorial(2*i+1) for i in range(k))**2


def main():
    # x_j for l in [1.14 sqrt n, 1.15 sqrt n]. Use 3.14 < pi < 22/7.
    pi0,pi1=F(314,100),F(22,7)
    l=F(114,100)
    h=F(115,100)
    for j,low in [(1,F(185,100)),(2,F(74,10))]:
        m=pi0*j/(2*h)
        M=pi1*j/(2*l)
        assert (m*(1-M*M/60000))**2>low
        if j==1:
            assert M*M<F(191,100)
    b=F(74,10)
    assert F(6,5)*(b-1)*(b-2)>b*(b-F(185,100))
    assert F(6,5)*(2*b-3)>2*b-F(185,100)
    assert 4*F(6,5)/F(185,100)*(2*h*h/3-1/F(191,100))<1
    # The angle bounds used after Lemma 7.
    for j,low,high in [(1,28,30),(2,50,53)]:
        assert sqsin(F(56,100)**2*j,4)>F(low,100)
        assert sqsin(F(575,1000)**2*j/(1-F(j,10000)),3)<F(high,100)
    a=F(50,100)/(F(28,100)*F(20,100))
    c=F(72,100)/(F(50,100)*F(20,100))
    assert F(1415,1000)**2>2
    assert (a+c*F(1415,1000))/(1-F(2,10000))<20
    assert 4*128/(1+F(128,10000))**4>400
    assert F(400,10000)+F(2,10000**2)<F(1,2)
    # Section 5. For K -> K+1, the ratio of 4K B^2/C
    # is multiplied by a factor at most 4*220^2/10^6, below 1.
    assert 16*220**2<10**6 and 4*220**2<10**6
    assert F(2,25)/pi1>F(1,40)
    # The logarithmic tangent at x=4 in the length-five example.
    a=F(4)
    U=(1-a/5)*((1-a)*(1-a/2)*(1-a/10))**2
    v=-1/(5-a)+2/(a-1)+2/(a-2)-2/(10-a)
    assert U==F(81,125) and v==F(1,3)
    assert U/(1-v*(5-a))==F(243,250)<1
    print('PASS. Rational trigonometric and interpolation estimates.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
