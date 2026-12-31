"""Exact arithmetic for the estimates and the strict one-query example."""
from fractions import Fraction as F
from pathlib import Path
import sys
import runpy
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'proofs'/'prior'/'proofs'/'first'))
from fixed import I, S, radius
from enclose import CENTER
B=runpy.run_path(str(ROOT/'bounds.py'))


def check():
    def inside(x,L,U):
        assert I(L).hi<x.lo<=x.hi<I(U).lo,(x,L,U)
    h,a,c,d=[x+radius(F(1,10**35)) for x in CENTER]
    R=lambda j:(j-c)*(j-c)+d*d
    Gamma=R(1).sqrt()+(R(2)/2).sqrt()
    C=h/Gamma
    A=4*h*h*a/R(0)
    a0=A/h*R(1).sqrt()
    b0=A/h*(R(2)/2).sqrt()
    for title,value in [('Gamma',Gamma),('C',C),('a0',a0),('b0',b0)]:
        print(title,value)
    inside(C,B['C_LOW'],B['C_HIGH'])
    inside(Gamma,'2.80052368853360458','2.80052368853360460')
    inside(100*(Gamma/2-1),'40.02618442','40.02618443')
    inside(100*(2-Gamma/2),'59.97381557','59.97381558')
    inside(a0,'3.11','3.13')
    inside(b0,'2.57','2.59')
    inside(2*a/R(0),'.83458','.83460')
    # n >= 11202. Use the weaker n >= 11030 throughout.
    q=F(1,11030)
    # Magnitudes in logarithmic derivatives of 1/J_M(j) and of its ratio to A_M.
    sqrt2=F('1.415')
    assert sqrt2**2>2 and F('1.84')**2<F('3.4')
    assert 1/F('1.21')+1/F('1.45')+sqrt2/F('1.52')+2*sqrt2/F('1.84')<4
    assert 1/F('1.21')+sqrt2/F('1.52')<F('1.76')
    assert F('1.06')**2+F('1.52')**2>F('3.4')
    assert 1/(1-2*q)<F('1.01')
    assert (1+2*q)*2*F('.575')/(1-2/F('5.45'))<F('1.82')
    assert F('2.45')*F('.435')>1 and F('2.51')*F('.565')<F('1.42')
    assert F('1.25')*4+F('1.01')+F('1.82')+F('.84')<9
    assert F('1.25')*F('1.76')+F('1.01')+F('1.82')+F('.84')+F('.5')<7
    assert 9/(1-9*q)<10 and 7/(1-7*q)<8
    assert F('3.11')*(1-10*q)>F('3.10') and F('3.13')*(1+10*q)<F('3.14')
    assert F('2.57')*(1-10*q)>F('2.55') and F('2.59')*(1+10*q)<F('2.61')
    # Input perturbation and construction.
    assert F('4.4')+80*q<F('4.5')
    assert F('4.5')/(2*(1-5*q)**2)+12*q<F('2.3')
    assert (24*(1-5*q)**2-F('2.3')**2)*(3*F('3.9')-36*(F('2.3')*q)**2)>(6*F('2.3'))**2
    z=2*(F('2.45')*F('1.435')/2-F('1.5'))
    assert 1+z+z*z/2+z**3/6>F(5,3)
    assert F('4.5')/(1-5*q)**2<9
    assert 9*q<(1-F('2.3')*q)
    assert (F('.6')+2*F('2.3')*q)**2+9*q<1
    assert F('2.3')<3
    # Signed terminal estimate.
    assert 2*16*(1+4*q)/((1-2*q)*(1-3*q))<33
    assert 36+sqrt2*6/F(105)<37
    assert 37+6*(2+q)/(1-2*q)<70
    assert 11+113/F('4.9')<35
    assert 11+80/F('4.9')+12/F('2.45')<33
    assert (8+10)/(1-10*q)<20
    print('PASS. Phase parameters, interpolation constants and endpoint sandwich.')
    # Finite strict gain via the exterior root, for n >= 10^10.
    u=F(1,10**5)
    q=u*u
    assert 2*F('2.45')**2/F('4.5')>F('2.6')
    assert 5*(1-1/(1+5*F('2.6'))**2)/(F('4.5')*(1+5*q))>1
    assert 2*F('2.52')/F('3.9')<F('1.36')
    assert F('2.51')*(1+2*q)<F('2.52')
    assert 2*5*F('1.36')-1<13
    assert 80/(1-10*q)+24<105
    assert 105*(1+5*q)/F('3.9')<F('5.2')**2 and F('5.2')+F('2.3')*u<6
    assert 5*10/(1-10*q)<51
    assert F('3.9')-51*q-60*u>F('1.97')**2
    assert 37**2>13*105 and (F('1.97')-37*u)**2>F('3.8')
    assert 0<F('1.414')*F('2.55')-F('3.14')
    assert (sqrt2*F('2.61')-F('3.10'))**2+F('.2')*sqrt2*F('3.14')*F('2.61')<F('3.8')
    assert (1-u/5)**2*(1-q*q)*F('.05')>F('.22')**2
    assert F('.22')-2*u>F('.2')
    # Delta*sqrt(n)>=1000 makes the relative bounds disjoint.
    assert 8*u+F(35,1000)+70*u<F('.04')
    assert 20*u+F(33,1000)*(1+20*q)<F('.034')
    assert F('.2')-F('.034')>F('.16')
    assert B['C_HIGH']*(1+20*q)*(F('.835')+33*q)<1
    print('PASS. Exterior root, label separation and rotation.')
    # Earlier budgets cannot meet the same tolerance by zero padding.
    n,flag,x,y,L,U,L0,U0=B['estimate'](200000)
    assert n==26927277964 and flag=='extra' and U<F('1.259095e-22')
    assert F('.69426')<x<=y<F('.69428')
    assert F('1.259075e-22')<L and U0<F('1.259098e-22')
    target=F('1.259096e-22')
    assert U<target<F('1.259097e-22')<L0<U0
    prv=B['estimate'](199999)
    assert prv[0]==26927008692 and prv[4]>F('1.6748e-22')>target
    assert B['estimate'](129)[4]>F('3.47e-11') and B['estimate'](129)[5]<F('3.93e-11')
    assert B['estimate'](10**60) is None
    assert B['table'](B['DEFAULT'])==(ROOT/'bounds.csv').read_text('ascii')
    print('PASS. All table rows and the 200000 versus 200001 example.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    check()
