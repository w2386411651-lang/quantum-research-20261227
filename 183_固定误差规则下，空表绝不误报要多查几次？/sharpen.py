"""Rational checks for the post-scan refinements in fixed.tex."""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import fixed_cap as f

EDGE=[468,610,3976,10221,57608,84270,430508,521004,1234598,8121791,8250184,30034765,79099463]


def expup(x):
    assert 0<=x<=2
    terms=[x**j/factorial(j) for j in range(23)]
    return sum(terms[:-1])+terms[-1]/(1-x/23)


def next_length():
    # Expansion from II and basic ranges for y in [N_t, N_t+1].
    n=11203
    q=F(1,n)
    assert F('1.21')**2*(F('.674')+F(2,129**2))<1<F('1.23')**2*F('.673')
    assert F('2.45')**2*(1-q)>F('2.44')**2
    assert 2/F('1.435')*(1+F(2,n-1))*(1/F('5.45')+F(1,8)/F('3.95'))<F('.5')
    assert 2*F('2.52')*(1+F(2,n-1))<F('5.1')
    assert expup(F('5.1')/(n-1))<F('1.001')
    assert F('2.44')**2/F('1.23')**2>F('3.9')
    assert F('2.52')**2/F('1.21')**2<F('4.4')
    assert F('1.001')*expup(F('1.15')/(1-1/F('5.45')))/(1-q)<F('4.3')
    assert F(1,n-1)+F('1.15')/(1-1/F('5.45'))<F('1.41')
    assert F('1.41')*F('4.3')<F('6.1') and F('6.1')+F('2.2')+F('.001')<F('8.5')
    v=F('.184')
    assert 1/F('5.45')<v
    secant=4*(F('4.3')*v**3/(1-v)**2/(1-2*v)**2+
              F('6.1')*v**2/(1-v)/(1-2*v)**2+
              F('8.5')*v/(1-2*v)**2+F('1.1')*2*v/(1-2*v))
    assert secant/(v-q)<160
    # Contact distance and terminal phase.
    assert (1-2*q)*(F(3,2)/F('1.23'))**2*(1-F(3,258)**2/6)**2>1
    assert F('1.21')**2*F('3.9')/(F('3.9')+F(160,n-1))>F('1.2')**2
    assert F('1.23')**2/(1-q)*(1+F(2,n-1))**2<F('1.24')**2
    for x in [F('2.40'),F('2.48')]:
        for k,L,U in [(0,F('-.80'),F('-.73')),(1,F('.60'),F('.70'))]:
            val=sum((-1)**j*x**(2*j+k)/factorial(2*j+k) for j in range(12))
            assert L<val and val+x**(24+k)/factorial(24+k)<U
    assert (1-2*q)*(1-3*q)*F('1.2')*F('.60')/F('2.52')>F('.27')
    assert F('1.24')*F('.70')/((1-F('2.5')*q)*F('2.44'))<F('.44')
    assert (1-q)*F('.73')>F('.44')
    assert q-(1-2*q)*F('.27')/(F('.80')-F('.27'))<-F(1,4)
    # 2/J_M(1), 1/J_M(2) using finite phase box.
    assert (F('2.52')/F('1.21'))**2*(F('.09')**2+F('1.55')**2)<F('3.25')**2
    assert (F('2.52')/F('1.21'))**2*(F('.94')**2+F('1.55')**2)/2<F('2.68')**2
    assert 3*(1+70*q+F('1.42')/105)+33*q<F('3.1')<F('3.88')<F('3.9')-160*q
    print('PASS. First length beyond every endpoint, t >= 129.')


def pin():
    q=F(1,147000)
    assert F('2.51')*(1+2*q)<F('2.52')
    assert F('4.4')+80*q<F('4.5') and 2*F('2.45')**2/F('4.5')>F('2.6')
    assert 5*(1-F(1,196))/(F('4.5')*(1+5*q))>1
    assert 2*F('2.52')/F('3.9')<F('1.36') and 2*5*F('1.36')-1<13
    assert 1+4*F('1.36')*(1+4*q)<7
    assert 2*F('2.61')**2/(1-2*q)/(1-3*q)<F('3.7')**2
    assert 7*(1+5*q)/F('3.9')<F('1.35')**2
    assert (F('3.7')*(1+5*q))**2<F('3.9')*F('4.9')
    assert (1+5*q)/F('3.9')<F('.51')**2
    assert F('3.14')+F('1.415')*F('2.61')<F('6.84')
    assert F('6.84')**2/(1-2*q)<49
    assert F('6.84')**2/2+F('6.84')/(4*383)+F('1.5')<26
    assert F('2.237')**2>5 and F('3.606')**2>13
    assert F('2.237')*(1+30*q)+F(7,4)*q<F('2.25')
    assert F('2.237')*F('1.86')+F('3.606')<10
    assert F('2.25')/F('5.65')<F('.4')
    assert 6*(2+q)/(1-2*q)<F('12.1')
    assert 37+F('12.1')+F('12.5')/F('5.65')<60
    v=F(1,31622)
    q=v*v
    assert q>F(1,10**9)
    assert 80/(1-10*q)+24<105
    assert 105*(1+5*q)/F('3.9')<F('5.2')**2 and F('5.2')+F('2.3')*v<6
    assert 5*10/(1-10*q)<51
    assert F('3.9')-51*q-60*v>F('1.97')**2
    assert 37**2>13*105 and (F('1.97')-37*v)**2>F('3.8')
    assert (1-v/5)**2*(1-q*q)*F('.05')>F('.22')**2
    assert F('.22')-2*v>F('.2')
    assert F('.035')+78*v<F('.04')
    assert F('.033')*(1+20*q)+20*v<F('.034')
    print('PASS. Exterior surplus bound and rotation threshold.')


def refine():
    rows=['t,n,initial,necessary_left_lower,necessary_right_upper,ordinary_probability_upper,cap_lower,cap_upper,no_false_alarm_probability_lower,Q1,Q0']
    B=f.B
    def fmt(y,up=False):return B['sci'](y,up,18)
    matches=[]
    for t in EDGE:
        n,tag,x,y,L,U,L0,U0=B['estimate'](t)
        assert n>=147000 and f.rational(t)==f.integer(t)=='only_safe_known'
        cap=F(1,16*n*n)
        assert L0>cap
        q=F(1,n)
        m=isqrt(10**110//n)
        v1,v2=F(m,10**55),F(m+1,10**55)
        assert v1*v1<=q<v2*v2
        left=B['C_LOW']*(1-8*q)*max(0,x-35*q)
        right=(1+60*q+F('.40')*v2)/4
        # Independently compare integer products from IV's raw enclosure.
        lo,hi,d=f.P['bracket'](t)
        xx=f.P['K']*(d//f.D)-hi+n*d
        yy=(f.P['K']+1)*(d//f.D)-lo+n*d
        assert xx*n>35*d
        fail=4*435205643462752*(n-8)*(xx*n-35*d)*5*10**55 > 10**15*d*n*((n+60)*5*10**55+2*n*(m+1))
        assert fail==(left>right)
        if fail:
            assert F(fmt(left))>F(fmt(right,True))
            calls=t+1
        else:
            assert n>=10**9 and x>=1000*v2
            U=(B['C_HIGH']*(1+20*q)*(y+33*q)*(1-v1/5)*q)**2
            assert 4*435205643462754*(n+20)*(yy*n+33*d)*(5*10**55-m)<10**15*d*n*n*5*10**55
            assert U<F('1.252224e-20')<cap<F('1.252230e-20')<F('1.252233e-20')<L0
            assert F(fmt(U,True))<F(fmt(cap))<=F(fmt(cap,True))<F(fmt(L0))
            calls=t
            matches.append((t,n))
        vals=[t,n,'only_safe_known',fmt(left),fmt(right,True),fmt(U,True),fmt(cap),fmt(cap,True),fmt(L0),calls,t+1]
        rows.append(','.join(map(str,vals)))
    assert matches==[(57608,2234076591)]
    assert f.P['endpoint'](129)[0]==11202 and f.rational(129)=='fit'
    assert f.P['endpoint'](10**8)[0]==6731819490971136
    assert 73991460+26008399+len(EDGE)==10**8-128
    assert 26008399+len(EDGE)-1==26008411
    print('PASS. Thirteen refinements. Strict separation only at',matches)
    return '\n'.join(rows)+'\n'


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    next_length()
    pin()
    rows=refine()
    if sys.argv[1:]==['--print']:
        print(rows,end='')
    else:
        assert (ROOT/'edges.csv').read_text('ascii')==rows
        print('PASS. Every directed decimal in edges.csv.')
