"""Exact sign and normalization tests. These supplement the analytic proof."""
from fractions import Fraction as F
from math import prod


def square():
    tests=0
    for n in map(F,(7,23,1009)):
        for x in [F(5,2),n-1,n-F(1,3),n+2,2*n]:
            for p in map(F,("-2/5","0","3/7")):
                for R in [F(-3),F(1,2),F(3)]:
                    w=F(9,2)
                    rho2=F(7,8)
                    # Eliminate F(x) using rho^2 - p^2 = (n-x) R^2 F(x)/(nx).
                    fx=n*x*(rho2-p*p)/((n-x)*R*R)
                    D=(fx-w)/(1/x-1/n)
                    U=p+(n-x)/x*R
                    L=n*n*(rho2-1+w/n)
                    left=n*n*rho2*(1-p*p-(1-x/n)*w/(n*rho2)*(R-p)**2)
                    assert left==-L*p*p+w*x*U*U+D*(U-p)**2
                    tests+=1
    print('PASS. Square identity',tests)


def interpolation():
    # Synthetic nodes and polynomials of exactly the indicated degrees.
    tests=0
    for t in range(4,17):
        n=F(5*t)
        z=[F(4*i+1) for i in range(1,t-2)]+[n-F(1,2),n+3]
        g=lambda x:(1-x)*(2-x)/2
        H=lambda x:prod(1-x/u for u in z)
        c=[prod(u/(u-v) for u in z if u!=v)/g(v) for v in z]
        r=[-v*g(v)*a for a,v in zip(c,z)]
        lead=prod(-1/v for v in z)
        for power in range(t+1):
            assert sum(a*v**power for a,v in zip(c,z))==int(power==0)-2/H(1)+2**power/H(2)
            if power<=t-1:
                b=F(power==t-1)/lead
                b1=(int(power==t-2)+int(power==t-1)*sum(z))/lead
                assert b==1/H(1)+sum(a*v**power/(v-1) for a,v in zip(r,z))
                assert b1==sum(a*v**power for a,v in zip(r,z))
                assert b1-(n-1)*b==-(n-1)/H(1)+sum(a*v**power*(v-n)/(v-1) for a,v in zip(r,z))
            if power<=t-2:
                c0=F(power==t-2)/lead
                c1=(int(power==t-3)+int(power==t-2)*sum(z))/lead
                assert c0==sum(a*v**power for a,v in zip(r,z))
                assert c1==sum(a*v**(power+1) for a,v in zip(r,z))
                assert c0+(n-2)*2**power/H(2)==sum(a*v**power*(n-v)/(2-v) for a,v in zip(r,z))
            tests+=1
        # Build positive weights with sum 1, sum y*z/(n-z)=-1.
        y=[F(1,(t-1)*2) for _ in z[:-2]]
        rem=1-sum(y)
        gap=-sum(a/(n-v) for a,v in zip(y,z))
        p=(gap-rem/(n-z[-1]))/(1/(n-z[-2])-1/(n-z[-1]))
        y.extend([p,rem-p])
        assert sum(y)==1 and min(y)>0
        assert sum(a*v/(n-v) for a,v in zip(y,z))==-1
        nu=sum(a*v for a,v in zip(y,z))
        ideal=[-a/(b*(n-v)) for a,b,v in zip(y,c,z)]
        assert sum(a*u/(v-1) for a,u,v in zip(r,ideal,z))==-(n-2+nu)/2
        assert sum(a*u*(v-n)/(v-1) for a,u,v in zip(r,ideal,z))==-sum(a*v*(v-2) for a,v in zip(y,z))/2
    print('PASS. Interpolation and Laurent coefficients',tests)


def last_query():
    tests=0
    # Previous B/H starts at 1/x and previous C/H at 1/x^2.
    # Multiply the matched block forward, then check the reverse relations.
    for n in map(F,(6,40,12347)):
        for B1 in range(-2,3):
            for B2 in range(-2,3):
                for C2 in range(-2,3):
                    for C3 in range(-2,3):
                        b=(-2*B1-2*C2)/(n-2)
                        b1=(n*B1-2*B2+2*n*C2-2*C3)/(n-2)
                        c=(2*B1+2*C2)/(n-2)
                        c1=(2*B2-n*C2+2*C3)/(n-2)
                        assert b==-c and b1==n*c/2-c1
                        tests+=1
    print('PASS. Matched final-query coefficients',tests)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    square()
    interpolation()
    last_query()
