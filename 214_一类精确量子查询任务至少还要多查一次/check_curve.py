"""Checks for count.md. All bounds on the reported ordinate ratios are rational."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent/'prior'/'moment'))
import nodes

def exact():
    cases=0
    for n in range(1,16):
        g_roots=[F(2*i+1-n,n+3) for i in range(n)]
        p_roots=[F(2*i-n,n+4) for i in range(n+1)]
        def g(x):return prod(x-r for r in g_roots)
        def p(x):return prod(x-r for r in p_roots)
        for h in (F(1),F(5,4),F(3),F(13,3)):
            for x in (F(-1,5),F(0),F(9,16)):
                interp=sum(h*g(t)/(h*h-t*t)*prod((x-y)/(t-y)
                            for y in p_roots if t!=y) for t in p_roots)
                assert h*g(x)/(h*h-x*x)-interp==g(h)*x*p(x)/(p(h)*(h*h-x*x))
                cases+=1
    terms=0
    for d in range(2,85):
        for n in range(1,85):
            T=n+d
            b=F(d,T)
            A=1-b*b
            s=F(d,n)
            L=F(n*n+d,d*d+2)
            I=(F(2)/A)*((A-1)*(1/b**3-1)/6+(A-F(1,2))*(1/b-1))
            assert I==(2-b-7*b*b)/(3*b*(1+b))
            assert ((2+I)/(1-b)-2/b)*(1-b)**2==(5/(1+s)+4/(1+2*s)-4/s)/3
            Jstar=T*(F((d-1)**2,4)+F(d*d-1,12)-F(d*d-1,3)*L)
            value=F(T**3,d*d)+2*T*(d*d-1)*((1/b**2-1)/2-L)
            assert 6*Jstar==T*(3*d*d-3*d-T*T)+value
            terms+=1
    return dict(interpolation=cases,scalar=terms)

def columns():
    summary={}
    for k in range(2,91):
        B=5*k
        allcols={(i,j) for i in range(B+1) for j in range(3*(B-i)//5+1)
                 if i<4 or j<3}
        N=len(allcols)
        W3=sum(3*i+5*j for i,j in allcols)
        assert N==27*k-16
        assert 2*W3==405*k*k+33*k-266
        if k in (2,8,32,90):
            summary[B]=dict(N=N,exponent=str(F(2*W3,3*N*(N-1))))
    return summary

def Y(n,d):
    # Outward rounding after each summand prevents large denominator products.
    S=10**45
    lo=hi=(n%2)*S
    row=nodes.enclose(d,n+1)[n%2::2]
    assert len(row)==n//2
    for x,y in row:
        assert 0<x<y<1
        lo+=(2*S)//(1-x*x)
        hi-=-2*S//(1-y*y)
    T=n+d
    def subtract(a):
        return F(T**3,d*d)+2*T*(d*d-1)*(F(T*T-d*d,2*d*d)-F(a,d*S))
    lhs,rhs=subtract(hi),subtract(lo)
    assert 0<lhs<=rhs and rhs-lhs<F(1,10**32)
    return lhs,rhs

def ratio_test():
    results={}
    M=10**9
    for n in (12,24,48,96,192):
        coords={}
        a,b=Y(n,n)
        for s in (F(1,3),F(1,2),F(3,4),F(1),F(2)):
            l,r=Y(n,int(n*s))
            # Ratios cubed remove all fractional powers of the model curve.
            f3=(1+s)**5*(1+2*s)**2/s**4
            u=(l/b)**3*288/f3
            v=(r/a)**3*288/f3
            assert F(9,10)<u<=v<F(11,10)
            coords[str(s)]=[u*M//1,-(-v*M//1)]
        results[n]=coords
    return results

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    out={**exact(),"columns":columns(),"cube_ratio_scale":10**9,
         "cube_ratio_interval":ratio_test()}
    print(json.dumps(out,indent=2))
