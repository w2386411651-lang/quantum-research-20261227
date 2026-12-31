"""Exact rational checks for the 24-node interpolation and threshold constants."""
import json
from fractions import Fraction as F
from math import prod
def get(M,b,n):
 d=F(1,4)-F(b,M)
 beta=F(1,2)-d
 z=[beta]+[i-beta for i in range(2,n+1)]
 t=[v*v for v in z]
 j2=[i*i for i in range(2,n+1)]
 r=[-1/(beta-d)]+[1/(v+d) for v in z[1:]]
 c=[-prod(x-y for y in j2)/prod(x-y for y in t if y!=x) for x in t]
 u=sum(a*y for a,y in zip(c,r))
 m=[prod(j-x for x in t[1:])/prod(j-k for k in j2 if k!=j) for j in j2]
 l=[-prod(x-j for j in j2)/prod(x-y for y in t[1:] if y!=x) for x in t[1:]]
 inv=[[mj*li/(j-x) for x,li in zip(t[1:],l)] for j,mj in zip(j2,m)]
 v=[sum(a*(u+y) for a,y in zip(row,r[1:])) for row in inv]
 W1=prod(1-j for j in j2)/prod(1-x for x in t)
 return d,beta,z,t,j2,c,u,inv,v,W1,r


def main():
    if not __debug__:
        raise RuntimeError("requires assertions")
    d,beta,z,t,j2,c,u,inv,v,W1,r=get(6,1,24)
    assert d==F(1,12) and beta==F(5,12)
    assert F(4021185485,10**8)<u<F(4021185486,10**8)
    assert W1<19 and 1<sum(map(abs,c))<23
    assert sum(c)==-1 and c[0]<0 and min(c[1:])>0
    assert all(abs(y-x)>1 for x in t for y in t if x!=y)
    assert all(abs(y-x)>F(1,10) for x in t for y in [1]+j2)
    assert all(sum(ci/(x-j) for ci,x in zip(c,t))==0 for j in j2)
    assert all(sum(a/(j-x) for a,j in zip(v,j2))==u+ri for x,ri in zip(t,r))
    for j0,row in zip(j2,inv):
        for j in j2:
            assert sum(a/(j-x) for a,x in zip(row,t[1:]))==int(j==j0)
    assert 5<min(v)<=max(v)<2600 and max(sum(map(abs,row)) for row in inv)<64
    eta=F(1,10**18)
    G0=F(1,10**60)
    assert F(2,10)*(F(1,10**22)*eta**2-10**5*eta**4)>G0
    alpha=F(1,10**5)
    rho=F(1,10**66)
    assert alpha*G0/2>=5*rho and rho/(2*23)>F(1,10**68)
    h=F(1,10**128)
    assert 4*10**44*h+F(1,10**80)<F(1,10**68)-F(1,10**69)
    assert 2*10**44*h+10**28*h*F(1,10**180)<rho-F(1,10**67)
    assert F(3,5)*rho*10**90/2>2
    for R in [7,9,11,13,15,17,19,21]+list(range(23,1025)):
        if R%2:
            M=R-1
            b=(M-1)//4
        else:
            M=R
            b=(M-1)//4
            while (M-4*b)**2<=16*M:
                b-=1
        a=M-F((M-4*b)**2,16*M)
        assert b>=1 and R-2<a<R-1
    print(json.dumps(dict(nodes=24,u_star=str(u),u_times_1e8_floor=u*10**8//1,
        min_coefficient_floor=min(v)//1,max_coefficient_ceil=max(v)//1+1,
        inverse_infinity_ceil=max(sum(map(abs,row)) for row in inv)//1+1,
        checked_R=1010,analytic_h_max="1e-128",example_n_min="1e436")))
if __name__=="__main__":
    main()
