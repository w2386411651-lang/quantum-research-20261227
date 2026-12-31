"""A second endpoint counter using a short fixed-point recurrence."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from effective import A,B,K,DIV,START,endpoint,bracket,costs


def sweep(stop):
    assert START<=stop<=10**8
    # Floor alpha,beta,kappa at precision 2^-100 after decimal enclosure.
    scale=1<<100
    a=A*scale//DIV
    b=B*scale//DIV
    k=K*scale//DIV
    assert all(0<=v*scale-d*DIV and (v+1)*scale<(d+2)*DIV
               for v,d in [(A,a),(B,b),(K,k)])
    # The combined angular error, including gamma/t^2 and the shift,
    # is below 10^-11 for all 10^6..10^8. Use a wider guard band.
    from fractions import Fraction as F
    assert F(2*(stop**2+2),scale)+F(17,100*START**2)+F(1,10**11*2)<F(1,10**11)
    mask=scale-1
    guard=scale//10**10
    assert guard*10**11>scale
    lo,hi=k-guard,k+guard
    end=scale-guard
    value=(a*START*START+b)&mask
    delta=(a*(2*START+1))&mask
    step=(2*a)&mask
    extra=0
    near=[]
    for t in range(START,stop+1):
        if guard<value<lo:
            extra+=1
        elif not hi<value<end:
            near.append(t)
        value=(value+delta)&mask
        delta=(delta+step)&mask
    for t in near:
        n,tag=endpoint(t)
        assert tag in ('extra','equal'),(t,n,tag)
        extra+=int(tag=='extra')
    assert value==(a*(stop+1)**2+b)&mask
    print('Checked budgets',START,stop,'extra',extra,'guard-band indices',near)
    if stop==10**8:
        assert not near and extra==82627257
    return extra


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    count=sweep(10**8)
    # The first million budgets include the endpoint for START once.
    assert endpoint(START)==(673181949097,'extra')
    assert endpoint(10**8)==(6731819490971136,'extra')
    assert costs(6731819490971136)==(10**8,10**8+1)
    assert count+833618-1==83460874
    print('PASS. Recurrence total',count+833618-1)
