"""Independent direct evaluation, with upward decimal rounding and no recurrence."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from effective import A,B,K,DIV,endpoint

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    d=10**32
    a,b,k=[x*d//DIV+1 for x in (A,B,K)]
    assert DIV%d==0
    assert (10**16+2)*10**12 < d
    # Over 10^6 <= t <= 10^8, the error in the quadratic phase before
    # adding the M_t remainder is below 10^-12. The same guard as sweep.py
    # also covers the 1/n transition correction and remainder.
    def direct():
        total=0
        guard=d//10**10
        lo=k-guard
        hi=k+guard
        last=d-guard
        borderline=[]
        for t in range(10**6,10**8+1):
            v=(a*t*t+b)%d
            if guard<v<lo:
                total+=1
            elif not hi<v<last:
                borderline.append(t)
        return total,borderline
    count,near=direct()
    assert not near and count==82627257,(count,near)
    short=sum(endpoint(t)[1]=='extra' for t in range(2,10**6))
    assert short==833617 and short+count==83460874
    assert endpoint(10**8)==(6731819490971136,'extra')
    print('PASS. Direct decimal method',short+count,'extra.',6731819490971135-short-count,'equal.')
