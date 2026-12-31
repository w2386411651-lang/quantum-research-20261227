"""Certified integer endpoint tests. All decisions use integers only."""
from pathlib import Path
import sys
import csv

DIV=10**100
A=6731819490971136450729106848101011282774265936721384299781662831385376987883746475753220160183422111
B=2557745533586323259406299923240587677716963236660938538005427726173751901145045238491762538361725632
K=8345891262190490304927076750366728972617325587521343757504645454415439204880319328273854478592478682
G=1473804952382072868409539133194254216300138071588096203045258058229776418705530272278043954070162635
ETA=285441356836809181106034224506
UNIT=10**30
START=10**6
ROOT=Path(__file__).resolve().parent


def bracket(t):
    """Open bounds lo/b < M_t < hi/b, and (lo,hi,b)."""
    if type(t)!=int or t<129:
        raise ValueError('Require an integer t >= 129.')
    if t<START:
        # Use II's explicit enclosure without a third-order term.
        x=t*t
        return (A*x+B)*x+12*(DIV//100),((A+1)*x+B+1)*x+17*(DIV//100),DIV*x
    x=t*t
    lo=((A*x+B)*x+G)*x-150000*DIV
    hi=(((A+1)*x+B+1)*x+G+1)*x+150000*DIV
    return lo,hi,DIV*x*x


def legacy():
    base=ROOT/'proofs'/'first'/'base'/'budgets.csv'
    with base.open(encoding='ascii',newline='') as f:
        return [(int(row['last_n']),bool(row['extra_n'])) for row in csv.DictReader(f)][:127]


SMALL=legacy()


def endpoint(t):
    """Return n=N_t and 'extra', 'equal' or one of the unresolved flags."""
    if type(t)!=int or t<2:
        raise ValueError('Require integer t >= 2.')
    if t<=128:
        n,extra=SMALL[t-2]
        return n,('extra' if extra else 'equal')
    lo,hi,b=bracket(t)
    n=lo//b
    if (hi-1)//b!=n:
        return None,'rounding'
    eta_lo=n*(lo-n*b-(K+1)*(b//DIV))
    eta_hi=n*(hi-n*b-K*(b//DIV))
    if t<START:
        if eta_hi<-35*b:
            return n,'extra'
        if eta_lo>35*b:
            return n,'equal'
    else:
        # Use outward bounds for kappa and eta, measured in units 1/b.
        e_lo=eta_lo
        e_hi=eta_hi
        if (e_hi-ETA*(b//UNIT))*n < -20000*b:
            return n,'extra'
        if (e_lo-(ETA+1)*(b//UNIT))*n > 20000*b:
            return n,'equal'
    return n,'transition'


def costs(n):
    """Return exact (D,S) if decided, (D,None) or (None,None) otherwise."""
    if type(n)!=int or n<2:
        raise ValueError('Require integer n >= 2.')
    left,right=1,2
    while True:
        if right<129:
            if SMALL[right-2][0]>=n:
                break
        else:
            l,h,b=bracket(right)
            if l>=n*b:
                break
            if h>n*b:
                return None,None
        left,right=right,right*2
    while right-left>1:
        m=(left+right)//2
        if m<129:
            inside=SMALL[m-2][0]>=n
        else:
            l,h,b=bracket(m)
            if l<n*b<h:
                return None,None
            inside=l>=n*b
        if inside:
            right=m
        else:
            left=m
    end,tag=endpoint(right)
    if end is not None and n<end:
        return right,right
    if tag in ('extra','equal'):
        return right,right+int(tag=='extra')
    return right,None


if __name__=='__main__':
    args=sys.argv[1:]
    if args and args[0]=='budget':
        for t in map(int,args[1:]):
            print('t',t,'endpoint',endpoint(t))
    else:
        for n in map(int,args or [6,11202,10**12,10**20,10**40]):
            print('n',n,'(D, S)',costs(n))
