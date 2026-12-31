"""Queries at error cap 1/(16*n*n), conditional on the included proofs."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from fixed_cap import P, rational

LOW,HIGH=11203,6731819490971136
WINNER=2234076591


def costs(n):
    if type(n)!=int or not LOW<=n<=HIGH:
        raise ValueError(f'Expected an integer length from {LOW} to {HIGH}.')
    t,_=P['costs'](n)
    if t is None:
        raise ArithmeticError('Endpoint rounding could not be decided.')
    end,tag=P['endpoint'](t)
    if end is None or n>end:
        raise ArithmeticError('Unresolved block.')
    if n<end:
        return t,t,t
    label=rational(t)
    if label=='fit':
        return t,t,t
    if label=='fail':
        return t,t+1,t+1
    if label=='only_safe_known':
        # All thirteen such cases are certified separately in sharpen.py.
        return t,t+int(n!=WINNER),t+1
    raise ArithmeticError('Unexpected class '+label)


def check():
    from sharpen import EDGE
    for n in (LOW-1,HIGH+1,True,11203.5):
        try:
            costs(n)
        except ValueError:
            pass
        else:
            raise AssertionError('Input validation failed.')
    assert costs(LOW)==(130,130,130)
    assert costs(HIGH)==(10**8,10**8,10**8)
    for t in EDGE:
        n=P['endpoint'](t)[0]
        assert costs(n-1)==(t,t,t)
        assert costs(n)==(t,t+int(t!=57608),t+1)
        assert costs(n+1)==(t+1,t+1,t+1)
    for t in range(130,10**8,10007):
        n=P['endpoint'](t)[0]
        assert costs(n-1)==(t,t,t) and costs(n+1)==(t+1,t+1,t+1)
    print('PASS. Endpoints, thirteen triples, sampled interiors and input limits.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    if sys.argv[1:]==['--test']:
        check()
    else:
        print('n,exact_detection,ordinary,no_false_alarm')
        for n in map(int,sys.argv[1:] or [WINNER-1,WINNER,WINNER+1]):
            print(n,*costs(n),sep=',')
