"""Read certified query counts for lists having zero, one or two marks.
Use 'python lookup.py n' after 'python verify.py'. No floating point.
"""
import json,sys
from pathlib import Path
from bisect import bisect_left

rows=json.loads(Path(__file__).with_name('sparse.json').read_text('ascii'))['rows']
ends=[row['D']['n'] for row in rows]


def lookup(n):
    if not 2<=n<=ends[-1]:
        raise ValueError(f'Expected an integer from 2 to {ends[-1]}.')
    row=rows[bisect_left(ends,n)]
    t=row['t']
    if n==2:
        return t,t,'direct'
    if t>2 and n<=row['W']['n']:
        return t,t,'verification'
    if t>2 and n<=row['R']['n']:
        return t,t,'coherent'
    return t,t+1,'unresolved'


def test():
    from collections import Counter
    hist=Counter()
    for n in range(2,ends[-1]+1):
        d,u,kind=lookup(n)
        assert d<=u<=d+1
        if d>2:
            assert ends[d-3]<n
        assert n<=ends[d-2]
        hist[kind]+=1
    assert lookup(5)==(3,3,'coherent')
    assert lookup(6)==(3,4,'unresolved')
    assert lookup(10994)==(128,128,'coherent')
    assert lookup(11029)==(128,129,'unresolved')
    assert hist==dict(direct=1,verification=5479,coherent=3242,unresolved=2306)
    print('PASS. Lookup',dict(hist))


if __name__=='__main__':
    if len(sys.argv)==1:
        if not __debug__:
            raise SystemExit('Enable assertions.')
        test()
    else:
        for arg in sys.argv[1:]:
            n=int(arg)
            d,u,kind=lookup(n)
            answer=str(d) if d==u else f'{{{d},{u}}}'
            print(f'n={n}  D={d}  S={answer}  {kind}')
