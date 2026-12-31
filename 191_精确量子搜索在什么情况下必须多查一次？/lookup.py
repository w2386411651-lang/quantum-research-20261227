"""Generate or verify a full lookup of certified integer costs.
The query is valid for n=2,...,12268 with the promise 0,1,2 marks.
"""
import csv,json,sys
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parent


def derive(root):
    x=json.loads((root/'detection.json').read_bytes())['rows']
    up=json.loads((root/'contacts.json').read_bytes())['rows']
    assert len(x)==127 and len(up)==126
    d={r['t']:r['D']['n'] for r in x}
    a={r['t']:r['upper']['n'] for r in up}
    assert set(d)==set(range(2,129)) and set(a)==set(range(3,129))
    assert d[2]==3 and d[128]==11029
    restricted={r['t']:r['restrict']['n'] for r in up if 'restrict' in r}
    table=[['n','D','S','gap','construction','lower_bound']]
    table.extend([[2,2,2,0,'direct','degree'],[3,2,2,0,'incidence','degree']])
    budgets=[['budget','first_n','last_n','last_equal_n','extra_n'],[2,2,3,3,'']]
    needed={}
    for t in range(3,129):
        n0,n1=d[t-1]+1,d[t]
        assert n0<=a[t]<=n1
        if a[t]<n1:
            assert a[t]+1==n1
            needed[t]=n1
        budgets.append([t,n0,n1,a[t],needed.get(t,'')])
        for n in range(n0,n1+1):
            if n<=a[t]:
                table.append([n,t,t,0,'amplitude','detection'])
            else:
                table.append([n,t,t+1,1,'verify_address','interpolation'])
    assert restricted==needed and len(needed)==112
    import runpy
    prev=11029
    for t,l,h,n,cost,method in runpy.run_path(str(root/'examples.py'))['cases'](root):
        gap=cost-t
        budgets.append([t,prev+1,n,n-gap,n if gap else ''])
        for j in range(prev+1,n):
            table.append([j,t,t,0,'uniform','detection'])
        if gap:
            table.append([n,t,t+1,1,'verify_address',method])
        else:
            table.append([n,t,t,0,method,'detection'])
        prev=n
    assert len(table)==12268 and sum(row[3] for row in table[1:])==117
    return {'lengths.csv':table,'budgets.csv':budgets}


def check(root,write=False):
    for name,data in derive(root).items():
        if write:
            with (root/name).open('w',encoding='ascii',newline='') as f:
                csv.writer(f).writerows(data)
        with (root/name).open('r',encoding='ascii',newline='') as f:
            rows=list(csv.reader(f))
        assert rows==[list(map(str,r)) for r in data]
        if name=='lengths.csv':
            hist=Counter()
            for n,row in enumerate(rows[1:],2):
                j,d,s,g=map(int,row[:4])
                assert n==j and s-d==g
                hist[g]+=1
            assert hist=={0:12150,1:117}
            print('PASS. Complete cost table. Equal',hist[0],'extra',hist[1])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    if len(sys.argv)==1:
        check(ROOT)
    else:
        rows=derive(ROOT)['lengths.csv']
        for v in sys.argv[1:]:
            n=int(v)
            if not 2<=n<=12268:
                raise SystemExit('Expected 2 <= n <= 12268.')
            print('n={} D={} S={} gap={}'.format(*rows[n-1][:4]))
