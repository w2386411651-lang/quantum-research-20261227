"""Exact enclosures and applications for query budgets 129 through 135."""
from pathlib import Path
from fractions import Fraction
import json, runpy
ROOT=Path(__file__).resolve().parent


def cases(root,verify=False):
    if verify:
        det=runpy.run_path(str(root/'detection.py'))
        contact=runpy.run_path(str(root/'contacts.py'))
        lower=runpy.run_path(str(root/'check.py'))
    items=json.loads((root/'new_examples.json').read_bytes())
    assert [x['t'] for x in items]==list(range(129,136))
    rows=[]
    prev=11029
    for r in items:
        t,l,h=r['t'],r['lo'],r['hi']
        assert type(t)==type(l)==type(h)==int
        n=l//1000
        assert n>prev+1 and l<h<(n+1)*1000
        prev=n
        if verify:
            assert all(type(z)==int for z in r['roots']+r['peaks']+r['next_nodes'])
            assert r['peaks'][-1]==l*10**9 and r['next_nodes'][-1]==h*10**9
            det['primal'](dict(n=Fraction(l,1000),roots=r['roots'],peaks=r['peaks']),t,10**12)
            det['dual'](dict(n=Fraction(h,1000)-1,next_nodes=r['next_nodes']),t,10**12)
        if h<=1000*n+500:
            cost,method=t+1,'half'
        elif l>=1000*n+930:
            cost,method=t,'uniform'
        elif 'restrict' in r:
            assert r['restrict']['n']==n
            if verify:
                lower['general'](r['restrict'],t,10**16)
            cost,method=t+1,'interpolation'
        else:
            assert r['upper']['n']==n
            if verify:
                contact['upper'](r['upper'],t,10**30,10**16)
            cost,method=t,'amplitude'
        rows.append((t,l,h,n,cost,method))
    return rows


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    for row in cases(ROOT,True):
        print('PASS. Budget %d boundary in [%d,%d)/1000. n=%d S=%d %s'%row)
