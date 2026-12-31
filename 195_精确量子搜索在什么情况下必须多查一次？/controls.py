"""Negative controls. Change in-memory copies, leaving all witnesses intact."""
import json,runpy
from pathlib import Path
ROOT=Path(__file__).resolve().parent


def reject(fun,*args):
    try:
        fun(*args)
    except AssertionError:
        return
    raise AssertionError('Unexpected acceptance of a corrupted certificate.')


def run():
    detect=runpy.run_path(str(ROOT/'detection.py'))
    contact=runpy.run_path(str(ROOT/'contacts.py'))
    lower=runpy.run_path(str(ROOT/'check.py'))
    D=json.loads((ROOT/'detection.json').read_bytes())
    d=D['rows'][1]['D']
    assert d['n']==6
    # Keep the polynomial, extend the interval by one and move its endpoint.
    d['n']+=1
    d['peaks'][-1]+=D['den']
    reject(detect['primal'],d,3,D['den'])
    U=json.loads((ROOT/'contacts.json').read_bytes())
    u=U['rows'][0]['upper']
    assert u['n']==5
    # Keep the required sum of alpha, but perturb the actual interpolant.
    u['alpha'][0]+=U['B']
    u['alpha'][1]-=U['B']
    reject(contact['upper'],u,3,U['B'],U['Z'])
    v=next(w['restrict'] for w in U['rows'] if w['t']==65)
    assert v['n']==2844
    # Wrong endpoint and wrong positive weight parameter.
    v['n']=2843
    reject(lower['general'],v,65,U['Z'])
    v['n']=2844
    v['u']=1
    reject(lower['general'],v,65,U['Z'])
    print('PASS. Four negative controls rejected.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    run()
