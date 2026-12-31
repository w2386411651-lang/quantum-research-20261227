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
    potential=runpy.run_path(str(ROOT/'potential.py'))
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
    L=json.loads((ROOT/'lower.json').read_bytes())
    v=next(w for w in L if w['t']==65)
    assert v['n']==2844
    # A general obstruction at 2844 cannot prove one at 2843.
    reject(potential['audit'],65,2843,v['y'])
    v['y'][2][0]='1000000000'
    reject(potential['audit'],65,2844,v['y'])
    print('PASS. Four negative controls rejected.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    run()
