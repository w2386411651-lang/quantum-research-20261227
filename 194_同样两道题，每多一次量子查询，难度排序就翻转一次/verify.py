"""Run all finite certificates for the research pack. Python 3.12 stdlib, offline."""
from pathlib import Path
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
import json,sys,subprocess

ROOT=Path(__file__).resolve().parent


def run(cmd):
    name,*args=cmd.split()
    p=ROOT/name
    s=subprocess.run([sys.executable,'-I','-B','-X','utf8',p.name,*args],
        capture_output=True,encoding='utf8',cwd=p.parent)
    if s.returncode:
        raise RuntimeError(cmd+'\n'+s.stdout+'\n'+s.stderr)
    txt=s.stdout.strip()
    if name=='prior/verify.py':
        prev=json.loads(txt.split('\nOK: ')[0])
        assert len(prev)==6 and prev['prior/verify.py']['cases']==1788
        assert prev['lookup.py --check']['lookups']['1/3']==10
        return cmd,dict(suites=len(prev),cases=1788,bits614=28)
    if name=='bands/check.py':
        rows=txt.splitlines()
        data=(ROOT/'bands/proof.md').read_text('utf8').replace(' ','')
        assert len(rows)==10
        for row in rows:
            lam,band,eps,bracket=row.split(', ')
            a,b=bracket.split(' < sigma < ')
            assert Decimal(b)-Decimal(a)==Decimal('0.00000001')
            e=eps[4:]
            if e.startswith('sin'):
                e='$'+e.replace('sin',r'\sin').replace('pi',r'\pi')+'$'
            elif e.startswith('1/'):
                e='$'+e+'$'
            assert '|'.join(['',lam[6:],e,band[2:],a,b,'']) in data,row
        return cmd,rows
    if name=='stability/check.py':
        rows=list(map(json.loads,txt.splitlines()))
        assert len(rows)==7
        assert [r['lower_times_1e5'] for r in rows]==[117584,109650,68016,57358,105629,88800,53879]
        for r in rows:
            assert r['single_q'] < r['pair_q_at_least']
            assert r['finite_margin_millionths']>=10 and r['limit_margin_millionths']>=10
        return cmd,rows
    d=json.loads(txt)
    if name=='finite/check.py':
        assert d['direct_checks']==12916 and len(d['examples'])==32
        assert d['examples'][7]['equal']==[[1,5],[10,12],[19,19]]
        del d['examples']
        return cmd,d
    if name=='crossings.py':
        assert d['classical']==165425
        assert d['phase']==dict(probes=17876,harder=[16,25,16,25])
        assert d['switches']=={'100':11,'101':9,'147':13,'1000':101,'10000':1001}
        assert [r['switches'] for r in d['rows']]==[7,12,24,30,37,45,60]
        assert sum(r['checks'] for r in d['rows'])==3966
        assert d['rows'][4]['error_floor_1e12']=={'50':343524487234,'51':337430448472,'86':95720371608,'87':89338261976}
        return cmd,d
    raise ValueError(name)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('requires assertions')
    for f,checksum in json.loads((ROOT/'SHA256.json').read_bytes()).items():
        path=(ROOT/f).resolve()
        if ROOT not in path.parents or sha256(path.read_bytes()).hexdigest()!=checksum:
            raise ValueError('file mismatch: '+f)
    tasks=['crossings.py','bands/check.py','stability/check.py','finite/check.py']
    if '--new-only' not in sys.argv:
        tasks.insert(0,'prior/verify.py')
    with ThreadPoolExecutor(max_workers=2) as pool:
        results=dict(pool.map(run,tasks))
    print(json.dumps(results,ensure_ascii=False,indent=2))
    print('OK: finite certificates only. General arguments need independent review.')
