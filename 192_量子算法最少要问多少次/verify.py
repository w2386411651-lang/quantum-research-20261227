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
        assert len(prev)==5 and prev['prior/verify.py']['cases']==1788
        assert prev['crossings.py']['rows'][4]['switches']==37
        return cmd,dict(suites=len(prev),cases=1788,switches=37)
    if name=='asymptotic/check.py':
        rows=txt.splitlines()
        assert len(rows)==16
        s=(ROOT/'asymptotic/proof.md').read_text('utf8')
        for row,l in zip(rows[-4:],[9216,15296,15424,15616]):
            a,b=row.split('gap/D=[')[1].split(']')[0].split(',')
            assert '|'+str(l)+'|' in s and '|'+a+'|'+b+'|' in s
        return cmd,rows
    d=json.loads(txt)
    if name=='integers.py':
        table=(ROOT/'integer.md').read_text('utf8')
        gaps=[]
        for r in d['rows']:
            e,h=r['easy'],r['hard']
            g=h['cost']-e['cost']
            assert g==r['gap'] and g*10**9//e['cost']==r['gap_over_easy_ppb']
            assert all(0<w['fractional_lo_1e6']<=w['fractional_hi_1e6']<10**6 for w in (e,h))
            line='|'.join(map(str,['',r['j'],r['R']**2,e['cost'],h['cost'],g,'']))
            assert line in table
            gaps.append(g)
        assert len(gaps)==12 and min(gaps)==83759677 and max(gaps)==93413827
        return cmd,d
    if name=='example/check.py':
        assert [p['windows'] for p in d['pairs']]==[12,102,1002]
        assert [p['gap_at_least'] for p in d['pairs']]==[20000001,200001,2001]
        table=(ROOT/'example/proof.md').read_text('utf8')
        for r in d['pairs'][0]['rows']:
            a,b=r['epsilon_lo'],r['epsilon_hi']
            assert f"|{r['j']}|{r['hard_layer']}|0.{a}–0.{b}|{r['easy_at_most']}|{r['hard_at_least']}|" in table
        return cmd,d
    if name=='central/check.py':
        assert d==json.loads((ROOT/'central/results.json').read_bytes())
        assert d['band_cells']==1273 and d['zero_error']['exceptional_m']==1110
        return cmd,{k:v for k,v in d.items() if k!='samples'}
    if name=='boundary.py':
        assert d['tested']==1000 and d['last_m'][-1]==38985189
        return cmd,d
    if name=='rotations.py':
        assert d==dict(basic=121,corrected=121,numerical_only=True)
        return cmd,d
    raise ValueError(name)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('requires assertions')
    for f,checksum in json.loads((ROOT/'SHA256.json').read_bytes()).items():
        path=(ROOT/f).resolve()
        if ROOT not in path.parents or sha256(path.read_bytes()).hexdigest()!=checksum:
            raise ValueError('file mismatch: '+f)
    tasks=['integers.py','asymptotic/check.py','example/check.py','central/check.py','rotations.py','boundary.py']
    if '--new-only' not in sys.argv:
        tasks.insert(0,'prior/verify.py')
    with ThreadPoolExecutor(max_workers=2) as pool:
        results=dict(pool.map(run,tasks))
    print(json.dumps(results,ensure_ascii=False,indent=2))
    print('OK: finite certificates only. General arguments need independent review.')
