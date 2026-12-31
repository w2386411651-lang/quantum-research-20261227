"""Run all finite certificates for the research pack. Python 3.12 stdlib, offline."""
from pathlib import Path
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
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
        assert len(prev)==7 and prev['prior/verify.py']['cases']==1788
        assert prev['boundary.py']['tested']==1000
        assert len(prev['integers.py']['rows'])==12
        return cmd,dict(suites=len(prev),cases=1788,boundary=1000,integer_pairs=12)
    if name=='cluster/check.py':
        assert txt.splitlines()==[
            'm=2870, 10 odd squares, zero error, q=60, blocks 36',
            'm=5810, 6 active layers, error sin^2(pi/8), q=60, blocks 136']
        return cmd,txt.splitlines()
    d=json.loads(txt)
    if name=='example/check.py':
        assert [r['exact'] for r in d['exact40']]==[7,6,5,9]
        assert [r['lagrange_ceil_1e6'] for r in d['exact40']]==[612148,469431,642129,953531]
        assert [r['gap_at_least'] for r in d['examples'][1]['rows']]==[173,123,53]
        assert d['m_min']==10000
        return cmd,d
    if name=='control/check.py':
        assert [r['steps'] for r in d]==[97,129,161,193]
        assert all(0<Fraction(r['quadratic'])<=Fraction(r['prefix_bound']) for r in d)
        return cmd,d
    if name=='phase/check.py':
        assert [d[k] for k in ('inputs','state_checks','even_cancellations','odd_readout_checks','odd_nonzero')]==[256,1536,768,768,765]
        for i,r in enumerate(d['amplitudes_by_weight'],1):
            assert all(Fraction(x)==(-1)**i*Fraction(y) for x,y in zip(r,reversed(r)))
        return cmd,{k:v for k,v in d.items() if k!='amplitudes_by_weight'}
    if name=='sdp/check.py':
        assert d==dict(ok=True,valid_witnesses=8,rejections=8,arithmetic='rational',solver=False)
        return cmd,d
    if name=='sdp/forty.py':
        assert [(r['q'],r['psd_blocks'],r['rows']) for r in d]==[(7,64,302),(6,84,307),(5,72,348),(9,120,838)]
        assert min(r['margin_ppb'] for r in d)>960000
        return cmd,d
    if name=='sdp/model.py':
        assert d=={'valid':True}
        return cmd,d
    raise ValueError(name)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('requires assertions')
    for f,checksum in json.loads((ROOT/'SHA256.json').read_bytes()).items():
        path=(ROOT/f).resolve()
        if ROOT not in path.parents or sha256(path.read_bytes()).hexdigest()!=checksum:
            raise ValueError('file mismatch: '+f)
    tasks=['cluster/check.py','example/check.py','control/check.py','phase/check.py',
           'sdp/check.py','sdp/forty.py']
    for i in [5,6,7,9]:
        tasks.append(f'sdp/model.py forty-{i}-instance.json --witness forty-{i}-witness.json')
    if '--new-only' not in sys.argv:
        tasks.insert(0,'prior/verify.py')
    with ThreadPoolExecutor(max_workers=2) as pool:
        results=dict(pool.map(run,tasks))
    print(json.dumps(results,ensure_ascii=False,indent=2))
    print('OK: finite certificates only. General arguments need independent review.')
