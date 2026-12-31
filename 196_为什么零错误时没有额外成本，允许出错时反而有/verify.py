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
        assert prev['audit614.py']['minimum']==28
        return cmd,dict(suites=len(prev),cases=1788,bits614=28)
    if name=='limit/check.py':
        rows=txt.splitlines()
        assert [row.split(' < ')[1] for row in rows]==['sigma']*6
        assert rows[0]=='d=0, 1.54071710 < sigma < 1.54071711'
        assert rows[-1]=='d=1/9, 0.94117009 < sigma < 0.94117010'
        for row in rows:
            d,interval=row.split(', ')
            l,h=map(Decimal,interval.split(' < sigma < '))
            assert h-l==Decimal('0.00000001')
            assert ('|$'+d[2:]+f'$|{l}|{h}|') in (ROOT/'limit/proof.md').read_text('utf8').replace(' ','')
        return cmd,rows
    if name=='nine.py':
        rows=txt.splitlines()
        assert len(rows)==4
        assert rows[0]=='3 0.54132211 0.54132212 0.51663070 0.51663071'
        assert [t.split()[0] for t in rows]==['3','6','8','12']
        for row in rows:
            num,l,h,u,v=row.split()
            assert Decimal(h)-Decimal(l)==Decimal(v)-Decimal(u)==Decimal('0.00000001')
            assert f'|{u}|{l}|' in (ROOT/'extension.md').read_text('utf8').replace(' ','')
        return cmd,rows
    d=json.loads(txt)
    if name=='example/check.py':
        assert d['leaves']==225 and len(d['rows'])==27 and d['denominator']==10**45
        assert d['rows'][-1]['lo']==34214411524400277374038352211884210703
        source=(ROOT/'example/proof.md').read_text('utf8').replace(' ','')
        for q,row in enumerate(d['rows'],1):
            assert row['q']==q
            def show(key):
                value=row[key]
                return '0' if not value else '0.'+str(value//10**33).zfill(12)
            assert f"|{q}|{show('lo')}|{show('single_lo')}|" in source
            assert row['hi']==row['lo']+1
        return cmd,{'q':27, 'leaves':225, 'denominator':10**45,'last':d['rows'][-1]}
    if name=='lookup.py':
        assert d['split_after']==13 and d['moment_sets']==156 and d['moments']==2756
        assert d['lookups']['1/3']==10 and d['lookups']['1%']==25
        return cmd,d
    if name=='bias/check.py':
        assert d==dict(rows=24,max_lip_ppb=999865620,max_error_units_1e52=4,
           scale=10**30,loss27=255177807117121120581529354,loss26=631784171862303775011935706011)
        return cmd,d
    raise ValueError(name)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('requires assertions')
    for f,checksum in json.loads((ROOT/'SHA256.json').read_bytes()).items():
        path=(ROOT/f).resolve()
        if ROOT not in path.parents or sha256(path.read_bytes()).hexdigest()!=checksum:
            raise ValueError('file mismatch: '+f)
    tasks=['limit/check.py','nine.py','example/check.py','lookup.py --check','bias/check.py']
    if '--new-only' not in sys.argv:
        tasks.insert(0,'prior/verify.py')
    with ThreadPoolExecutor(max_workers=2) as pool:
        results=dict(pool.map(run,tasks))
    print(json.dumps(results,ensure_ascii=False,indent=2))
    print('OK: finite certificates only. General arguments need independent review.')
