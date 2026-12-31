"""Offline reproducibility checks. Use Python 3.10+ with assertions enabled."""
from pathlib import Path
from hashlib import sha256
import sys
import subprocess

ROOT = Path(__file__).resolve().parent
FILES = ["README.md","review.md","search.tex","search.pdf","lookup.py","lengths.csv","budgets.csv","detection.py","detection.json","contacts.py","contacts.json","constants.py","examples.py","new_examples.json","check.py","three.py","bernstein.py","controls.py","verify.py"]
if __name__=='__main__':
    if not __debug__ or sys.version_info<(3,10):
        raise SystemExit('Require Python 3.10+ and assertions.')
    lines = (ROOT/'SHA256SUMS.txt').read_text('ascii').splitlines()
    assert len(lines)==len(FILES)
    for name, row in zip(FILES,lines):
        expected, member=row.split('  ')
        assert name==member
        assert sha256((ROOT/name).read_bytes()).hexdigest()==expected,name
    print('PASS. File digests',len(FILES),flush=True)
    for script in ['detection.py','contacts.py','three.py','constants.py','check.py','examples.py','lookup.py','controls.py']:
        subprocess.run([sys.executable,'-I','-S','-B','-X','utf8',script],cwd=ROOT,check=True)
    import csv,re
    # Compare both parts of the printed theorem directly to the certified rows.
    with (ROOT/'budgets.csv').open(newline='',encoding='ascii') as f:
        rows=list(csv.DictReader(f))
    source=(ROOT/'search.tex').read_text(encoding='utf-8')
    raw=source.split(r'\midrule',1)[1].split(r'\bottomrule',1)[0].strip()
    limits=[]
    for j,line in enumerate(raw.splitlines()):
        label,*ns=line.strip().rstrip('\\').split('&')
        assert label.strip()=='$%d$--$%d$'%(8*j+1,8*j+8)
        assert len(ns)==8
        limits.extend(map(int,ns))
    assert limits==[1]+[int(row['last_n']) for row in rows[:127]]
    exceptions=source.split(r'\mathcal E=\{',1)[1].split(r'\}',1)[0]
    E=list(map(int,exceptions.split(',')))
    assert E==[int(row['budget']) for row in rows[:127] if row['extra_n']=='']
    assert len(E)==15 and len(rows)==134
    import runpy
    from fractions import Fraction as F
    cases=runpy.run_path(str(ROOT/'examples.py'))['cases'](ROOT)
    printed=source.split(r'\label{sec:examples}',1)[1].split(r'\midrule',1)[1].split(r'\bottomrule',1)[0].strip().splitlines()
    assert len(printed)==len(cases)==7
    labels={'interpolation':'Interpolation','uniform':'Uniform upper bound',
            'amplitude':'Amplitude construction','half':'Half-position bound'}
    for line,(t,l,h,n,cost,method) in zip(printed,cases):
        vals=[x.strip() for x in line.strip().rstrip('\\').split('&')]
        assert list(map(F,vals[:5]))==[t,F(l,1000),F(h,1000),n,cost]
        assert vals[5]==labels[method]
    assert '117 gaps and 12150 equalities' in source and '12268' in source
    table=runpy.run_path(str(ROOT/'lookup.py'))['derive'](ROOT)['lengths.csv'][1:]
    for row,nxt in zip(table,table[1:]):
        assert row[1]<=row[2]<=min(nxt[1],row[1]+1)
    assert table[-1][1]==table[-1][2]==135
    print('PASS. D(n) <= S(n) <= D(n+1) on the finite table.')
    print('PASS. All printed thresholds and exceptions agree with the certified table.')
    print('PASS. Offline checks complete. The analytical steps also need human review.')
