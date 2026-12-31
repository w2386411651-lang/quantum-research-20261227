"""Offline reproducibility checks. Use Python 3.10+ with assertions enabled."""
from pathlib import Path
from hashlib import sha256
import sys
import subprocess

ROOT = Path(__file__).resolve().parent
FILES = ["README.md","review.md","sparse.tex","sparse.pdf","certificates.py","sparse.json","five.py","constants.py","generate.py","lookup.py","lengths.csv","verify.py"]
if __name__=='__main__':
    if not __debug__ or sys.version_info<(3,10):
        raise SystemExit('Require Python 3.10+ and assertions.')
    lines = (ROOT/'SHA256SUMS.txt').read_text('ascii').splitlines()
    assert len(lines)==len(FILES)
    for name, row in zip(FILES,lines):
        expected, member=row.split('  ')
        assert name==member
        assert sha256((ROOT/name).read_bytes()).hexdigest()==expected,name
    print('PASS. Twelve file digests.', flush=True)
    for script in ['five.py','constants.py','lookup.py','certificates.py']:
        subprocess.run([sys.executable,'-I','-S','-B','-X','utf8',script],cwd=ROOT,check=True)
    import csv,runpy
    api=runpy.run_path(str(ROOT/'lookup.py'))
    with (ROOT/'lengths.csv').open(newline='',encoding='ascii') as f:
        rows=list(csv.reader(f))
    assert len(rows)==11029 and rows[0]==['n','detection','search_lower','search_upper','certificate']
    for n,line in enumerate(rows[1:],2):
        d,u,k=api['lookup'](n)
        assert line==list(map(str,[n,d,d,u,k]))
    print('PASS. All 11028 CSV rows. The general proof requires separate review.')
