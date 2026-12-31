"""Offline reproducibility checks. Use Python 3.10+ with assertions enabled."""
from pathlib import Path
from hashlib import sha256
import sys
import subprocess

ROOT = Path(__file__).resolve().parent
FILES = ["README.md","review.md","singleton.tex","singleton.pdf","exact.py","fast.py","width.py","scan.py","bounds.py","check.py","verify.py"]
if __name__=='__main__':
    if not __debug__ or sys.version_info<(3,10):
        raise SystemExit('Require Python 3.10+ and assertions.')
    lines = (ROOT/'SHA256SUMS.txt').read_text('ascii').splitlines()
    assert len(lines)==len(FILES)
    for name, row in zip(FILES,lines):
        expected, member=row.split('  ')
        assert name==member
        assert sha256((ROOT/name).read_bytes()).hexdigest()==expected,name
    print('PASS. Eleven file digests.', flush=True)
    for script in ['exact.py','width.py','scan.py','bounds.py','check.py']:
        subprocess.run([sys.executable,'-I','-S','-B','-X','utf8',script],cwd=ROOT,check=True)
    print('PASS. Five finite checks. The general proof requires separate review.')
