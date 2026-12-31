"""Offline reproducibility check for the fixed cap supplement. Python 3.10+."""
import hashlib
import argparse
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT=Path(__file__).resolve().parent
FILES=["README.md","plan.md","fixed.tex","fixed.pdf","fixed_cap.py","edges.csv","sharpen.py","verify.py","query.py"]

def verify(quick):
    if sys.version_info<(3,10) or not __debug__:
        raise SystemExit('Require Python 3.10+ with assertions enabled.')
    manifest=(ROOT/'SHA256SUMS.txt').read_text('ascii').splitlines()
    members=FILES+['VI/SHA256SUMS.txt']
    assert len(manifest)==len(members)
    for name,row in zip(members,manifest):
        digest,path=row.split('  ')
        assert path==name and hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    def run(folder,*args):
        subprocess.run([sys.executable,'-I','-S','-B','-X','utf8',*args],cwd=folder,check=True)
    run(ROOT,'sharpen.py')
    run(ROOT,'query.py','--test')
    if quick:
        run(ROOT/'VI','verify.py','--new-only')
        print('PASS. Only the local margins, thirteen cases and VI quick checks ran.')
        return
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs=[pool.submit(run,ROOT,'fixed_cap.py'),pool.submit(run,ROOT,'fixed_cap.py','--direct'),
              pool.submit(run,ROOT/'VI','verify.py')]
        for j in jobs:
            j.result()
    print('PASS. Both fixed-cap scans, the refinement, and the numerical checks in I-VI.')
    print('All analytical arguments remain subject to independent mathematical review.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--quick',action='store_true',help='Skip all full scans and I-V.')
    verify(p.parse_args().quick)
