"""Offline reproducibility check for all five drafts. Python 3.10+."""
import hashlib
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT=Path(__file__).resolve().parent
FILES=["README.md","runs.tex","runs.pdf","runs.py","runs.csv","runs.html","verify.py"]

def verify():
    if sys.version_info<(3,10) or not __debug__:
        raise SystemExit('Require Python 3.10+ with assertions enabled.')
    manifest=(ROOT/'SHA256SUMS.txt').read_text('ascii').splitlines()
    members=FILES+['prior/SHA256SUMS.txt']
    assert len(manifest)==len(members)
    for name,row in zip(members,manifest):
        digest,path=row.split('  ')
        assert path==name and hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    html=(ROOT/'runs.html').read_text('utf-8')
    old=(ROOT/'prior'/'calculator.html').read_text('utf-8')
    calc=old.split('<script>')[1].split('// extra ')[0]
    assert len(calc)>2000 and calc in html
    assert (ROOT/'runs.csv').read_text('ascii').rstrip() in html
    for link in re.findall(r'href="([^"]+)"',html):
        assert link in ('runs.pdf','runs.csv','prior/calculator.html') and (ROOT/link).is_file()
    print('PASS. File digests, embedded CSV, plot calculator and links.',flush=True)
    def run(folder,script):
        subprocess.run([sys.executable,'-I','-S','-B','-X','utf8',script],cwd=folder,check=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        tasks=[pool.submit(run,ROOT/'prior','verify.py'),pool.submit(run,ROOT,'runs.py')]
        for task in tasks:
            task.result()
    print('PASS. All five sets of numerical checks. Analytical arguments require independent review.')

if __name__=='__main__':
    verify()
