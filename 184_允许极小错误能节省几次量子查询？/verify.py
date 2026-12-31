"""Offline reproducibility check for all six drafts. Python 3.10+."""
import hashlib
import re
import argparse
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT=Path(__file__).resolve().parent
FILES=["README.md","review.md","plan.md","risk.tex","risk.pdf","bounds.py","bounds.csv","check.py","identities.py","risk.html","verify.py"]

def verify(new_only):
    if sys.version_info<(3,10) or not __debug__:
        raise SystemExit('Require Python 3.10+ with assertions enabled.')
    manifest=(ROOT/'SHA256SUMS.txt').read_text('ascii').splitlines()
    members=FILES+['proofs/SHA256SUMS.txt']
    assert len(manifest)==len(members)
    for name,row in zip(members,manifest):
        digest,path=row.split('  ')
        assert path==name and hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    html=(ROOT/'risk.html').read_text('utf-8')
    assert (ROOT/'bounds.csv').read_text('ascii').rstrip() in html
    assert '2.80052368853360459' in html
    for link in re.findall(r'href="([^"]+)"',html):
        assert link in ('risk.pdf','bounds.csv','review.md') and (ROOT/link).is_file()
    print('PASS. File hashes, embedded CSV and links.',flush=True)
    def run(folder,script):
        subprocess.run([sys.executable,'-I','-S','-B','-X','utf8',script],cwd=folder,check=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        tasks=[pool.submit(run,ROOT,script) for script in ('check.py','identities.py')]
        if not new_only:
            tasks.append(pool.submit(run,ROOT/'proofs','verify.py'))
        for task in tasks:
            task.result()
    print('PASS.', 'Draft VI only.' if new_only else 'All six sets of numerical checks.',
          'Analytical arguments require independent review.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--new-only',action='store_true',help='Skip the five previous check suites.')
    verify(p.parse_args().new_only)
