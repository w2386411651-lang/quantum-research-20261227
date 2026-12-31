"""Validate the full three-draft package with Python 3.10 or later."""
from pathlib import Path
from hashlib import sha256
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
FILES=["README.md","review.md","second.tex","second.pdf","identities.py","limits.py","verify.py"]

if __name__=='__main__':
    if sys.version_info<(3,10) or not __debug__:
        raise SystemExit('Require Python 3.10+ with assertions enabled.')
    lines=(ROOT/'SHA256SUMS.txt').read_text('ascii').splitlines()
    members=FILES+['first/SHA256SUMS.txt']
    assert len(lines)==len(members)
    for row,member in zip(lines,members):
        digest,name=row.split('  ')
        assert name==member and sha256((ROOT/name).read_bytes()).hexdigest()==digest,member
    print('PASS. File digests and nested manifest.',flush=True)
    source=(ROOT/'second.tex').read_text('utf-8')
    base=(ROOT/'first'/'base'/'search.tex').read_text('utf-8')
    assert 'V(0)-aV(1)+bV(2)' in base and 'A_0-aA_1+bA_2' in base
    assert 'X(0)-a_H X(1)+b_H X(2)' in source
    assert r'U_A=-a_H\mathcal A_1+b_H\mathcal A_2' in source
    assert r'U_B=-a_H\mathcal B_1+2b_H\mathcal B_2' in source
    assert r'\sum e_i\mathcal C(z_i)=2b_H\mathcal C_2' in source
    print("PASS. Interpolation signs in drafts I and III.",flush=True)
    cmd=[sys.executable,'-I','-S','-B','-X','utf8']
    for folder,file in [(ROOT,'identities.py'),(ROOT/'first','verify.py'),(ROOT,'limits.py')]:
        subprocess.run(cmd+[file],cwd=folder,check=True)
    print("PASS. All three sets of numerical checks complete. Analytical arguments need independent review.")
