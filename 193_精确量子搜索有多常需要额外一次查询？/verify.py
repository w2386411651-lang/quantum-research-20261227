"""Check the distributed archive after extraction with Python 3.10+."""
import sys
import subprocess
from hashlib import sha256
from pathlib import Path

ROOT=Path(__file__).resolve().parent
FILES=["README.md","review.md","frequency.tex","frequency.pdf","fixed.py","quadrature.py","enclose.py","curve.py","estimates.py","boundary.py","calculator.html","finite.py","calculator-test.js","verify.py"]

if __name__=='__main__':
    if sys.version_info<(3,10) or not __debug__:
        raise SystemExit("Python 3.10+ with assertions required.")
    items=FILES+['base/SHA256SUMS.txt']
    lines=(ROOT/"SHA256SUMS.txt").read_text("ascii").splitlines()
    assert len(lines)==len(items)
    for row,file in zip(lines,items):
        h,path=row.split("  ")
        assert path==file
        assert sha256((ROOT/file).read_bytes()).hexdigest()==h,file
    print("PASS. Main digests and nested manifest.",flush=True)
    cmd=[sys.executable,"-I","-S","-B","-X","utf8"]
    subprocess.run(cmd+["verify.py"],cwd=ROOT/"base",check=True)
    for file in ("enclose.py","curve.py","estimates.py","finite.py"):
        launch="import runpy,sys; sys.path.insert(0,'.'); runpy.run_path("+repr(file)+",run_name='__main__')"
        subprocess.run(cmd+["-c",launch],cwd=ROOT,check=True)
    print("PASS. Numeric certificates complete. Analytical arguments still require review.")
