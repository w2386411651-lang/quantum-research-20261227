"""Offline archive integrity and finite arithmetic verification."""
from pathlib import Path
from hashlib import sha256
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def main():
    if sys.version_info<(3,10) or not __debug__:
        raise SystemExit("Use Python 3.10+ with assertions enabled.")
    if sys.argv[1:] not in ([],['--full']):
        raise SystemExit("Usage: python -B verify.py")
    previous = ROOT.joinpath(*(['base']*13))
    permitted = {ROOT.joinpath(*(['base']*k)) for k in range(14)}
    permitted.update([previous/'pair',previous/'pair'/'base'])
    seen=set()
    for line in (ROOT/'SHA256SUMS.txt').read_text('ascii').splitlines():
        checksum,name=line.split('  ')
        dest=(ROOT/name).resolve()
        assert dest.parent in permitted and name not in seen
        assert sha256(dest.read_bytes()).hexdigest()==checksum,name
        seen.add(name)
    assert len(seen)==307 and set(["README.md","quantum-boundary.pdf","main.md","degree.md","input.md","channels.md","reflect.md","profile.md","topband.md","endpoint.md","hermite.md","infinite.md","consequences.md","grid.md","distribution.md","sources.md","critical_test.py","coupling_test.py","verify.py"]+['base/verify.py'])<=seen
    print("PASS. Verified",len(seen),"file checksums.",flush=True)
    for folder, script in [(ROOT, 'critical_test.py'), (ROOT, 'coupling_test.py'), (ROOT/'base', 'verify.py')]:
        subprocess.run([sys.executable,'-I','-S','-B','-X','utf8',script],cwd=folder,check=True)
    print("PASS. Sixteen local reports and all finite checks.")

if __name__=='__main__':
    main()
