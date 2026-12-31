"""Local replay. Python 3.12, only standard-library imports."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,subprocess,json,sys
root=Path(__file__).resolve().parent
def run(pair):
    cmd,expected=pair
    p,*args=cmd.split(' ')
    f=root/p
    if expected.startswith('@'):
        expected=(root/expected[1:]).read_text('utf8').strip()
    actual=subprocess.run([sys.executable,'-I','-B','-X','utf8',f.name]+args,
                          cwd=f.parent,capture_output=True,encoding='utf8')
    if actual.returncode:raise RuntimeError(actual.stderr)
    if actual.stdout.strip()!=expected:raise ValueError('output mismatch: '+cmd)
    return 'OK '+cmd

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    manifest=json.loads((root/'SHA256.json').read_text('utf8'))
    for name,stamp in manifest.items():
        f=(root/name).resolve()
        if root not in f.parents or hashlib.sha256(f.read_bytes()).hexdigest()!=stamp:
            raise ValueError('file changed: '+name)
    print('File hashes checked:',len(manifest),flush=True)
    records=json.loads((root/'checks.json').read_text('utf8'))
    assert len(records)==43
    with ThreadPoolExecutor(max_workers=4) as pool:
        for line in pool.map(run,records.items()):
            print(line,flush=True)
    print('All finite runs agree. General mathematical claims need independent review.')
