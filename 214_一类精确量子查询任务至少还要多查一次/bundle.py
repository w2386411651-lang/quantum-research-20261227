from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from hashlib import sha256
import json,sys,subprocess
from html.parser import HTMLParser
from urllib.parse import unquote
from tempfile import TemporaryDirectory
ROOT=Path(__file__).resolve().parent
out=ROOT/'quantum-dyadic-bound-local-20261227.zip'
files=['README.md', 'main.md', 'real.md', 'local/proof.md', 'local/equality.md', 'local/uniform.md', 'local/lift.md', 'local/construction.md', 'finite.md', 'second/proof.md', 'ratio.md', 'tail.md', 'nodes.md', 'count.md', 'spacing/proof.md', 'log.md', 'packing/proof.md', 'prior/linked.md', 'prior/pair/proof.md', 'prior/tree/proof.md', 'prior/moment/proof.md', 'prior/previous/cubes.md', 'prior/previous/local/proof.md', 'prior/previous/height/proof.md', 'prior/previous/invariant/proof.md', 'prior/previous/base/count.md', 'prior/previous/base/bridge.md', 'prior/previous/base/gap.md', 'prior/previous/base/analytic/proof.md', 'prior/previous/base/valuation/proof.md', 'prior/previous/base/linear/proof.md', 'prior/previous/base/prior/monotone.md', 'prior/previous/base/prior/moments.md', 'prior/previous/base/prior/dyadic.md', 'prior/previous/base/prior/local.md', 'prior/previous/base/prior/exponential.md', 'prior/previous/base/prior/ratio.md', 'prior/previous/base/prior/layers.md', 'prior/previous/base/prior/rotation.md', 'check_curve.py', 'check_log.py', 'spacing/check.py', 'packing/check.py', 'local/check.py', 'prior/coverage.py', 'prior/check_link.py', 'prior/pair/check.py', 'prior/tree/check.py', 'prior/moment/check.py', 'prior/previous/check_cubes.py', 'prior/previous/screen.py', 'prior/previous/local/check.py', 'prior/previous/height/check.py', 'prior/previous/invariant/check.py', 'prior/previous/base/check_gap.py', 'prior/previous/base/valuation/check.py', 'prior/previous/base/analytic/check.py', 'prior/previous/base/linear/check.py', 'prior/previous/base/prior/check_ratio.py', 'prior/previous/base/check_bridge.py', 'finite.py', 'second/check.py', 'local/equality_check.py', 'local/lift_check.py', 'check_main.py', 'prior/moment/nodes.py', 'checks.json', 'verify.py', 'proofs.html', 'points.json', 'finite_log.json']
class Check(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links=set();self.ids=set()
    def handle_starttag(self,tag,attrs):
        assert tag not in ['script','iframe','embed','object']
        a=dict(attrs)
        if 'id' in a:self.ids.add(a['id'])
        if 'href' in a:self.links.add(unquote(a['href']))
if __name__=='__main__':
    assert __debug__
    h=Check()
    h.feed((ROOT/'proofs.html').read_text(encoding='utf8'))
    for link in h.links:
        assert '://' not in link,link
        if link.startswith('#'):assert link[1:] in h.ids
        else:assert link in files+['SHA256.json'],link
    for name in files:
        if name.endswith('.pdf'):continue
        s=(ROOT/name).read_text(encoding='utf-8')
        for token in ['D:/','D:\\','C:/Users','C:\\Users','@gmail','@mit.edu','@lnu.se','@keele.ac.uk','unity0.','23864\\','ghp_','github_pat_','sk-proj-','PRIVATE KEY','EQMATH','katex-error']:
            assert token not in s,(token,name)
    sha={name:sha256((ROOT/name).read_bytes()).hexdigest() for name in sorted(files)}
    (ROOT/'SHA256.json').write_text(json.dumps(sha,indent=2)+'\n',encoding='utf-8')
    with ZipFile(out,'w',ZIP_DEFLATED,compresslevel=9) as z:
        for f in sorted(files+['SHA256.json']):z.write(ROOT/f,f)
    print('Packaged',len(files)+1,'files. Checked',len(h.links),'distinct HTML links.',flush=True)
    with TemporaryDirectory(dir=ROOT) as tmp:
        with ZipFile(out) as z:
            assert z.testzip() is None
            z.extractall(tmp)
        proc=subprocess.run([sys.executable,'-I','-X','utf8','-B','verify.py'],cwd=tmp,check=True,
                            stdout=subprocess.PIPE,encoding='utf-8')
        print(proc.stdout)
    info={'name':out.name,'sha256':sha256(out.read_bytes()).hexdigest(),'bytes':out.stat().st_size,
          'html_links':len(h.links),'replay':proc.stdout.splitlines()}
    (ROOT/'bundle-receipt.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf-8')
    print(info['sha256'])
