from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from hashlib import sha256
import json,sys,subprocess
from html.parser import HTMLParser
from urllib.parse import unquote
from tempfile import TemporaryDirectory
ROOT=Path(__file__).resolve().parent
out=ROOT/'quantum-general-local-20261227.zip'
files=['README.md', 'general.md', 'growth.md', 'even/proof.md', 'phase/proof.md', 'branch.py', 'branch_second.py', 'neutral.py', 'crosscheck.py', 'small.py', 'even/check.py', 'phase/check.py', 'even/points.json', 'checks.json', 'verify.py', 'proofs.html', 'base/README.md', 'base/SHA256.json', 'base/check_curve.py', 'base/check_log.py', 'base/check_main.py', 'base/checks.json', 'base/count.md', 'base/finite.md', 'base/finite.py', 'base/finite_log.json', 'base/local/check.py', 'base/local/construction.md', 'base/local/equality.md', 'base/local/equality_check.py', 'base/local/lift.md', 'base/local/lift_check.py', 'base/local/proof.md', 'base/local/uniform.md', 'base/log.md', 'base/main.md', 'base/nodes.md', 'base/packing/check.py', 'base/packing/proof.md', 'base/points.json', 'base/prior/check_link.py', 'base/prior/coverage.py', 'base/prior/linked.md', 'base/prior/moment/check.py', 'base/prior/moment/nodes.py', 'base/prior/moment/proof.md', 'base/prior/pair/check.py', 'base/prior/pair/proof.md', 'base/prior/previous/base/analytic/check.py', 'base/prior/previous/base/analytic/proof.md', 'base/prior/previous/base/bridge.md', 'base/prior/previous/base/check_bridge.py', 'base/prior/previous/base/check_gap.py', 'base/prior/previous/base/count.md', 'base/prior/previous/base/gap.md', 'base/prior/previous/base/linear/check.py', 'base/prior/previous/base/linear/proof.md', 'base/prior/previous/base/prior/check_ratio.py', 'base/prior/previous/base/prior/dyadic.md', 'base/prior/previous/base/prior/exponential.md', 'base/prior/previous/base/prior/layers.md', 'base/prior/previous/base/prior/local.md', 'base/prior/previous/base/prior/moments.md', 'base/prior/previous/base/prior/monotone.md', 'base/prior/previous/base/prior/ratio.md', 'base/prior/previous/base/prior/rotation.md', 'base/prior/previous/base/valuation/check.py', 'base/prior/previous/base/valuation/proof.md', 'base/prior/previous/check_cubes.py', 'base/prior/previous/cubes.md', 'base/prior/previous/height/check.py', 'base/prior/previous/height/proof.md', 'base/prior/previous/invariant/check.py', 'base/prior/previous/invariant/proof.md', 'base/prior/previous/local/check.py', 'base/prior/previous/local/proof.md', 'base/prior/previous/screen.py', 'base/prior/tree/check.py', 'base/prior/tree/proof.md', 'base/proofs.html', 'base/ratio.md', 'base/real.md', 'base/second/check.py', 'base/second/proof.md', 'base/spacing/check.py', 'base/spacing/proof.md', 'base/tail.md', 'base/verify.py']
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
