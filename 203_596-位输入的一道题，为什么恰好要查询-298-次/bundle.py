from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from hashlib import sha256
import json,sys,subprocess
from html.parser import HTMLParser
from urllib.parse import unquote
from tempfile import TemporaryDirectory
ROOT=Path(__file__).resolve().parent
out=ROOT/'quantum-class-local-20261227.zip'
files=['README.md', 'allbits/example.md', 'class.md', 'entry.md', 'chain/proof.md', 'allbits/proof.md', 'allbits/upper.md', 'solver/proof.md', 'synthesis/proof.md', 'order/proof.md', 'order/prior/compression.md', 'order/prior/switch.md', 'order/accept/proof.md', 'order/restore/proof.md', 'order/holes/three.md', 'order/holes/two.md', 'order/restore/period.md', 'order/restore/gaps.md', 'order/prior/boundary.md', 'scope/proof.md', 'order/prior/chain/proof.md', 'order/prior/chain/tighter.md', 'order/prior/chain/screen.md', 'allbits/check.py', 'order/accept/verify.py', 'order/holes/verify.py', 'order/restore/period_check.py', 'order/restore/verify.py', 'order/restore/gaps.py', 'chain/check.py', 'scope/check.py', 'synthesis/test_synth.py', 'order/prior/chain/tighter.py', 'order/prior/chain/screen.py', 'order/prior/chain/second.py', 'order/prior/chain/six.py', 'order/prior/chain/check.py', 'allbits/upper.py', 'solver/check.py', 'allbits/example.py', 'checks.json', 'verify.py', 'proofs.html', 'solver/tables.py', 'synthesis/synth.py', 'synthesis/four.py', 'prior/README.md', 'prior/SHA256.json', 'prior/checks.json', 'prior/edge.md', 'prior/edge_check.py', 'prior/geometry/check.py', 'prior/geometry/proof.md', 'prior/integral/check.py', 'prior/integral/proof.md', 'prior/joint.md', 'prior/joint_check.py', 'prior/prior/README.md', 'prior/prior/SHA256.json', 'prior/prior/checks.json', 'prior/prior/curve/direct.py', 'prior/prior/extra/check.py', 'prior/prior/extra/proof.md', 'prior/prior/osculate.py', 'prior/prior/prior/README.md', 'prior/prior/prior/SHA256.json', 'prior/prior/prior/checks.json', 'prior/prior/prior/constant.md', 'prior/prior/prior/count_check.py', 'prior/prior/prior/degree.md', 'prior/prior/prior/density.md', 'prior/prior/prior/numeric/check.py', 'prior/prior/prior/numeric/proof.md', 'prior/prior/prior/other/check.py', 'prior/prior/prior/other/proof.md', 'prior/prior/prior/power/check.py', 'prior/prior/prior/power/proof.md', 'prior/prior/prior/prior/README.md', 'prior/prior/prior/prior/SHA256.json', 'prior/prior/prior/prior/base/README.md', 'prior/prior/prior/prior/base/SHA256.json', 'prior/prior/prior/prior/base/check_curve.py', 'prior/prior/prior/prior/base/check_log.py', 'prior/prior/prior/prior/base/check_main.py', 'prior/prior/prior/prior/base/checks.json', 'prior/prior/prior/prior/base/count.md', 'prior/prior/prior/prior/base/finite.md', 'prior/prior/prior/prior/base/finite.py', 'prior/prior/prior/prior/base/finite_log.json', 'prior/prior/prior/prior/base/local/check.py', 'prior/prior/prior/prior/base/local/construction.md', 'prior/prior/prior/prior/base/local/equality.md', 'prior/prior/prior/prior/base/local/equality_check.py', 'prior/prior/prior/prior/base/local/lift.md', 'prior/prior/prior/prior/base/local/lift_check.py', 'prior/prior/prior/prior/base/local/proof.md', 'prior/prior/prior/prior/base/local/uniform.md', 'prior/prior/prior/prior/base/log.md', 'prior/prior/prior/prior/base/main.md', 'prior/prior/prior/prior/base/nodes.md', 'prior/prior/prior/prior/base/packing/check.py', 'prior/prior/prior/prior/base/packing/proof.md', 'prior/prior/prior/prior/base/points.json', 'prior/prior/prior/prior/base/prior/check_link.py', 'prior/prior/prior/prior/base/prior/coverage.py', 'prior/prior/prior/prior/base/prior/linked.md', 'prior/prior/prior/prior/base/prior/moment/check.py', 'prior/prior/prior/prior/base/prior/moment/nodes.py', 'prior/prior/prior/prior/base/prior/moment/proof.md', 'prior/prior/prior/prior/base/prior/pair/check.py', 'prior/prior/prior/prior/base/prior/pair/proof.md', 'prior/prior/prior/prior/base/prior/previous/base/analytic/check.py', 'prior/prior/prior/prior/base/prior/previous/base/analytic/proof.md', 'prior/prior/prior/prior/base/prior/previous/base/bridge.md', 'prior/prior/prior/prior/base/prior/previous/base/check_bridge.py', 'prior/prior/prior/prior/base/prior/previous/base/check_gap.py', 'prior/prior/prior/prior/base/prior/previous/base/count.md', 'prior/prior/prior/prior/base/prior/previous/base/gap.md', 'prior/prior/prior/prior/base/prior/previous/base/linear/check.py', 'prior/prior/prior/prior/base/prior/previous/base/linear/proof.md', 'prior/prior/prior/prior/base/prior/previous/base/prior/check_ratio.py', 'prior/prior/prior/prior/base/prior/previous/base/prior/dyadic.md', 'prior/prior/prior/prior/base/prior/previous/base/prior/exponential.md', 'prior/prior/prior/prior/base/prior/previous/base/prior/layers.md', 'prior/prior/prior/prior/base/prior/previous/base/prior/local.md', 'prior/prior/prior/prior/base/prior/previous/base/prior/moments.md', 'prior/prior/prior/prior/base/prior/previous/base/prior/monotone.md', 'prior/prior/prior/prior/base/prior/previous/base/prior/ratio.md', 'prior/prior/prior/prior/base/prior/previous/base/prior/rotation.md', 'prior/prior/prior/prior/base/prior/previous/base/valuation/check.py', 'prior/prior/prior/prior/base/prior/previous/base/valuation/proof.md', 'prior/prior/prior/prior/base/prior/previous/check_cubes.py', 'prior/prior/prior/prior/base/prior/previous/cubes.md', 'prior/prior/prior/prior/base/prior/previous/height/check.py', 'prior/prior/prior/prior/base/prior/previous/height/proof.md', 'prior/prior/prior/prior/base/prior/previous/invariant/check.py', 'prior/prior/prior/prior/base/prior/previous/invariant/proof.md', 'prior/prior/prior/prior/base/prior/previous/local/check.py', 'prior/prior/prior/prior/base/prior/previous/local/proof.md', 'prior/prior/prior/prior/base/prior/previous/screen.py', 'prior/prior/prior/prior/base/prior/tree/check.py', 'prior/prior/prior/prior/base/prior/tree/proof.md', 'prior/prior/prior/prior/base/proofs.html', 'prior/prior/prior/prior/base/ratio.md', 'prior/prior/prior/prior/base/real.md', 'prior/prior/prior/prior/base/second/check.py', 'prior/prior/prior/prior/base/second/proof.md', 'prior/prior/prior/prior/base/spacing/check.py', 'prior/prior/prior/prior/base/spacing/proof.md', 'prior/prior/prior/prior/base/tail.md', 'prior/prior/prior/prior/base/verify.py', 'prior/prior/prior/prior/branch.py', 'prior/prior/prior/prior/branch_second.py', 'prior/prior/prior/prior/checks.json', 'prior/prior/prior/prior/crosscheck.py', 'prior/prior/prior/prior/even/check.py', 'prior/prior/prior/prior/even/points.json', 'prior/prior/prior/prior/even/proof.md', 'prior/prior/prior/prior/general.md', 'prior/prior/prior/prior/growth.md', 'prior/prior/prior/prior/neutral.py', 'prior/prior/prior/prior/phase/check.py', 'prior/prior/prior/prior/phase/proof.md', 'prior/prior/prior/prior/proofs.html', 'prior/prior/prior/prior/small.py', 'prior/prior/prior/prior/verify.py', 'prior/prior/prior/proofs.html', 'prior/prior/prior/sign/check.py', 'prior/prior/prior/sign/proof.md', 'prior/prior/prior/transfer/check.py', 'prior/prior/prior/transfer/proof.md', 'prior/prior/prior/verify.py', 'prior/prior/proofs.html', 'prior/prior/slope.md', 'prior/prior/surface.md', 'prior/prior/surface_check.py', 'prior/prior/verify.py', 'prior/proofs.html', 'prior/second/check.py', 'prior/second/proof.md', 'prior/verify.py']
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
