"""Check four linked working papers. Only Python 3.10+ standard library."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import re
import runpy
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
FILES=["README.md","review.md","effective.tex","effective.pdf","motion.py","checks.py","grid144.py","panels96.py","digits.py","effective.py","sweep.py","direct.py","calculator.html","calculator-test.js","verify.py"]
CMD=[sys.executable,'-I','-S','-B','-X','utf8']


def manifest():
    rows=(ROOT/'SHA256SUMS.txt').read_text('ascii').splitlines()
    files=FILES+['proofs/SHA256SUMS.txt']
    assert len(rows)==len(files)
    for row,dest in zip(rows,files):
        digest,name=row.split('  ')
        assert name==dest and sha256((ROOT/name).read_bytes()).hexdigest()==digest,dest
    print('PASS. File digests and nested manifest.',flush=True)


def earlier(E):
    p=subprocess.run(CMD+['verify.py'],cwd=ROOT/'proofs',stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT,encoding='utf-8')
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    def bounds(name,lo,hi):
        match=re.search(r'(?m)^'+name+r' \[(-?[\d.]+),(-?[\d.]+)\]',p.stdout)
        assert match is not None,(name,p.stdout[-2000:])
        a,b=map(F,match.groups())
        assert lo<a<=b<hi,(name,a,b,lo,hi)
        print(match.group(),flush=True)
    bounds('critical',F(E['ETA'],E['UNIT']),F(E['ETA']+1,E['UNIT']))
    bounds('k1',F('-.205'),F('-.204'))
    assert 'PASS. All three sets' in p.stdout
    print('PASS. Drafts I-III and intervals for eta_* and kappa_1.',flush=True)


def compute(file):
    launcher=("import runpy,sys;sys.path.insert(0,'.');"
              "runpy.run_path("+repr(file)+",run_name='__main__')")
    p=subprocess.run(CMD+['-c',launcher],cwd=ROOT,stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT,encoding='utf-8')
    print(file+'\n'+p.stdout,flush=True)
    p.check_returncode()


def endpoints(E):
    endpoint,costs=E['endpoint'],E['costs']
    def digest(ts,previous):
        count=0
        h=sha256()
        for t in ts:
            n,tag=endpoint(t)
            assert tag in ('extra','equal') and n>previous,(t,n,tag)
            count+=int(tag=='extra')
            h.update((str(n if tag=='extra' else -n)+'\n').encode('ascii'))
            previous=n
        return previous,count,h.hexdigest()
    first=digest(range(2,1000001),1)
    assert first==(673181949097,833618,
        '211730b3a252423614aa3ebd75146398a31153637d393e3d0eded3765f4e7657')
    sample=digest((1000001+i*(10**8-1000001)//4095 for i in range(4096)),first[0])
    assert sample==(6731819490971136,3419,
        '2e65b6ade43e1d03d2a964a27c57924b17c2e72558c07863d7042294546d9110')
    cap=sample[0]
    for n,d,s in [(2,2,2),(6,3,4),(11201,129,129),(11202,129,130),
                  (11203,130,130),(cap-1,10**8,10**8),(cap,10**8,10**8+1),
                  (cap+1,10**8+1,10**8+1)]:
        assert costs(n)==(d,s)
    assert endpoint(10**60)==(None,'rounding')
    for invalid in (1,0,-50,4.2,True,'5'):
        for fn in (costs,endpoint):
            try:
                fn(invalid)
            except ValueError:
                continue
            raise AssertionError((fn,invalid))
    print('PASS. Exact endpoints through t=1000000, two digests and boundary cases.',flush=True)


if __name__=='__main__':
    if sys.version_info<(3,10) or not __debug__:
        raise SystemExit('Require Python 3.10+ with assertions enabled.')
    manifest()
    E=runpy.run_path(str(ROOT/'effective.py'))
    compute('checks.py')
    compute('motion.py')
    print('Running the earlier proofs, high-precision quadrature and integer counts.',flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs=[pool.submit(earlier,E),pool.submit(compute,'digits.py'),
              pool.submit(endpoints,E),pool.submit(compute,'sweep.py'),
              pool.submit(compute,'direct.py')]
        for job in jobs:
            job.result()
    print('PASS. Numerical checks for all four drafts. Analytical proofs still require independent review.')
