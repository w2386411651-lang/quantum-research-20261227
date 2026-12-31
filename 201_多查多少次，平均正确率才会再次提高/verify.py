"""Check SHA256 hashes and replay all local tests with Python 3.12 (stdlib)."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from hashlib import sha256
import json
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
def run(command):
    s,*args=command.split()
    p=ROOT/s
    r=subprocess.run([sys.executable,'-I','-B','-X','utf8',p.name,*args],cwd=p.parent,
                     capture_output=True,encoding='utf-8',check=True)
    stdout=r.stdout.strip()
    if command=='tails/check.py':
        assert 'q=134' in stdout and 'q=382' in stdout and 'm=298' in stdout
        result=stdout
    else:
        result=json.loads(stdout)
        if command=='compare/check.py':
            assert result['total']==1788 and result['verified_pairs']==1189
            assert result['bernstein_intervals']==19454 and result['sample_596']==134
            assert result['excess_over_ceiling']=={'0':916,'1':272,'2':1}
        elif command=='central/check.py':
            assert result['exact_cases']==3636 and result['exact_nodes']==185436
            assert len(result['approximate_samples'])==12
        elif command=='law_check.py':
            assert result['m8a']==300 and result['new_certificates']==6
            assert result['angle_and_probability']==2652 and result['tau_596_ceil_times_100']==13294
        elif command=='earlier/plateau.py':
            assert result['plateau']==[134,297] and result['coefficient_checks']==1350
        elif command=='earlier/example.py':
            assert result['pairs']==39501 and result['x_lower_power']==-4252 and result['levels']==597
        elif command=='full/check.py':
            assert result==dict(tables=55,pairs=1210,coefficients=80)
        else:
            assert result['plateau_first_budget']==(134 if result['N']==596 else 166)
    return command,result

def main():
    assert __debug__
    for name in ('SHA256.json','earlier/SHA256.json'):
        path=ROOT/name
        hashes=json.loads(path.read_bytes())
        for f,digest in hashes.items():
            obj=(path.parent/f).resolve()
            if ROOT not in obj.parents or digest!=sha256(obj.read_bytes()).hexdigest():
                raise ValueError('file mismatch: '+f)
    cmds=['earlier/example.py','compare/check.py','law_check.py','tails/check.py',
          'central/check.py','earlier/plateau.py','full/check.py',
          'query.py 596 50','query.py 700 65 --try-certificate']
    with ThreadPoolExecutor(max_workers=3) as pool:
        items=dict(pool.map(run,cmds))
    print(json.dumps(items,ensure_ascii=False,indent=2))
    print('OK: 9 finite checks. The general proofs remain subject to independent review.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    main()
