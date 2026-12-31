"""Private offline checks. Only the standard library is needed."""
from pathlib import Path
import sys
import hashlib
import json
import subprocess

ROOT = Path(__file__).resolve().parent


def run(name):
    p = ROOT/name
    job = subprocess.run([sys.executable, '-I', '-B', '-X', 'utf8', p.name],
                         cwd=p.parent, capture_output=True, encoding='utf8')
    if job.returncode:
        raise RuntimeError(name+'\n'+job.stderr+'\n'+job.stdout)
    if name == 'asym/check.py':
        lines = job.stdout.splitlines()
        return dict(parents=int(lines[0].split()[-1]),
                    phase=float(lines[1].split()[-1]),
                    projected_rotation=float(lines[2].split()[-1]))
    return json.loads(job.stdout)


def verify():
    if not __debug__:
        raise RuntimeError("assertions required")
    manifest = json.loads((ROOT/'SHA256.json').read_bytes())
    for name, digest in manifest.items():
        p = (ROOT/name).resolve()
        if ROOT not in p.parents or hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            raise RuntimeError("Checksum mismatch: "+name)
    tests = ['rank.py', 'pulse.py', 'asym/check.py', 'global/check.py',
             'complex/check.py', 'prior/verify.py']
    reports = {name: run(name) for name in tests}
    a,b,c,d,e,f = reports.values()
    assert a['total_qubits_upper']==28 and a['work']==926727
    assert a['brute_cases']==25
    assert b['unitary_cases']==30 and b['max_float_error'] < 5e-10
    assert b['rational_blocks']==657 and c['parents']==164920
    assert c['phase'] < 1e-11 and c['projected_rotation'] < 1e-11
    assert d['work_bound']==8310451 and d['qubits_upper']==31
    assert max(e['middle_rank_upper_bounds'])==2056886 and e['qubits']==29
    assert f['files']==21 and len(f['checks'])==6
    assert f['checks']['finite/replay.py']['weights']==125
    for name, patterns in {
        "rank.md":["36699","882400","926727","663591521193","115039257305"],
        "pulse.md":["QPv=pv", "QA^*w=v/C_*"],
        "chart.md":["4L","2L-r-s"],
        "limit.md":["1/(16L)"],
        "complex/proof.md":["2056886"],
        "global/proof.md":[r"8\,310\,451"],
    }.items():
        s = (ROOT/name).read_text('utf8')
        assert all(p in s for p in patterns), name
    return dict(files=len(manifest), checks=reports,
                scope="Finite and numerical checks only. No PSD decomposition at n=124, "
                      "no formal proof verification and no hardware experiments.")


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2, ensure_ascii=False))
