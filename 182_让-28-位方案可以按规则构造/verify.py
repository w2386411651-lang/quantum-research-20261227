"""Check packaged files and finite identities. Python 3.12, standard library."""
import hashlib
import sys
import json
import subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def run(name):
    p=ROOT/name
    job=subprocess.run([sys.executable,'-I','-B','-X','utf8',p.name],
                       cwd=p.parent,capture_output=True,encoding='utf8')
    if job.returncode:
        raise RuntimeError(name+'\n'+job.stderr+'\n'+job.stdout)
    if name=='time/check.py':
        a,b=job.stdout.strip().splitlines()
        return dict(determinants=int(a.split()[-1]),adjacent_indices=int(b.split()[-1]))
    return json.loads(job.stdout)


def verify():
    if not __debug__:
        raise RuntimeError('Assertions required')
    files=json.loads((ROOT/'SHA256.json').read_bytes())
    for name,digest in files.items():
        f=(ROOT/name).resolve()
        if ROOT not in f.parents or hashlib.sha256(f.read_bytes()).hexdigest()!=digest:
            raise RuntimeError('Checksum mismatch: '+name)
    tests=['check.py','integer_basis.py','exact.py','factor.py','group/check.py',
           'lower/check.py','time/check.py','time/sparse.py','prior/verify.py']
    out={name:run(name) for name in tests}
    a,b,c,d,e,f,g,k,h=out.values()
    assert a['total_qubits']==28 and a['real_coordinates']
    assert [a['layouts'][n]['work'] for n in ['12','16']]==[950419,961014]
    assert b['exact_integers'] and (b['gram_pairs'],b['cross_coefficients'])==(5088,55800)
    assert (c['weights'],c['comparisons'],c['address_splits'],c['subgroup_counts'])==(125,250,6200,19472)
    assert c['norm_systems']==300 and c['max_error_at']==41
    assert c['worst_error_times_1e20_ceil']==5304465105980< c['bound_times_1e20']
    assert d['factor_entries']==9568768 and d['float_error']<1e-11
    assert (d['small_probes'],d['phase_checks'],d['tree_cases'])==(594,605,726)
    assert d['max_order']==128 and d['stack_with_extra_copy']==94387375
    assert e['qubits']==28 and max(t['rank'] for t in e['cases'])==1018070
    assert f['qubits_with_fidelity_condition']==10 and f['minimum_harmonic_dimension']==302498
    assert (g['determinants'],g['adjacent_indices'])==(285,2380)
    assert k['subsets']==1023 and k['example_p']==41
    assert len(h['checks'])==6 and h['files']==39
    for p,keys in [('factor.md',['94387375','128','60']),('construction.md',['961014','950419']),
                   ('audit.md',['5304465105980','19472']),('time/extension.md',['n^{-1/2}','p_S=41'])]:
        body=(ROOT/p).read_text('utf8')
        assert all(k in body for k in keys),p
    return dict(files=len(files),checks=out,
                scope='Finite identities and numerical cross-checks only. Mathematical arguments '
                      'require independent review. No full gate list or hardware experiment.')


if __name__=='__main__':
    print(json.dumps(verify(),indent=2,ensure_ascii=False))
