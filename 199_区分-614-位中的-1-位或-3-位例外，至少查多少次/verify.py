"""Rebuild all finite certificates in this local proof collection with Python 3.12."""
from pathlib import Path
import hashlib,json,subprocess,sys
from concurrent.futures import ThreadPoolExecutor

root=Path(__file__).resolve().parent


def execute(rel):
    p=root/rel
    r=subprocess.run([sys.executable,'-I','-B','-X','utf8',p.name],
                     capture_output=True,encoding='utf8',cwd=p.parent)
    if r.returncode:
        raise RuntimeError(rel+'\n'+r.stdout+'\n'+r.stderr)
    txt=r.stdout.strip()
    if rel=='prior/verify.py':
        data=json.loads(txt.split('\nOK: ')[0])
        assert len(data)==9 and data['compare/check.py']['total']==1788
        out={'passed':len(data),'cases':1788}
    elif rel=='limit/check.py':
        assert 'sigma = [154071710093887986957498237,154071710095410403051096906] / 100000000000000000000000000' in txt
        out=txt.splitlines()
    elif rel=='control_check.py':
        out=json.loads(txt)
        assert out==dict(boundary_steps=3640,central_steps=30233,degree_checks=52,
            naive_failures=181,targets=860,other_zeros=1528,cosine_gaps=132)
    elif rel=='audit614.py':
        out=json.loads(txt)
        assert out['minimum']==28 and out['lower_sum']==[999316058571,999316058572]
        assert out['old_witness']==[1002107177758,1002107177759]
        assert out['gap_denominator_scaled']==4000 and out['coefficient_sq']==[1833149723,1833149724]
        assert out['upper_cells']==10 and out['old_cells']==34 and out['grid_points']==615
    elif rel=='examples/check.py':
        data=json.loads(txt)
        rows=data['rows']+data['gaps']
        triples=[[r['m'],r['a'],r['q']] for r in rows]
        assert triples==[[100,2,16],[100,3,19],[200,2,22],[200,3,27],[500,2,35],[500,3,42],
          [1000,2,49],[1000,3,60],[2000,2,69],[2000,3,84],[5000,2,109],[5000,3,133],
          [10000,2,155],[10000,3,188],[307,2,28],[379,2,31],[164,3,25],[178,3,26]]
        assert len(data['gaps'])==4 and data['total_leaves']==551
        assert [r['violation_num'] for r in data['gaps']]==[4911655,6091254,2518066,2747349]
        assert [r['lower_ceil'] for r in data['gaps']]==[9993160585714326,9996906925308819,9981450625075792,9980768205663043]
        out={'triples':triples,'gaps':4,'leaves':551}
    else:
        raise ValueError(rel)
    return rel,out


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    for f,digest in json.loads((root/'SHA256.json').read_bytes()).items():
        path=(root/f).resolve()
        if root not in path.parents or hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError('file mismatch: '+f)
    with ThreadPoolExecutor(max_workers=2) as pool:
        record=dict(pool.map(execute,['prior/verify.py','examples/check.py','audit614.py',
                                    'limit/check.py','control_check.py']))
    print(json.dumps(record,indent=2,ensure_ascii=False))
    print('OK: 5 suites passed. This checks finite computations, not general proofs.')
