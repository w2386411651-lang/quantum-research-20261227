"""Offline verification for the private query/space research notes. Standard library only."""
import sys, subprocess, json
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
ROOT = Path(__file__).resolve().parent


def calculate(name):
    p=ROOT/name
    job=subprocess.run([sys.executable,"-I","-B","-X","utf8",p.name],
                       cwd=p.parent,capture_output=True,encoding="utf8")
    if job.returncode:
        raise RuntimeError(name+"\n"+job.stderr)
    return json.loads(job.stdout)


def verify():
    if not __debug__:
        raise RuntimeError("assertions required")
    files=json.loads((ROOT/"SHA256.json").read_bytes())
    for name,digest in files.items():
        p=(ROOT/name).resolve()
        if ROOT not in p.parents or sha256(p.read_bytes()).hexdigest()!=digest:
            raise RuntimeError("checksum mismatch: "+name)
    tests=["finite/uniform.py","finite/replay.py","finite/check.py",
           "higher/check.py","constants.py","ranks.py"]
    report={name:calculate(name) for name in tests}
    a,b,c,d,e,f=report.values()
    assert a["n"]==124 and a["layers"]==[1,9,24,41]
    assert F(a["common_error"])==F(2303144,10**10)**2
    assert a["squared_gap_floor_times_10^15"]==612122
    assert a["symmetric_terminal_dimension_lower_bound"]==215768773
    assert b["weights"]==125 and b["norm_checks"]==1125
    assert b["nonzero_level5_on_step5"]==115
    assert b["degrees_by_step_at_41"]==[1,2,3,4,5,5,5,5,5]
    assert set(map(int,b["errors_times_1e19"]))=={0,1,9,24,41}
    assert b["tolerance_interval_times_1e20"]==[2303143**2,2303145**2]
    assert all(v[1]*10<2303143**2 for v in b["errors_times_1e19"].values())
    assert c["n"]==126 and c["interpolation_gap_floor_times_10^15"]==660707
    assert all(row['terminal_degree_at_most_4_queries']==10 and row['unrestricted_queries']==9
               for row in (a,c))
    assert d["ok"] and d["weights"]==24 and d["max_weight"]==3337
    assert F(d["gamma_lower_bound_before_atomization"])>F(1,10**22)
    assert e["u_times_1e8_floor"]==4021185485
    assert e["inverse_infinity_ceil"]==64 and e["checked_R"]==1010
    assert f["swap_identities"]==70 and f["bits_9_address"]==32 and f["bits_10"]==8
    assert f["work_rank_min"]==8776009
    for name,words in {
            "finite/uniform.md":["2303143","2303145","3.990791","215768773","612122"],
            "finite/proof.md":["660707","234213525","3.983984"],
            "finite/space.md":["8\\,776\\,009","9\\,388\\,879","244\\,548\\,400"],
            "quantitative.md":["40.21185485","10^{436}","10^{-128}"]
            }.items():
        body=(ROOT/name).read_text("utf8")
        assert all(w in body for w in words),name
    return dict(files=len(files),checks=report,scope="Offline finite checks only. General proofs require review.")


if __name__=="__main__":
    print(json.dumps(verify(),ensure_ascii=False,indent=2))
