"""Rational checks for main.md and real.md. No CAS or floating point."""
import json
from fractions import Fraction as F
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root / "prior" / "moment"))
import nodes


def algebra(d):
    t = 3*d-6
    c = F(t*(d*d-1), 3)
    j0 = t * (F((d-1)**2, 4)+F(d*d-1, 12))
    linf = F(t*t-d*d, 2*d*d)
    target = j0-c*linf
    assert target == -3*d**3+F(45*d*d-93*d, 2)+9+F(54, d)-F(36, d*d)
    for s in (1, 3):
        rho = F(4+s*s, 8)
        residue = d*(d-1)*(2*d-1)//2-2*((d//2)**2+(s*d//4)**2)
        assert residue == d**3-F(3*d*d-d, 2)-rho*d*d
        rational = (target-residue)/(d*d)+4*d-24
        assert rational == rho-F(47,d)+F(9,d*d)+F(54,d**3)-F(36,d**4)
        if d >= 128:
            assert (4*d-24)%8 == 0 and F(47,d) > F(9,d*d)+F(54,d**3)
            assert 0 < rational-F(46656,d**3) < rational+3+F(46656,d**3) < 8
            delta = F(d-1, d**7//2-d+1)
            assert delta < F(3, d**6) and 12*delta*18*d < 1
            assert 48*c*delta*(18*d)**2/(d*d) < F(46656,d**3) < F(1,40)


def intervals(data, n, d):
    cells = nodes.verify(d, n+1, data[f"{n},{d}"])
    assert n % 2 == 0 and 2 <= n <= 2*d and d >= 64
    scale = 10**32
    low = F(sum(2*(scale//(1-x*x)) for x, _ in cells[::2]), scale)
    high = F(sum(-2*((-scale)//(1-y*y)) for _, y in cells[::2]), scale)
    linf_d = F(n*(n+2*d),2*d)
    assert 0 < linf_d-high <= linf_d-low < F(n*(n+d),2*d*(d+1)) < 3
    assert cells[-1][1]**2 < 1-F(d*d,(d+n)**2)


if __name__ == "__main__":
    assert __debug__
    rows = json.loads((root / "finite_log.json").read_bytes())
    covered = {r["d"] for r in rows if r["v"] == 2*r["d"]-5 and r["hits"] == 0}
    assert {16,32,64} <= covered
    assert F(46656,128**3) < F(1,40) < F(5,8)-F(47,128)
    assert F(13,8)+3+F(1,40) < 8 and F(3,4)*(1+F(8,64)) < 1
    assert 64**2 > (9*F(22,7))**2*2
    for k in range(4,201):
        algebra(2**k)
    data = json.loads((root / "points.json").read_bytes())
    tests = [(100,64), (100,100), (100,200), (122,64), (250,128), (506,256)]
    for n,d in tests:
        intervals(data,n,d)
    print(json.dumps(dict(algebra=197, residue_cases=394, small=[16,32,64],
                          analytic_start=128, interval_checks=len(tests))))
