"""Zero-surplus four-leaf lemma. Exact enumeration for the mod-3 theorem."""
import sys
from pathlib import Path
from itertools import product
from collections import Counter
from fractions import Fraction as F

sys.path.insert(0, str(Path(__file__).resolve().parent))
from branch import geometry


def signatures(a,b,c,r):
    w,t = geometry(4,a,b,c)
    limits = [t[i] if w[i] == 2*t[i] or r == 1 else 0 for i in range(4)]
    # u sums to 0. Each leaf is no smaller than minus the other caps.
    for first in product(*(range(x-sum(limits), x+1) for x in limits[:3])):
        u = list(first)+[-sum(first)]
        if u[-1] > limits[-1] or any(x>0 and x!=y for x,y in zip(u,t)):
            continue
        p = [3*x-4*y for x,y in zip(w,u)]
        path = [sum(p)+p[i]+p[i^2]+p[i] for i in range(4)]
        # If a positive leaf is present its path fixes G. If all u=0
        # and the common residue is exceptional, every leaf requires g=0.
        G = path[u.index(max(u))]
        x = (G+2*r)%3
        if x == 2:
            continue
        for i in range(4):
            g = G-path[i]
            if t[i] and g < 0 or u[i] > 0 and g:
                break
            if u[i] == 0 and (g+2*r)%3 != 2:
                if t[i] != 1 or g or w[i]==2 and w[i^2]!=3:
                    break
        else:
            yield (sum(t),r,x), (a,b,c,G,tuple(u))


def tree():
    states = 0
    for forbidden in range(3):
        vals={(s,r): int(s!=0 or r==forbidden) for s in range(3) for r in range(3)}
        initial=vals.copy()
        for h in range(3):
            vals={(s,r):min(vals[x,(r-s)%3]+vals[(s-x)%3,(r-s)%3]
                            for x in range(3)) for s,r in vals}
            states += len(vals)
            if forbidden==2 and h<2:
                tab=([[0,0,2],[2,1,1],[1,2,1]], [[0,0,2],[2,2,1],[2,2,1]])[h]
                assert all(vals[i,j]==tab[i][j] for i,j in vals)
        assert all(vals[key] == 2*initial[key] for key in vals)
    return states


def bounds():
    # G_n/(2n) < a < 4/5 times mean p for all rows.
    for w,u in ((8,2),(8,4),(12,4),(16,4),(16,8)):
        a=F(3*w-4*u,4)
        assert a < F(4,5)*(3*max(F(2),F(w-2,4))-F(1,8)-F(4,128))
    for s in range(7,101):
        D=2**s
        assert F(4,D)+sum(F(4,2**i) for i in range(7,s+1))==F(1,16)
        assert D//16*700 >= 2**((s-2)//3)
        assert sum(F(1,2**i) for i in range(s+1))+F(1,2**s)==2
    assert F(32,1)/(F(1,5)-F(1,16)) < 233
    assert F(297,4)+1+2*297 < 700


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Assertions required")
    counts=Counter()
    inputs=0
    for a in range(4,9):
        for b in range(4,9):
            if abs(a-b)>1: continue
            for c in range(16):
                for r in range(3):
                    inputs+=1
                    for sig,data in signatures(a,b,c,r):
                        assert sorted(data[-1]) == ([-1,-1,1,1] if sig[0] == 2 else [0]*4)
                        counts[sig]+=1
    assert set(counts)=={(2,1,1),(2,2,0),(4,0,0),(4,2,1)}
    bounds()
    print("inputs",inputs,"exceptional signatures",sorted(counts.items()))
    print("three-level states",tree(),"rational bounds OK")
