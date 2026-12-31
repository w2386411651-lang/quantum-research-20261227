"""Finite checks for the lower bound on the number of exceptional lengths."""
from pathlib import Path
import json
import runpy
if not __debug__:
    raise RuntimeError("Run with assertions.")
helper=runpy.run_path(str(Path(__file__).resolve().parent/'example'/'check.py'))
PI,cosine,cheb,box=(helper[n] for n in ('PI','cosine','cheb','box'))
theta,phi=PI/8,3*PI/8
A,B=cosine(theta),cosine(phi)
sigma2=PI.sq()/384

def check(q):
    m=(box(q*q)/sigma2).floor()+1
    assert m>48 and q<m
    assert q*q<m*sigma2<(q+1)**2
    assert (m-24)*cosine(theta/(q-1))>m*cosine(phi/(q-1))
    c=cosine(phi/q)
    assert (m-24)*cosine(theta/q)<m*c
    end=cheb(q,c*m/(m-24))[0]
    other=cheb(q,c*(m-48)/(m-24))[0]
    assert A<end<1 and -B<other<B
    return m

if __name__=="__main__":
    seq=[check(q) for q in range(2,1002)]
    assert all(a<b for a,b in zip(seq,seq[1:]))
    print(json.dumps(dict(tested=len(seq),first_m=seq[:4],last_m=seq[-4:])))
