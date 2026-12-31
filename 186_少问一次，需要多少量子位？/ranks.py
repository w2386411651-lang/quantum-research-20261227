"""Enumerate the alternating-swap identity and check the register bounds."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod
import json

def matchings(labels,r):
    if r==0:
        yield ()
        return
    if len(labels)<2*r:
        return
    yield from matchings(labels[1:],r)
    for j in range(1,len(labels)):
        for sub in matchings(labels[1:j]+labels[j+1:],r-1):
            yield ((labels[0],labels[j]),)+sub

def fall(x,r):
    return prod(x-j for j in range(r))

def check():
    # Fix an input and R mixed pairs; average a degree-r difference over its orbit.
    # All matching orientations give the same squared values.
    checks=0
    for n in range(2,10):
        for r in range(1,n//2+1):
            pairs=list(matchings(list(range(n)),r))
            for w in range(r,n//2+1):
                x=[1]*w+[0]*(n-w)
                def pattern(t):
                    return [prod(t[i]-t[j] for i,j in P) for P in pairs]
                norm=sum(y*y for y in pattern(x))
                for R in range(1,r+1):
                    alt=[0]*len(pairs)
                    for mask in range(2**R):
                        t=x.copy()
                        for j in range(R):
                            if mask>>j&1:
                                t[j],t[w+j]=t[w+j],t[j]
                        sign=(-1)**mask.bit_count()
                        alt=[a+sign*y for a,y in zip(alt,pattern(t))]
                    observed=F(sum(a*a for a in alt),4**R*norm)
                    target=F(fall(r,R)*fall(n-r+1,R),2**R*fall(w,R)*fall(n-w,R))
                    assert observed==target,(n,r,w,R)
                    checks+=1
    return checks

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    n=124
    addr=(n-1).bit_length()
    need=comb(123,4)-comb(123,3)
    h=comb(124,5)-comb(124,4)
    pos=2+3*n+2*sum(comb(n,i) for i in range(2,5))+comb(n,5)
    neg=1+sum(comb(n-1,i) for i in range(5))
    assert (need,h,neg,pos)==(8776009,215768773,9388879,244548400)
    assert 2**23<need<=neg<2**24 and pos<=124*2**24
    assert (h-1).bit_length()==28 and addr+1+((h-1)//124).bit_length()==29
    assert addr+1+(need-1).bit_length()==32 and addr+1==8
    print(json.dumps(dict(swap_identities=check(),bits_10=addr+1,
        bits_9_address=32,work_rank_min=need,negative_per_address=neg,positive_total=pos)))
