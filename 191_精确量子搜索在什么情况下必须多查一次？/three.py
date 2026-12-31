"""Exact physical phase calls for n=3 and proof of a fixed decoder by Gram equality.
Use rational coordinates and an idle plane with metric three times Euclidean.
"""
from fractions import Fraction as Q
from itertools import combinations,product


def state(X):
    a=[Q(1,2)]*3
    r=[Q(0)]*3
    idle=Q(1,2)
    for j in range(2):
        for i in X:
            a[i]=-a[i]
        if j==0:
            m=sum(a)/3
            r=[(v-m)/2 for v in a]
            a=[m-(v-m)/2 for v in a]
    return a+[idle]+r


def target(X):
    # Incidence labels (marked i, missing j). Their common amplitude
    # is 1/sqrt(2). Store the support for exact inner products.
    if len(X)==1:
        i=X[0]
        return {(i,j) for j in range(3) if i!=j}
    if len(X)==2:
        j=next(i for i in range(3) if i not in X)
        return {(i,j) for i in X}
    return {(-1,-1),(-1,-2)}


def main():
    inputs=[X for w in range(3) for X in combinations(range(3),w)]
    for X,Y in product(inputs,repeat=2):
        value=sum(a*b*g for a,b,g in zip(state(X),state(Y),[1]*4+[3]*3))
        assert value==Q(len(target(X)&target(Y)),2)
        assert all(i in X if X else i==-1 for i,_ in target(X))
    print('PASS. Two phase calls. All 49 input Gram entries for n=3.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
