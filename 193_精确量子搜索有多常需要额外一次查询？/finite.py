"""Recompute the finite decisions, check the overlap and build a compact digest."""
from pathlib import Path
from hashlib import sha256
import csv
import re
from fractions import Fraction as F
from collections import Counter
from boundary import DIV,A,B,KLO,KHI,endpoint,bounds,bracket

ROOT=Path(__file__).resolve().parent


def rows(file):
    with (ROOT/'base'/file).open(encoding='ascii',newline='') as f:
        return list(csv.DictReader(f))


def check():
    assert DIV==10**35
    assert F(A,DIV)==F('.67318194909711364507291068481010113')
    assert F(B,DIV)==F('.25577455335863232594062999232405877')
    assert F(KLO,DIV)<F('.834589126219049')-F(1,10**14)
    assert F(KHI,DIV)>F('.834589126219049')+F(1,10**14)
    table=rows('budgets.csv')
    assert len(table)==134
    html=(ROOT/'calculator.html').read_text(encoding='utf-8')
    small=list(map(int,re.findall(r'-?\d+',html.split('const SMALL = [')[1].split('];')[0])))
    assert len(small)==127
    for t in [129,134,135,1000,1000000,10**12]:
        l,h,d=bracket(t)
        x=t*t
        assert F(l,d)==(F(A,DIV)-F(1,10**34))*x+F(B,DIV)-F(1,10**33)+F('.12')/x
        assert F(h,d)==(F(A,DIV)+F(1,10**34))*x+F(B,DIV)+F(1,10**33)+F('.17')/x
    digest=sha256()
    hist=Counter()
    last=1
    for t in range(2,1000001):
        if t<=135:
            row=table[t-2]
            assert int(row['budget'])==t and int(row['first_n'])==last+1
            n=int(row['last_n'])
            tag='extra' if row['extra_n'] else 'equal'
            assert int(row['last_equal_n'])==n-int(tag=='extra')
            if t<=128:
                assert small[t-2]==(n if tag=='extra' else -n)
            else:
                assert (n,tag)==endpoint(t),t
        else:
            n,tag=endpoint(t)
        assert tag in ('extra','equal') and n>last,(t,n,tag)
        if t>=129 and (t<=200 or t%997==0 or t==1000000):
            assert bounds(last+1)==(t,t,t)
            assert bounds(n-1)==(t,t,t)
            c=t+int(tag=='extra')
            assert bounds(n)==(t,c,c)
        digest.update((str(n if tag=='extra' else -n)+'\n').encode('ascii'))
        hist[tag]+=1
        if t==128:
            assert n==11029 and hist=={'extra':112,'equal':15}
        if t==135:
            assert n==12268 and hist=={'extra':117,'equal':17}
        last=n
    assert hist=={'extra':833618,'equal':166381}
    assert last==673181949097 and tag=='extra'
    assert last-1-hist['extra']==673181115478
    print('PASS. 999999 budgets. Endpoints:',dict(hist),'Last length:',last)
    print('Signed endpoint SHA256:',digest.hexdigest())
    assert digest.hexdigest()=='211730b3a252423614aa3ebd75146398a31153637d393e3d0eded3765f4e7657'
    print('PASS. No undecided cases. Companion and overlapping 7 budgets agree.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    check()
