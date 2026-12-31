from math import ceil
from fractions import Fraction as F

def sq(a):
 q,r=divmod(a,3)
 return 3*q*(q-1)+2*q*r

def finite(m,p,q,bound):
 maxD=(bound.numerator*5*m-1)//bound.denominator
 budget=2*(p-1)*(q-1)-m*(m-1)
 if budget<0:return
 for t in range(2*p+1):
  limit=15*(p+q)-maxD-3*t
  if limit>15*min(p,q):continue
  bud=budget-max(0,F(t*t,10)-F(t*2,3))
  if 9*bud<F(limit,5)**2-9*F(limit,5):continue
  req=(limit+4)//5
  for a in range(max(0,req-2*p),p+1):
   for b in range(max(a,req-a-p),p+1):
    for c in range(max(b,req-a-b),p+1):
     if sq(a)+sq(b)+sq(c)>bud:continue
     if (a+2)//3+(b+2)//3+(c+2)//3>q:continue
     yield (a,b,c),t

def items(m,bnd):
 lim=int(bnd*5*m/9)
 for p in range(m,lim+1):
  for q in range(m,lim+1):
   for abc,t in finite(m,p,q,bnd):
    dims=[]
    for i in range(p+1):
     lo=sum(max(0,(a-i+2)//3) for a in abc)
     hi=q-max(0,(t-2*(p-i)+4)//5)
     dims.append(max(0,hi-lo+1))
    yield p,q,abc,t,dims

if __name__=='__main__':
 b=F(9,4)
 for m in range(2,26):
  l=list(items(m,b))
  g=[e for e in l if sum(u>0 for u in e[-1])>m and sum(e[-1])<=(m+1)*m//2]
  h=[e for e in l if sum(u>0 for u in e[-1])>m and sum(e[-1])>(m+1)*m//2]
  print(m,len(l),len(g),len(h),g[:1],h[:1])