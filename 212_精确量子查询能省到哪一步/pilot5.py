"""Experimental dynamic programming. E folded by 2R."""
from itertools import product

def solve(a,b,c,N,rmod=1,center=0):
    # N=2^k, individual lengths a,b in [N,2N], two intervals [0,a), [c-b+1,c+1). 
    # actual second interval translated by multiple 4N high. c=match offset in [0,4N)
    # relative energies g=E-2R entering branch; increment by p=w+2q=3w-4u for each child
    # numeric g list? for u>0 root, maximal sum p root=3*4N-4.
    W=list(range(a))+list(range(c-b+1,c+1))
    ap=[i for i in range(a) if (c-i)%(4*N)<b]
    # Each positive config has at least one positive leaf where g_out=0
    # states map u -> set of incoming g for u>0 and lower placeholders for u<=0
    deep={i%N for i in ap}
    if not deep:return []
    
    # split using shared g, for each u, admissible g at most 6*len*(depth+1) per path when summed positive?
    # choose H bound from average p per subtree: g at top of positive branch may be high if u<0 elsewhere
    # any path g=0 where positive chosen among subtrees u>0 at each step. p<=12*size on such path
    floor=90*N;limit=floor+24*N
    mask=(1<<(limit+1))-1
    nonnegative=mask-(1<<floor)+1
    other=sum(1<<i for i in range((2-2*rmod)%3,limit+1,3))
    X={}
    def sub(index,step):
        if step==N:
            w=sum(1 for v in W if v%step==index)
            slots=sum(1 for j in ap if j%N==index)
            pos=slots if 2*slots==w or rmod==1 else 0
            passive=nonnegative if index in deep else other
            cap=int(pos)
            out={u:((((1<<floor) if u==pos else 0) if u>0 else passive if u==0 else nonnegative if index in deep else mask) << (3*w-4*u))&mask for u in range(-len(ap)-1+cap,cap+1)}
            if index==center:
                cap=-1
                out={u:(mask<<(3*w-4*u-2))&mask for u in range(-1, -len(ap)-2, -2)}
            X[index,step]=(w,cap,out);return w,cap,out
        l,cl,x=sub(index,2*step)
        h,ch,y=sub(index+step,2*step)
        w=l+h;cap=cl+ch;out={}
        for u,g in x.items():
            for v,j in y.items():
                if u+v<-len(ap)-1+cap:continue
                z=g&j
                if z:
                    r=u+v
                    out[r]=out.get(r,0)|z
        if step!=1:out={u:(g<<(3*w-4*u-2*(index==center%step)))&mask for u,g in out.items()}
        X[index,step]=(w,cap,out);return w,cap,out
    w,cap,out=sub(0,1)
    def wit(i,L,v,g):
        w=X[i,L][0]
        p=3*w-4*v-2*(i==center%L)
        if L>1:g-=p
        if L==N:return [(i,v,g,p)]
        for u,mask in X[i,2*L][2].items():
            if mask & (1<<(g+floor)) and X[i+L,2*L][2].get(v-u,0) & (1<<(g+floor)):
                return wit(i,2*L,u,g)+wit(i+L,2*L,v-u,g)
        raise ValueError(i,L,w,g,p)
    for u,g in out.items():
        if u>0 and g:print(u,sorted(wit(0,1,u,(g&-g).bit_length()-1-floor)))