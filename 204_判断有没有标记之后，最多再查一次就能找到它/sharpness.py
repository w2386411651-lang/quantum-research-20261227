"""Integer certificates for sharp instances in the paper, Python 3.10+.

C(t,k,N,d) is N**t * cos(2*t*asin(sqrt(k/(N/d)))).
No trigonometric evaluations or floating-point rounding are used.
"""


def C(t,k,N,d=1):
    x = N-2*k*d
    a,b = 1,x
    for _ in range(1,t):
        a,b = b,2*x*b-N*N*a
    return b


def floor_threshold(t,k):
    lo,hi = k*t*t, 2*k*t*t
    assert t>=2 and k>=1 and C(t,k,lo)<=0<C(t,k,hi)
    while hi-lo>1:
        mid = (lo+hi)//2
        if C(t,k,mid)>0:
            hi=mid
        else:
            lo=mid
    return lo


def certify(t,k,n):
    # There is only one sign crossing for real lengths >= k*t^2.
    assert n>=k*t*t and 4*k<=n
    assert C(t,k,n)<=0<C(t,k,n+1)
    assert C(t,k,256*n+k,256)>0
    assert C(t-1,k,n)>0
    return (n,k,t,t+1)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    print('n, k, D, S')
    for t in range(2,129):
        k=256
        row=certify(t,k,floor_threshold(t,k))
        if t in (2,3,4,8,16,32,64,128):
            print(row)
    cases=[(19,16,9369),(33,4,7063),(143,1,33151),
           (227,1,83536),(1330,1,2867633),(2093,1,7101641)]
    for t,k,n in cases:
        print(certify(t,k,n))
    print('PASS. 127 fixed-k cases and',len(cases),'further sharpness certificates.')
