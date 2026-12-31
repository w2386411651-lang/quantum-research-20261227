"""Bottom-up exact intersections. Heights never truncated.
A state (u,r,f,h) has surplus u, height mod 3 r, optional lower endpoint h.
If f is true the height is fixed at h. No symmetry of unknowns is used.
"""
def join(a,b):
    for x,c,f,h in a:
        for y,k,g,j in b:
            if c != k:
                continue
            if f and j is not None and h < j:
                continue
            if g and h is not None and j < h:
                continue
            top = j if h is None else h if j is None else max(h,j)
            yield x+y,c,f or g,top


def calculate(n,a,b,end,rem,center):
    outer = list(range(a)) + list(range(end-b+1,end+1))
    slots = []
    for j in range(a):
        for i in range(end-b+1,end+1):
            if (j-i)%(4*n) == 0:
                slots.append(j%n)
    def descend(index, step):
        w = sum(j % step == index for j in outer)
        e = int(center is not None and center % step == index)
        if step == n:
            z = slots.count(index)
            spec = []
            if not e and z and (w == 2*z or rem == 1):
                spec.append((z,0,True,0))
            for u in range(1-2*n,1):
                if e and (u == 0 or u % 2 == 0):
                    continue
                for r in range(3):
                    if not e and not z and u == 0 and (r+2*rem-2)%3:
                        continue
                    spec.append((u,r,False,r if not e and z else None))
        else:
            spec=join(descend(index,2*step),descend(index+step,2*step))
        out=set()
        for u,r,f,h in spec:
            if u < 1-2*n:
                continue
            p=3*w-4*u-2*e
            out.add((u,(r+p)%3,f,None if h is None else h+p))
        return out
    final=set()
    for u,r,f,h in descend(0,1):
        if u > 0:
            assert f and h%3 == r
            final.add((a+b,len(slots),u,h))
    return final


def main():
    rows=set()
    for a in range(4,9):
        for b in range(max(a-1,4),min(a+1,8)+1):
            for end in range(16):
                for r in range(3):
                    row=calculate(4,a,b,end,r,None)
                    assert not row or a==b
                    rows |= row
    assert rows == {(8,2,2,26),(8,4,4,14),(12,4,4,35),
                    (16,4,4,56),(16,8,8,28)}
    print("regular",sorted(rows))
    for a in range(8,17):
        for l in range(a):
            for r in range(3):
                assert not calculate(8,a,a,2*l,r,l%8),(a,l,r)
    print("central 324 none")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
