"""Compare two implementations on each input, not just aggregate tables."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from branch import enumerate_rows
from branch_second import calculate

def compare(args):
    a = {row for row,_ in enumerate_rows(*args)}
    b = calculate(*args)
    assert a == b, (args, a, b)
    return bool(a)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    ordinary = [compare((4,a,b,end,r,None))
                for a in range(4,9) for b in range(4,9) if abs(a-b)<=1
                for end in range(16) for r in range(3)]
    central = [compare((8,a,a,2*l,r,l%8))
               for a in range(8,17) for l in range(a) for r in range(3)]
    assert len(ordinary)==624 and len(central)==324 and not any(central)
    print("matched inputs",len(ordinary),len(central),"nonempty",sum(ordinary),sum(central))
