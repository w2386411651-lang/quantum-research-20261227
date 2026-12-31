"""Independent interval verification via derivative brackets, no stored primal contacts."""
from decimal import Decimal as D, getcontext, ROUND_CEILING, ROUND_FLOOR
from pathlib import Path
from hashlib import sha256
import json

candidate = Path(__file__).resolve().with_name('candidate.json')
raw = candidate.read_bytes()
DATA = json.loads(raw)
print("SHA256", sha256(raw).hexdigest())
ctx = getcontext()
ctx.prec = 68
LOW, HIGH = D("0.00204545"), D("0.00204551")
ONE, ZERO, TWO = D(1), D(0), D(2)
UP, DOWN = ROUND_CEILING, ROUND_FLOOR


def values(k, what):
    a = DATA[k][what]
    assert all(type(i) is int for i in a) and a == sorted(set(a))
    return [D(i).scaleb(-10) for i in a]


def exp_bound(x, direction):
    # Decimal.exp has correctly rounded nearest result irrespective of mode.
    n = x.exp()
    return n.next_plus() if direction == UP else n.next_minus()


def dual(k, J):
    nodes = values(k, "nodes")
    assert len(nodes) == int(k[1:]) + 1
    assert all(x >= ONE and x not in [ONE, TWO] and
               (x >= J or int(x) == x) for x in nodes)
    interval = []
    for direction in (DOWN, UP):
        ctx.rounding = direction
        total, peak = ZERO, (ZERO, ZERO)
        for x in nodes:
            term = exp_bound(x*HIGH, direction) * TWO / abs(x-ONE) / abs(x-TWO)
            for y in nodes:
                if x != y:
                    term = term * y / abs(x-y)
            total += term
            peak = max(peak, (term, x))
        interval.append(total)
    assert ZERO < interval[0] <= interval[1] < ONE
    print(k, "D", tuple(str(i) for i in interval), "peak contribution", peak, flush=True)


def derivative(roots, x, direction):
    ctx.rounding = direction
    # x +/- 1e-24 and all roots have at most 31 digits, differences exact.
    return sum((ONE / (x-r) for r in roots), -LOW)


def bracket(roots, left, right):
    # Double precision locates the crest. Its rounding is irrelevant to the proof.
    a,b = float(left),float(right)
    rs = list(map(float, roots))
    for _ in range(47):
        t = (a+b)/2
        if sum(1/(t-r) for r in rs) > float(LOW):
            a = t
        else:
            b = t
    x = D(str((a+b)/2))
    for _ in range(2):
        dx = derivative(roots, x, UP)
        x += dx/sum((ONE / ((x-r)*(x-r)) for r in roots))
    unit = D("1e-24")
    x = x.quantize(unit)
    a, b = x-unit, x+unit
    assert left < a < b < right
    assert derivative(roots, a, DOWN) > 0 and derivative(roots, b, UP) < 0
    return a,b


def peak_bounds(roots, a, b):
    ctx.rounding = DOWN
    lower = exp_bound(-LOW*a, DOWN)
    for r in roots:
        lower = lower * abs(a-r) / r
    ctx.rounding = UP
    upper = exp_bound(-LOW*a, UP)
    for r in roots:
        upper = upper * max(abs(a-r), abs(b-r)) / r
    assert 0 <= lower <= upper < ONE, (a,b,lower,upper)
    return upper, lower, a, b


def primal(k, J):
    roots = [ONE,TWO] + values(k, "roots")
    assert len(roots) == int(k[1:])+2 and roots == sorted(set(roots))
    peaks = [peak_bounds(roots,D(i),D(i)) for i in range(1,max(1,J)+1)]
    intervals = 0
    for r,s in zip(roots, roots[1:]+[roots[-1]+D("1000000")]):
        if s <= J:
            continue
        a,b = bracket(roots,r,s)
        if b <= J:
            continue
        assert a > J
        peaks.append(peak_bounds(roots, a, b))
        intervals += 1
    # Each root gap and the last ray have strictly decreasing logarithmic derivative.
    # The first derivative is negative before the first root 1.
    peaks.sort(reverse=True)
    assert peaks[0][1] > peaks[1][0]
    print(k, "real maxima", intervals, "max(U,L,a,b)", peaks[0], "second", peaks[1], flush=True)


if __name__ == "__main__":
    if not __debug__: raise SystemExit('Enable assertions.')
    for k,J in [("L361",5), ("L360",14), ("L359",D("Infinity"))]:
        dual(k,J)
    for k,J in [("U362",0), ("U361",6), ("U360",15)]:
        primal(k,J)
