"""Rational checks of the scalar estimates in the 35/n transition bound.

The boundary enclosure and the detector identities are inputs. All decimals
below are exact rationals. The variable q bounds 1/n from above.
"""

from fractions import Fraction as F
from math import factorial


CENTER = tuple(map(F, (
    "1.218803713900949502100302992245702852711044359963",
    "1.458483229121446949284369384868609391058049949997",
    "1.071386673720118912837499065789002238244619145270",
    "1.532065080222289526749903639291152512952915868929",
)))


def exp_upper(x, m=12):
    """Bound the tail from term m+1 by a geometric series."""
    assert 0 <= x < m + 2
    return (sum(x**j / factorial(j) for j in range(m + 1))
            + x**(m + 1) / factorial(m + 1) / (1 - x / (m + 2)))


def trig_sum(x, parity, last):
    """Alternating sine (parity 1) or cosine (0) sum through term last."""
    assert parity in (0, 1) and 0 <= x <= F("2.5") and last >= 1
    # Successive absolute terms decrease from j=1 onwards.
    return sum((-1)**j * x**(2*j + parity) / factorial(2*j + parity)
               for j in range(last + 1))


def verify():
    if not __debug__:
        raise SystemExit("Assertions required.")
    q = F(1, 11000)
    h, a, c, d = CENTER
    e = F(".001")
    h_lo, h_hi = F("1.21"), F("1.23")  # h_n = t/sqrt(n)
    r_lo, r_hi = F("1.435"), F("1.5")
    s = F("5.45")
    A_lo, A_hi = F("2.45"), F("2.51")
    assert h_lo < h-e and (h+e)**2 * (1+q) < h_hi**2
    assert 1/s + F(".391") < F(".575")

    # E_y/A_y in [1,1+2/y]. The same bound holds with x>=n-1 in
    # place of y when bounding the endpoint phase derivative below.
    p = q / (1-q)  # 1/(n-1) <= p
    assert 3-r_hi > 2*p and (3-r_lo)/((1-p)*(1-2*p)) < 2
    # Interlacing gives Delta_v <= 1/(s-v) at v=0,r, and |g(r)|<=1/8.
    rate = 2*(1+2*q)/r_lo * (1/s + F(1, 8)/(s-r_hi))
    assert rate < F(".31") < F(".5")
    R_lo = (c-e)**2 + (d-e)**2
    R_hi = (c+e)**2 + (d+e)**2
    AM_lo = 4*(a-e)*(h-e)**2 / R_hi
    AM_hi = 4*(a+e)*(h+e)**2 / R_lo
    # A_M <= A_y <= A_M sqrt(M/y) for n <= y <= M.
    assert A_lo < AM_lo and AM_hi**2 * (1+q) < A_hi**2
    # Gradient 1-norm of 2a/(c^2+d^2) and the displacement <= 1.25/M.
    gradient = 2/R_lo + 4*(a+e)*(c+d+2*e)/R_lo**2
    assert F("1.1")/(1-F(".07")) < F("1.25")
    assert gradient * F("1.25") < F("2.28")
    assert 2*(a+e)/R_lo < F(".85")
    assert F("2.28") + F(".85") < 5

    # For I=-log(rho), normalize E_y/y by n/A_n. Its lower bound
    # (1+1/n)^(-3/2) >= 1-3/(2n) follows from the tangent at zero.
    # The upper bound is 1+2/n. Use I-I^2 <= (1-exp(-2I))/2 <= I.
    assert F(3, 2) < 2
    assert 2 + A_hi*(1+2*q)**2 < F("4.52") < 6
    print("PASS: A_y, boundary displacement and normalized detector slack.")

    # Newton coefficients of nK in 1, x-1, (x-1)^2, (x-1)^2(x-2).
    C0, C1, C2, C3 = map(F, ("4.2", "6.1", "4.1", "1.1"))
    exponent = 2*F(".575")/(1-1/s)
    assert exp_upper(exponent)/(1-q) < C0
    assert exponent + q/(1-q) < F("1.41")
    assert F("1.41")*C0 < C1
    assert A_hi**2/(4*h_lo**2) < C3
    # At zero, nK(0)=rho^2-1, hence B2 <= B1-B0+2B3.
    assert F(".41")*C0 + 2*C3 < C2
    # H(2) >= (1-2/n)J(2), nK(2) <= C0+C1+C2.
    assert (C0+C1+C2)/((1-5*q)**2*(1-2*q)) < 4**2

    # F(1/u) has nonnegative Taylor coefficients. Remove the constant
    # from the majorant before bounding secants based at 0 or 1/n.
    u = F(".184")
    assert 1/s < u and q < F(".0001")
    majorant = 4*(C0*u**3/((1-u)**2*(1-2*u)**2)
                  + C1*u**2/((1-u)*(1-2*u)**2)
                  + C2*u/(1-2*u)**2 + C3/(1-2*u))
    assert (majorant-4*C3)/(u-F(".0001")) < 80
    assert (4*C3+80*q)*q < F(1, 2)  # w/n < 1/2, so L/n < 1.
    print("PASS: Newton coefficients, b < 4 and secant slopes below 80.")

    # Bernstein spacing. Use pi>3 and sin(z)>=z-z^3/6 at z=3/(2t).
    assert (1-2*q)*9/(4*h_hi**2)*(1-F(3, 2*129)**2/6)**2 > 1
    # For x=n-v, 0<=v<=1, sqrt(v) theta'(v) is
    # h_n sqrt(n/x) x(x-r)/((x-1)(x-2)) sqrt(F_infty/F(x)).
    F_min = A_lo**2/h_hi**2
    lo, hi = F("1.20"), F("1.24")
    assert h_lo**2/(1+80*p/F_min) > lo**2
    assert h_hi**2/(1-q)*(1+2*p)**2 < hi**2
    # theta(1) is in [2.40,2.48] within the second quadrant.
    assert 2 < 2*lo < 2*hi < 3
    assert trig_sum(2*hi, 0, 5) > -F(".80")
    assert trig_sum(2*lo, 0, 6) < -F(".73")
    assert trig_sum(2*hi, 1, 5) > F(".60")
    assert trig_sum(2*lo, 1, 4) < F(".70")
    # B = (n-2)(n-3) theta'(1) sin(theta(1)) / (n A_n (n-1-r)).
    assert (1-2*q)*(1-3*q)*lo*F(".60")/A_hi > F(".27")
    assert hi*F(".70")/(A_lo*(1-(1+r_hi)*q)) < F(".44")
    # Denominator (1-1/n)cos(theta(1))+B lies in (-1,0).
    assert -F(".80")+F(".27") > -1
    assert -(1-q)*F(".73")+F(".44") < 0
    assert q-(1-2*q)*F(".27") < -F(".25")
    print("PASS: contact spacing, endpoint phase, B and T < -n/4.")

    # The obstruction has kappa <= 4/n. For necessity use w >= F_infty,
    # and for sufficiency use w <= F_infty+80/n.
    assert 2*4**2*(1+4*q)/(1-2*q)**2 < 33
    assert 80+33 < 115
    assert 6+5+115/(2*A_lo) < F("34.47") < 35
    assert 6+5+80/(2*A_lo) < F("27.33") < 35
    print("PASS: necessary and sufficient margins are both below 35/n.")


if __name__ == "__main__":
    verify()
