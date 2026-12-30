"""Rational checks for the d=512, L=4 proof of MO 514729.

Run with Python 3.10 or later. No third-party packages. Only the displayed
decimal output is rounded. The high-dimensional construction is NOT enumerated.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod

def check(truth, message):
    if not truth:
        raise ArithmeticError(message)

def atan_interval(den):
    # The alternating series through the negative term n=7 is a lower bound.
    lo = sum(F((-1)**j, (2*j+1)*den**(2*j+1)) for j in range(8))
    return lo, lo + F(1, 17*den**17)

def certify():
    a, b = atan_interval(5)
    c, e = atan_interval(239)
    # tan(4 arctan(1/5)) = 120/119, and subtracting arctan(1/239)
    # yields angle pi/4. Both subtracted angles are in (0, pi/2).
    check((F(120,119)-F(1,239))/(1+F(120,119*239)) == 1, "Machin identity")
    pi_lo, pi_hi = F(314,100), F(22,7)
    check(pi_lo < 16*a-4*e < 16*b-4*c < pi_hi, "pi bounds")
    root_hi = F(1415,1000)
    check(root_hi**2 > 2 and pi_hi**2 < 10, "elementary bounds")
    d = 512
    z = {4:F(1019,1000), 6:F(1002,1000), 8:F(1001,1000)}
    for k in z:
        # r = 3 + 2j, j >= 0. Retain the first term and integrate the rest.
        check(1+F(1,3**k)+F(1,2*(k-1)*3**(k-1)) < z[k], f"Z_{k}")
    base = 64*root_hi*z[4]/pi_lo**4
    eta = F(1,10**10)
    check(base < F(95,100) and F(95,100)**d < eta < F(1,2), "density")
    check(2*z[8]*(2/pi_lo)**8 < 3, "integer K sup norm")
    check(4*z[8]*z[4] < 5, "weighted norm")
    cost = 4*z[8]*(5*z[6]-3)
    check(cost < F(81,10), "positive contribution")
    check(F(2,81)*(1+F(1,7)) < F(4,100), "C_1 tail")
    gain = (2/pi_hi)**8*(d-1)*F(96,100)**2
    check(gain > F(126,10), "opposite contribution")
    check(25**2*5 == 3125 and (5+25**2)*5 == 3150, "derivative constants")
    err = 2*eta*(3125+3150+3*5)*d
    check(err < F(1,1000), "logarithmic remainder")
    check(F(81,10)-F(126,10)+F(1,1000) < -4, "rounded margin")
    check(cost-gain+err < -4, "unrounded margin")
    check(F(32)*F(7,5)/pi_hi**4 > F(2,5) and F(7,5)**2 < 2, "a lower bound")
    # Q^{d-2} has nonnegative Fourier coefficients. The balanced choices
    # of r=+-1 alone imply its constant coefficient is >=1.
    check(4*d*F(2,5)**(2*d) > F(1,2**1400), "absolute margin")
    print("PASS rational inequalities for d=512, L=4")
    for label, val in [("density base upper",base), ("positive upper",cost),
                       ("opposing lower",gain), ("remainder upper",err),
                       ("sum upper",cost-gain+err)]:
        print(f"{label:<22} {float(val): .12f}")
    print("Certified F/(d W) < -4 and F < -2^(-1400).")

def multiply(p,q):
    out=defaultdict(F)
    for i,x in p.items():
        for j,y in q.items():
            out[i+j] += x*y
    return out

def spot_checks():
    # Independently compare convolution on the full zero-sum set against
    # the one-dimensional constant-term identity (11), with exact fractions.
    checks=0
    for d, rad in [(4,5),(6,3),(8,1)]:
        seq={r:F(1 if r%8 in (1,7) else -1, r**4) for r in range(-rad,rad+1,2)}
        h={r:prod(seq[x] for x in r) for r in product(seq,repeat=d) if sum(r)==0}
        Q={r:v*v for r,v in seq.items()}
        P={0:F(1)}
        for _ in range(d-2):
            P=multiply(P,Q)
        for m in range(1,rad+2):
            shifted=(2*m,-2*m)+(0,)*(d-2)
            direct=sum(x*h.get(tuple(y-z for y,z in zip(shifted,r)),0)
                       for r,x in h.items())
            C={r:v*seq.get(2*m-r,0) for r,v in seq.items()}
            integral=multiply(multiply(C,{-r:v for r,v in C.items()}),P)[0]
            check(direct == integral and direct >= 0, f"square term d={d}, m={m}")
            checks += 1
    print(f"PASS {checks} exact finite checks of the square identity; these checks are supplementary.")

if __name__ == "__main__":
    certify()
    spot_checks()
