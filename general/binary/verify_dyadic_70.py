"""Exact checks for dyadic_70.md. This does not enumerate the constructed list."""
from fractions import Fraction as F
from pathlib import Path
import runpy

if not __debug__:
    raise RuntimeError("Run without -O so that assertions are evaluated.")

def verify_axis_and_sign():
    program = Path(__file__).with_name("check_fourier70.py")
    checks = runpy.run_path(str(program))
    checks["verify"](70)
    pi_lo, pi_hi = checks["pi_bounds"]()
    assert 32 / pi_lo**4 < F("0.6")**2
    assert pi_hi**2 / 4 < F("2.5")
    assert 1 - F(72, 142) > F("0.49")
    assert 70**2 * 7**2 + 70 * 90 < 2**24
    half = 2**25 * 70 * 69 * F("0.6")**2 * 6 * F(3, 2)**68
    assert half < 2**82
    # (1 + sqrt(2*l)) / l**4 <= 3 / l**3 and zeta(3) <= 1.5
    assert half + 1 + 70 * 69 * 2 * 3 * F(3, 2) < 2**90
    print("weighted coefficient and sign bounds verified")


def verify_mask():
    root_hi = F("1.415")
    assert root_hi**2 > 2
    z_hi = F("0.708")
    assert z_hi**2 > F(1, 2)
    assert F(12, 1) / F(5, 2)**2 < 2
    curvature = 9 * (root_hi + 1)**2 + 9 * root_hi * z_hi * (1 + z_hi) / (1 - z_hi)**2
    assert curvature < 256
    print("three-mask bound verified")

verify_axis_and_sign()
verify_mask()

d, r = 70, 69
j = 2048
p, q, groups = 2**j, 2**512, 2**55
count = groups * (d * (2 * j - 1) + r * 1536) + 1536
assert count == groups * 392634 + 1536 < 2**74
assert r * groups < 2**62
assert d * (2 * j - 1) + 1 < 2**19
assert 3 * q < p
pi_max = F(22, 7)
assert (pi_max / 2)**140 < 2**98
assert 2**82 * 2**98 + 1 + 3 * d * (d - 1) * 3 < 2**190
assert 69 + F(69, 2) < 104
assert d * 104**2 * pi_max**2 / 3 < 2**22
assert r * 1536 < 2**17
assert 12 * pi_max * r < 2**12
err = F(2**196, 2**1024) + F(2**91, 2**1024) + F(2**232, 2**768)
assert err < F(1, 2**530)
assert 4 * pi_max * r < 2**20
err += F(2**100, 2**1024)
assert err < F(1, 2**529)
assert 4 * 2**91 + 16 * 2**182 < 2**190
assert 3 * err * 2**190 < F(1, 2**330)
assert F(12, 10**15) - F(1, 2**330) > F(1, 10**14)
assert r * groups * 2**20 * (count**3 + 4 * count**2) < q
assert F(groups, 10**14) - 256 - 1 > 103
print("dyadic Fourier, carry and length bounds verified")
print("number of bits", count)
