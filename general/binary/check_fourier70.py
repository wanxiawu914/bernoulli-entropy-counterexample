"""Proof arithmetic for L=2 and d=70 in fourier70.md.
No floating-point operations or external packages.
"""
from fractions import Fraction as Q
from math import comb, isqrt


def arctan(x, terms):
    a = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(terms))
    b = a + (-1)**terms*x**(2*terms+1)/(2*terms+1)
    return min(a,b), max(a,b)


def pi_bounds():
    # Machin formula. tan(4 atan(1/5)) = 120/119.
    a,b = arctan(Q(1,5),18)
    c,d = arctan(Q(1,239),6)
    return 16*a-4*d,16*b-4*c


def integral(k):
    # 2 * integral_0^(1/2) (1 - 6*z^2 + 4*z^3)^k dz
    coefficients = [1]
    for _ in range(k):
        new = [0]*(len(coefficients)+3)
        for j,v in enumerate(coefficients):
            new[j] += v
            new[j+2] -= 6*v
            new[j+3] += 4*v
        coefficients = new
    return sum(Q(v,2**j*(j+1)) for j,v in enumerate(coefficients))


def moment_bound(r,d):
    s = Q(r+1,2*r+1)
    k = d//r
    a = 1/(4*s)
    v = sum(comb(k,j)*(1-a)**(k-j)*a**j*Q(comb(2*j,j),4**j) for j in range(k+1))
    return s**d*v**r


def root_ceil(x):
    scale = 10**35
    v = x*scale**2
    out = Q(1+isqrt(v.numerator//v.denominator),scale)
    assert out*out >= x
    return out


def report(label,x):
    scale = 10**10
    print(label, (x*scale)//1, -((-x*scale)//1))


def verify(d):
    assert __debug__ and d>2 and d%2==0
    pi_lo,pi_hi = pi_bounds()
    assert Q(31415926,10000000) < pi_lo < pi_hi < Q(31415927,10000000)
    assert 1/pi_hi - Q(1,15) > Q(1,4)
    assert pi_hi**2 < 24
    s = Q(2,3)
    delta = Q(d+2,2*d+2)
    j0,j1,j2 = [integral(d-t) for t in (0,1,2)]
    norm = d*s**d*j0
    pos = Q(5,3)*j1/j0
    neg = (d-1)*(2/pi_hi)**4*(12/pi_hi**3)**2*j2/j0
    q4 = moment_bound(2,d)
    q6 = moment_bound(3,d)
    assert pi_lo**4 > 96 and pi_hi < Q(16,5)
    assert (7+3*pi_hi/4)**2 < 90
    kappa = Q(9,4)
    g_same = (Q(d*90**2,2) + d*(d-1)*(Q(5,3)+kappa)**2)*s**d
    g_cross = 2*d*(d-1)*kappa**2*s**d
    d4 = d*9**4*Q(3,5)**(d-1)+3*d*(d-1)*Q(3,2)**2*Q(3,5)**(d-2)
    err_g = (root_ceil(g_same*q6)+root_ceil(g_cross*q6))/(3*(1-delta**2)*norm)
    err_d = root_ceil(d4*q4)/((1-delta**2)*norm)
    total = pos-neg+err_g+err_d
    print("d",d,"L=2; normalized intervals in 1e-10 units")
    report("Jd",j0)
    report("positive upper",pos)
    report("negative magnitude lower",neg)
    report("G remainder upper",err_g)
    report("D remainder upper",err_d)
    report("normalized total upper",total)
    print("guaranteed H''(0) lower in 1e-20 units",((-total)*norm*10**20)//1)
    assert pos < Q(1679,1000)
    assert neg > Q(172,100)
    assert err_g < Q(21,1000)
    assert err_d < Q(19,1000)
    assert total < Q(-4,1000)
    assert -total*norm > Q(12,10**15)
    print("all rational checks passed")


if __name__ == "__main__":
    verify(70)
