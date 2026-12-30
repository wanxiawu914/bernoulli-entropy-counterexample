"""Alternative bound for d=70. Independent of check_fourier70.py.

All checks use integer arithmetic. The optional finite-depth tests compare
the signed densities of each individual bit with the triangular-wave formula.
"""
from fractions import Fraction as Q
from math import comb, prod


def check_spatial_formula(J):
    # Each chain is a uniform choice among n subintervals of length 2^(-J)
    # with a uniform residual position. Two residuals give a cardinal tent.
    # Therefore the two densities agree everywhere iff they agree at the knots.
    n = 2**(J-1)
    P = 4*n
    size = 2*n*n
    signs = [[0]*P for _ in range(J)]
    baseline = [0]*P
    for top in (-1,1):
        for u in range(n):
            digits = [top]+[2*((u >> (J-j)) & 1)-1 for j in range(2,J+1)]
            for v in range(n):
                m = (top*(n//2)+u+v-(n-1)) % P
                baseline[m] += 1
                for j,sgn in enumerate(digits):
                    signs[j][m] += sgn
    for k in range(P//2+1):
        x = Q(2*k,P)
        g = max(-1,min(1,2-4*x))
        assert Q(P*baseline[k],size) == 1+g
        for j,counts in enumerate(signs,1):
            observed = Q(P*(counts[k]-counts[(k+P//2)%P]),2*size)
            if j == 1:
                expected = min(4*x,1,4*(1-x))
            elif Q(1,4) <= x <= Q(3,4):
                T = Q(1,2**(j-1))
                z = (x-Q(1,4)) % T
                expected = 4*min(z,T-z)
            else:
                expected = 0
            assert observed == expected


def check_bounds():
    assert __debug__
    # atan(1/2) + atan(1/3) = pi/4.
    def partial(r,k):
        return sum(Q((-1)**j,r**(2*j+1)*(2*j+1)) for j in range(k))
    pi_lo,pi_hi = [4*(partial(2,k)+partial(3,k)) for k in (6,7)]
    assert Q('3.14') < pi_lo < pi_hi < Q('3.142')
    assert Q('3.14')**4 > 96
    assert (7+3*Q('3.142')/4)**2 < 90
    assert 1/Q('3.142')-Q(1,15) > Q(1,4)
    assert 69*2304/Q('3.142')**10-Q(5,3) > Q('.028')
    beta = Q(4,5)*prod(Q(2*j,2*j+1) for j in range(1,69))
    assert beta > Q(1,12)
    d = 70
    s = Q(2,3)
    assert d*s**d/12 > Q('2.75e-12')
    main = Q('.028')*Q('2.75e-12')
    m = sum(comb(23,j)*6**(23-j)*comb(2*j,j) for j in range(24))
    assert m == 18837619856943087816000 and 5*m < 10**23
    B0 = s**d*(d*90**2//2+d*(d-1)*Q(9,4)**2)
    B1 = 2*d*(d-1)*Q(7,12)**2*s**d
    B4 = (d*Q(14,9)*Q(3,5)**(d-1)
          +3*d*(d-1)*Q(7,18)**2*Q(3,5)**(d-2))
    R2 = Q(3,5)**d/25
    R3 = Q(4,7)**d/125
    roots = list(map(Q,('3.82e-4','4e-5','1.37e-6','3.45e-9','2.79e-10')))
    for value,bound in zip((B0,B1,B4,R2,R3),roots):
        assert 0 < value < bound**2
    b0,b1,b4,r2,r3 = roots
    gap = Q('.74')
    assert 1-Q(36,71)**2 > gap
    assert (b0+b1)*r3/(3*gap) < Q('5.31e-14')
    assert b4*r2/gap < Q('.64e-14')
    assert main-Q('5.31e-14')-Q('.64e-14') == Q('1.75e-14')
    # Weighted l^1 bound for output Fourier coefficients.
    assert 1+7+23+49*d == 3461
    assert 3461*70*Q(3,5)*278*2**34 + 2**14 < 2**60
    assert 1+4*Q(1,6)*d*(d-1)*Q(7,5) < 2**14
    assert 4+Q(8,3)+56*d < 4000
    high = 2*3461*4*d*(d-1)**2*Q(3,5)**2
    low = 4000*d*Q(3,5)*2
    assert (high+low)*2**34 < 2**66
    assert d*d*Q(7,18) < 44**2
    assert 1+3*1611+3*89+6*44**2 < 2**15
    assert Q(1,2**46) < Q('1.75e-14')
    print('J_68 >',beta,'> 1/12')
    print('Both moment brackets <=',str(m)+'/10^23 < 1/5')
    print("H''(0) > (7.70 - 5.31 - 0.64) * 10^-14 = 1.75 * 10^-14")
    print('Weighted absolute Fourier bound < 2^60')
    print('Depth error < 2^(66-J). Uniform error 2^(-61) preserves the sign.')


if __name__ == '__main__':
    for J in range(2,9):
        check_spatial_formula(J)
    print('Individual bit densities checked exactly at every knot, 2 <= J <= 8.')
    check_bounds()
