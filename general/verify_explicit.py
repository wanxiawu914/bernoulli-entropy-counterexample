"""Check the explicit finite construction in the companion proof.

The proof is analytic. We check its integer and rational inequalities here.
Small exact examples also test the transformations independently of those
bounds. The exponentially long final list is never enumerated.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from math import comb, factorial, prod, sin, cos, pi
from cmath import exp
from verify_bounds import certify, check

def check_sizes():
    d, D, K, J, B, R = 512, 511, 4096, 2**22, 2**23, 2**36
    lgm, lgta = 1760, -544
    # pi(2^(2B)) >= 2^(2B-1)/(2B), and 2B = 2^24.
    check(2*B+1 < 2**(B-1) and 2*B == 2**24, "prime count setup")
    check(2*B-1-24 > B+1 and lgm+9 < B, "prime count")
    b = d*(4*J-3) + 2*R*D*(2*B)
    check(b < 2**33 + 2**70 and b < 2**71, "A2")
    check(b*2**lgm+1 < 2**1831, "total number of bits")
    # A coefficient exceeds 0.46 by pi<22/7, sqrt(2)>1.414.
    check(F(1414,1000)**2 < 2 and 32*F(1414,1000)/F(22,7)**4 > F(46,100), "a")
    check(comb(510,255)*511 >= 2**510, "binomial lower")
    check(4*d*F(46,100)**1024 * F(2**510,511) > F(1,2**650), "A4")
    check(2*(1+25*d+630*d*d) < 2**31, "half jet scale")
    check(2**31*d*3 < 2**42, "A5 half")
    check(6*d*d*(1+F(2,13)) < 2**22, "A5 integer")
    check(1+2**42+2**22 < 2**60, "A5")
    # Bound products with astronomical exponents via exact base-2 exponents.
    check(60-K//2 == -1988, "high target tail")
    check(2*B*D < 2**33, "grid frequency count")
    check(2+2+2*71+2-R+2*B*D < -3000, "high grid tail")
    pihi=F(22,7)
    # The last row need not be bounded by d in l1. Sum column norms instead.
    check(2*(d-2)+(d-1) < 3*d <= d*d, "l1 bound on B n by column norms")
    check(4*pihi*d*d + (2**33)*pihi*D < 2**50 and B>=J, "A7")
    check(4*pihi*d*d + 1 < 2**30, "sine bound")
    check(50+2*32 < 120, "A8")
    low_exp=(K+2)*D+3*K+120-J
    check(low_exp < -3004, "low angle error")
    check(F(4,3)*pihi**2*D*R < 2**52, "pair mask bound")
    check(2+13-K//2+60 < -1970, "low mask cost")
    check(2**(-1988+3000)+2+2**(-1970+3000)<2**(-1850+3000), "A6")
    check(4*pihi*D<2**14 and 7+60-B//2 < -2000, "quadrature")
    check(4*2**122+2*2**61+4*2**61+1 < 2**128, "partial derivatives")
    check(128-1850+1 < -1700 and -1700 < -651, "A9")
    check((2*b)**4*(2*b+15)<2**364, "fourth derivative")
    tau=F(1,2**(-lgta))
    delta=F(1,2**652)*tau**2-F(2**364,24)*tau**4
    check(delta > F(1,2**1741), "A10")
    check(2**(lgm-1741)-3-3*1831>1, "A1")
    print("PASS explicit constants A1-A10 (exact, no floating-point thresholds)")
    print(f"  b <= {b} < 2^71, N+1 < 2^1831")
    print(f"  combined low-frequency angle error before small factors <= 2^({low_exp})")
    print(f"  entropy increase > {2**(lgm-1741)-3-3*1831} nats for the amplified list")

def crt_positive(row, moduli):
    M=prod(moduli)
    n=sum(x*(M//m)*pow(M//m,-1,m) for x,m in zip(row,moduli))%M
    return n if n else M

def check_crt():
    mods=(3,5,7,11)
    # Two independent blocks with signed steps, repetitions, and a zero residue.
    steps=[(1,3,0,0)]*4 + [(0,0,0,0),(0,0,2,3),(0,0,-2,-3),(0,0,1,2)]
    N=len(steps)
    M=prod(mods)
    u=[crt_positive(row,mods) for row in steps]
    w=[1]+[2*(x+M*(N*N+1+i)) for i,x in enumerate(u)]
    check(all(a<b for a,b in zip(w,w[1:])), "strict ordering")
    sizes={}
    for bit in product([0,1],repeat=N+1):
        value=sum(a*b for a,b in zip(bit,w))
        total=value//2
        rem=tuple(total%mod for mod in mods)
        obs=tuple(sum(x*s[i] for x,s in zip(bit[1:],steps))%mod for i,mod in enumerate(mods))
        check(rem==obs and value%2==bit[0], "CRT and parity")
        check(total//(M*(N*N+1))==sum(bit[1:]), "recover K")
        check(total//M<4*N**3, "carry range")
        check(sizes.setdefault(value,sum(bit))==sum(bit), "same size")
    check(len(sizes) < 2**(N+1), "exercise nontrivial collisions")
    print(f"PASS all {2**(N+1)} inputs of a small CRT construction; {len(sizes)} sums")

def poly_mul(p,q,length=5):
    ans=[F(0)]*length
    for j,x in enumerate(p):
        for k,y in enumerate(q):
            if j+k<length: ans[j+k]+=x*y
    return ans

def check_pair_product():
    for u in [(F(0),F(1),F(1,7)),(F(2,3),F(1,4),F(5,19),F(1,2)),(F(1),F(1),F(2,5))]:
        p=[F(1)]
        for v in u: p=poly_mul(p,[1-v,0,v])
        one=sum(v*prod(1-w for j,w in enumerate(u) if j!=i) for i,v in enumerate(u))
        check(p[1]==0 and 0<=1-p[0]<=min(1,sum(u)), "mask zero and first")
        check(0<=p[2]==one<=min(1,sum(u)), "mask second")
    print("PASS exact paired-bit multiplier and second derivative")

def grid_check():
    # A small cyclic product: directly compare the probability polynomials
    # with Fourier inversion, then test the fourth derivative by a series.
    mods=(5,7,11)
    D=len(mods)
    M=prod(mods)
    raw=[(2,-2,0), (0,2,4), (2,0,-4), (2,-2,0)]
    pairs=[(1,0,0),(0,1,0),(0,0,1),(2,0,0)]
    rows=raw+[v for s in pairs for v in (s,tuple(-x for x in s))]
    start=tuple((-sum(row[a] for row in raw)//2)%mods[a] for a in range(D))
    law={start:[F(1)]}
    for row in rows:
        new=defaultdict(lambda:[F(0)]*5)
        for x,p in law.items():
            for val in (0,1):
                y=tuple((a+val*b)%m for a,b,m in zip(x,row,mods))
                inc=poly_mul(p,[F(1,2),F(2*val-1,2)])
                for r in range(5): new[y][r]+=inc[r]
        law=dict(new)
    check([sum(p[j] for p in law.values()) for j in range(5)]==[1,0,0,0,0], "mass")
    for p in law.values():
        a,b,c,d,e=[p[i]*factorial(i) for i in range(5)]
        # Check the fourth derivative after cancelling the common P'''' log P.
        # P(t) log(P(t)/a) = a (z + z^2/2 - z^3/6 + z^4/12 + ...).
        z=[F(0)]+[x/a for x in p[1:]]
        q=poly_mul(z,z)
        s=poly_mul(q,z)
        u=poly_mul(s,z)
        coeff=a*24*(z[4]+q[4]/2-s[4]/6+u[4]/12)
        formula=e+(4*d*b+3*c*c)/a-6*c*b*b/a**2+2*b**4/a**3
        check(coeff == formula, "fourth derivative identity")
    # This nonessential check alone uses numerical trigonometry.
    err=0.
    def angle(n,x):
        return pi*sum(a*b/m for a,b,m in zip(n,x,mods))
    for n in product(*(range(-(v//2),v//2+1) for v in mods)):
        Fourier=[1+0j,0j,0j]
        def mul(jet):
            a,b,c=Fourier
            x,y,z=jet
            Fourier[:]=[a*x,a*y+b*x,a*z+2*b*y+c*x]
        for row in raw:
            theta=angle(n,row)
            mul((cos(theta),1j*sin(theta),0))
        for row in pairs:
            u=sin(angle(n,row))**2
            mul((1-u,0,2*u))
        direct=[0j]*3
        for x,p in law.items():
            chi=exp(2j*angle(n,x))
            for j in range(3): direct[j]+=chi*float(p[j])*factorial(j)
        err=max(err,max(abs(x-y) for x,y in zip(Fourier,direct)))
    check(err < 1e-10, "finite grid derivative check")
    print(f"PASS exact fourth derivative identities for {len(law)} occupied grid points")
    print(f"PASS supplementary double-precision grid test, {M} characters, max error {err:.3g}")

if __name__ == "__main__":
    certify()
    check_sizes()
    check_pair_product()
    check_crt()
    grid_check()
