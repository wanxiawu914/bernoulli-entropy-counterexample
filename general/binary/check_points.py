"""Three-point proof checks. Standard library, exact rational arithmetic.
These tests cover numerical bounds and small analogues, not all possible inputs.
"""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import prod
import weights as w

if not __debug__:
    raise RuntimeError("Run without -O to keep all proof checks active.")

def bounds():
    b,h,tau=392634,1536,F(2,10**14)
    assert (b,h)==(w.BLOCK,w.MASK)
    assert 68*2**20 < 2**27 and b<2**19
    assert F(b**3+4*b*b,2**485) < F(1,2**400)
    assert F(12,10**15)-F(1,2**330)-F(1,2**400)>F(1,10**14)
    assert 1+F(72,142)+F(1,2**529)<2
    assert 1/(1-b*tau)<2 and 1/(1-tau*tau)<F(4,3)
    # e > 5/2, log(8) < 3 and log(B) < 2^18.
    assert F(12,1)/F(5,2)**2 < 2
    assert F(4*2**36,2**485)<1
    assert 2+9+1<4**2
    assert 3*F(4,3)**2 < 16
    # sqrt(24) < 5, sqrt(6) < 5/2 and sqrt(2) < 3/2
    assert 5**2>24 and F(5,2)**2>6 and F(3,2)**2>2
    k=(4*5+4*F(5,2)+6)*F(4,3)**2+24*F(3,2)*F(4,3)+32
    assert k<160
    print("PASS probability, logarithm, derivative, fourth-order and rounding bounds")
    for a,target in [(2**55,F(1,10**26)),(2**149,F(1300))]:
        n=a*b+h
        diff=(F(a,10**14)-256)*tau**2/2-F(160,24)*(a*b**2+h**2)*tau**4-F((n+1)*a,2**492)
        assert diff>target
        print("groups =",a,"bits =",n)
        print("lower bound in 1e-32 units (rounded down):",diff*10**32//1)
        print("strictly exceeds",target)
    assert n==w.LONG_N and n+1==w.LONG_LENGTH and n+1<2**168
    assert 168+511 < 1024 and w.R_EXP==141313*a+1024
    assert 2*(n+1)*(n*(n+1)//2+1)<2**508
    assert 1300-508>790
    assert 1000*(141313*a+1532)<361*(n+1)
    print("PASS strict increase, quotient ranges and support bound for the distinct list")
    print("distinct list length",n+1)

def check_generator():
    # Generate widely separated entries without forming 2**R_EXP.
    n=w.LONG_N
    assert w.distinct_weight(1).residue(10000)==1
    for k in [0,w.LONG_LENGTH+1]:
        try:w.distinct_weight(k)
        except ValueError:pass
        else:raise ArithmeticError("invalid index accepted")
    for i in [1,2,w.MASKS,w.MASKS+1,w.BLOCK-1,w.BLOCK,w.BLOCK+1,
              2**139*w.BLOCK+26, n-1537, n-1536, n-1535, n-1, n]:
        a,j=divmod(i-1,w.BLOCK)
        block=w.weight(j+1)
        v=w.distinct_weight(i+1)
        assert v.low.odd==block.odd and v.low.shift==block.shift+141313*a+1
        assert v.high.odd << (v.high.shift-(w.R_EXP+1)) == n*n+1+i
        assert v.low.bits()<v.high.shift and v.bits()==(n*n+1+i).bit_length()+w.R_EXP+1
        for m in [2**32,3**11,1000003]:
            raw=block.residue(m)*pow(2,141313*a,m)
            expected=2*((n*n+1+i)*pow(2,141313*2**149+1024,m)+raw)%m
            assert v.residue(m)==expected
    print("PASS distinct generator boundaries and modular values")

def small_model():
    # Two independent groups, each with two extra low bits and one other bit.
    # Exact integer counts represent probabilities with a common denominator.
    # Entropy comparison then reduces to an integer-product comparison.
    base=4
    raw=[1,2,3,4,8,12,16,32]
    n=len(raw)
    R=1+sum(raw)
    lifted=[1]+[2*((n*n+1+i)*R+v) for i,v in enumerate(raw,1)]
    assert all(a<b for a,b in zip(lifted,lifted[1:]))
    for good,total in [(1,3),(1,2),(2,3)]:
        real,ideal,decoded=Counter(),Counter(),{}
        for x in product((0,1),repeat=n):
            count=good**sum(x)*(total-good)**(n-sum(x))
            first=x[0]+2*x[1]+3*x[2]
            next_w=x[3]+2*x[4]+3*x[5]
            top=x[6]+2*x[7]
            s=first+base*next_w+base**2*top
            s0=first%base+base*(next_w%base)+base**2*top
            real[s]+=count
            ideal[s0]+=count
            assert s==sum(y*z for y,z in zip(raw,x))
            for bit in (0,1):
                value=bit+sum(y*z for y,z in zip(lifted[1:],x))
                q,remainder=divmod(value//2,R)
                K,I=divmod(q,n*n+1)
                assert (value%2,K,I,remainder)==(bit,sum(x),sum(j*z for j,z in enumerate(x,1)),s)
                assert decoded.setdefault(value,bit+sum(x))==bit+sum(x)
        assert sum(real.values())==sum(ideal.values())==total**n
        # H(real) >= H(ideal).
        assert prod(c**c for c in real.values())<=prod(c**c for c in ideal.values())
    print("PASS exact entropy comparison, decoding and same-size property in small models")

if __name__=="__main__":
    bounds()
    check_generator()
    small_model()
