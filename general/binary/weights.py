"""Random access to the positive integer weights of the 70-dimensional example.

An exact result (odd, shift) means odd * 2**shift. Never expand the latter
product at large indices. The odd coefficient has at most 141313 bits.
No numerical approximation is involved.
"""
from typing import NamedTuple
import argparse

D = 70
R = D-1
DEPTH = 2048
DIGITS = 512
COPIES = 1 << 55
STRIDE = R * DEPTH + 1
MASK = 3*DIGITS
MASKS = R*MASK
ENTRIES = 2*DEPTH-1
BLOCK = MASKS + D*ENTRIES
LENGTH = COPIES*BLOCK + MASK
LONG_COPIES = 1 << 149
LONG_N = LONG_COPIES*BLOCK + MASK
LONG_LENGTH = LONG_N+1
R_EXP = LONG_COPIES*STRIDE + 1024

class Weight(NamedTuple):
    odd: int
    shift: int

    def residue(self, modulus):
        if modulus <= 0:
            raise ValueError("modulus must be positive")
        return self.odd * pow(2, self.shift, modulus) % modulus

    def bits(self):
        return self.shift + self.odd.bit_length()

def offset(s):
    """Position of mixed-radix digit s (1-based) inside one block."""
    return (s-1)*DEPTH + int(s>1)

SUFFIX_UNITS=sum(1 << offset(s) for s in range(2,R+1))

def column(i,j):
    """Coefficient of an original bit in block zero, first coordinate odd."""
    # At coordinate one the modulus is 2^(J+1). The other moduli are 2^J.
    # Extract the common power of two 2^(J-j) before taking representatives.
    if i==D:
        odd=(-R) % (1 << (j+1))
        # Each of the 68 disjoint fields gets exactly j low bits set.
        odd |= (SUFFIX_UNITS << j)-SUFFIX_UNITS
    else:
        odd=1
        if i>1:
            odd |= 1 << offset(i)
    return Weight(odd,DEPTH-j)

def weight(index):
    """Exact one-based weight. The order is fixed by binary/README.md."""
    return raw_weight(index,COPIES)

def raw_weight(index,copies):
    if type(index) is not int or not 1 <= index <= copies*BLOCK+MASK:
        raise ValueError("index out of range")
    group,local=divmod(index-1,BLOCK)
    base=STRIDE*group
    # The final partial block consists of the last three digital masks.
    if local < MASKS:
        digit,bit=divmod(local,MASK)
        return Weight(1,base+offset(digit+1)+bit%DIGITS)
    axis,entry=divmod(local-MASKS,ENTRIES)
    level=1+(entry+1)//2
    odd,shift=column(axis+1,level)
    return Weight(odd,base+shift)

class TwoTerms(NamedTuple):
    """Exact sum of disjoint binary terms. The leading term can be zero."""
    high: Weight
    low: Weight

    def residue(self,modulus):
        return (self.high.residue(modulus)+self.low.residue(modulus))%modulus

    def bits(self):
        return self.high.bits() if self.high.odd else self.low.bits()

def distinct_weight(index):
    """One-based, strictly increasing version in three_points.md, eq. (8)."""
    if type(index) is not int or not 1 <= index <= LONG_LENGTH:
        raise ValueError("index out of range")
    if index==1:
        return TwoTerms(Weight(0,0),Weight(1,0))
    i=index-1
    coeff=LONG_N**2+1+i
    tz=(coeff&-coeff).bit_length()-1
    u=raw_weight(i,LONG_COPIES)
    return TwoTerms(Weight(coeff>>tz,R_EXP+1+tz),Weight(u.odd,u.shift+1))

def describe(v,full):
    if full or v.odd.bit_length()>128:
        value=hex(v.odd)
        value=value if full or len(value)<=70 else value[:34]+"..."+value[-32:]
    else:
        value=str(v.odd)
    return value+" * 2^"+str(v.shift)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index",type=int,nargs="?",default=1,help="one-based index")
    parser.add_argument("--hex",action="store_true",help="show the full odd part in hexadecimal")
    parser.add_argument("--distinct",action="store_true",help="strictly increasing version, eq. (8)")
    parser.add_argument("--mod",type=int,help="also compute the remainder at a positive modulus")
    args=parser.parse_args()
    v=distinct_weight(args.index) if args.distinct else weight(args.index)
    print("length", LONG_LENGTH if args.distinct else LENGTH, "index", args.index)
    print("bit length", v.bits())
    terms = v if args.distinct else (v,)
    print("weight", " + ".join(describe(w,args.hex) for w in terms if w.odd))
    if args.mod is not None:print("remainder",v.residue(args.mod))
