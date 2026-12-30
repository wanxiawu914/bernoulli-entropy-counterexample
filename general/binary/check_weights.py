"""Independent check of all one-block weights and the block repetition."""

from weights import D,R,DEPTH,DIGITS,STRIDE,COPIES,MASKS,BLOCK,LENGTH,weight

def check(ok,label):
    if not ok:raise ArithmeticError(label)

def verify():
    check((D,R,DEPTH,DIGITS,COPIES)==(70,69,2048,512,2**55),'parameters')
    p=2**2048
    moduli=[2*p]+[p]*68
    starts=[1]
    for x in moduli:starts.append(starts[-1]*x)
    check(starts[-1]==1 << STRIDE,"stride")
    check(BLOCK==392634 and LENGTH==14146130688743898613248,"length")
    check(LENGTH<2**74,"length bound")
    i=0
    def match(v):
        nonlocal i
        i+=1
        a,b=weight(i)
        check(a>0 and (a&1) and b>=0 and a.bit_length()<=STRIDE,"exact form")
        check((a<<b)==v,"weight "+str(i))
    for s in range(R):
        for rep in range(3):
            for j in range(512):
                match(starts[s]*(1<<j))
    check(i==MASKS,"mask count")
    # Compute the original mixed-radix formula, without factoring out any
    # powers of two. lambda is represented by twice its entries.
    for axis in range(1,71):
        directions=[1 if axis<70 else -69]
        directions+=[2*(int(axis==s)-int(axis==70)) for s in range(2,70)]
        nonzero=[(m,B,l) for m,B,l in zip(moduli,starts,directions) if l]
        for j in range(1,2049):
            den=2**(j+1)
            # Each prefix product B is a power of two, so shifting by its
            # exact exponent implements the same product on long integers.
            v=sum(((m*l//den)%m) << (B.bit_length()-1) for m,B,l in nonzero)
            match(v)
            if j>=2:match(v)
    check(i==BLOCK,"original count")
    for g in [1,17,2**27+9,COPIES-1]:
        for j in [1,512,513,1536,MASKS,MASKS+1,MASKS+2,MASKS+3,BLOCK-2,BLOCK]:
            a=weight(j)
            b=weight(g*BLOCK+j)
            check(b.odd==a.odd and b.shift==a.shift+g*STRIDE,"copy shift")
            for m in [17,1000,1000003]:
                check(b.residue(m)==(a.residue(m)*pow(starts[-1],g,m))%m,"copy residue")
    for t in range(3*512):
        check(weight(COPIES*BLOCK+t+1)==(1,COPIES*STRIDE+t%512),"top digit")
    check(weight(1)==(1,0),"first")
    for edge in (0,LENGTH+1):
        try:weight(edge)
        except ValueError:pass
        else:raise ArithmeticError("index bound")
    print("PASS all",BLOCK,"weights of one complete block against the defining integer formula")
    print("PASS group shifts, residues, first weight and all 1536 top weights")
    print("Total number of weights:",LENGTH)
    print("Last weight is 2 raised to the power",weight(LENGTH).shift)
    print("The full list is specified by repetition and was not enumerated.")

if __name__=="__main__":verify()
