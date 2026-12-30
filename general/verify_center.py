"""Exact auxiliary checks for the positive-curvature construction.

This program tests the constants and a small discrete version of the
translate estimate with score derivatives. It does not expand the long list.
"""
from fractions import Fraction as F
from itertools import combinations, product
from collections import defaultdict

def require(flag, name):
    if not flag:
        raise ArithmeticError(name)

A=[1,3,5,7,11]
def size_checks():
    for a,b in combinations(A,2):
        z=pow(a,-1,b)
        y=(1-a*z)//b
        require(z*a+y*b==1 and max(abs(z),abs(y))<=11, "translation")
    cap=700+71
    N=(1<<cap)+25000
    require(N+1 < 2**772, "length")
    require(44*2**(2*cap)*(N**3+4*N**2)<2**5000, "B3")
    require(25000**3+25000**2 < 2**46, "H'' for added bits")
    require(700-651==49 and 4*(2**49-2**46-2)>0, "curvature margin")
    print("PASS exact common-parameter bounds B1-B3 and 10 Bezout identities")

def mask_law(J):
    # Unnormalised central probability, first derivative and second derivative.
    # For every new variable multiply its two probabilities by 2.
    v={0:(1,0,0)}
    for a,j in product(A,range(J)):
        law=defaultdict(lambda:[0,0,0])
        for x,(p,f,g) in v.items():
            for bit in (0,1):
                sig=2*bit-1
                y=law[x+bit*a*2**j]
                y[0]+=p
                y[1]+=f+sig*p
                y[2]+=g+2*sig*f
        v=law
    return v

def small_model(J):
    # Compute the probability derivatives for a positive weighted sum, once
    # with the carry and once discarding it. The support differs at the edges.
    T=mask_law(J)
    M=11
    weights=[3,16,29]
    b=len(weights)
    N=b+len(A)*J
    maps=[defaultdict(lambda:[0,0,0]) for _ in (0,1)]
    for bits in product([0,1],repeat=b):
        Y=sum(x*w for x,w in zip(bits,weights))
        c,r=divmod(Y,M)
        s=2*sum(bits)-b
        for t,(p,f,g) in T.items():
            for keep,law in enumerate(maps):
                z=law[r,t+keep*c]
                z[0]+=p
                z[1]+=f+s*p
                z[2]+=g+2*s*f+(s*s-b)*p
    for law in maps:
        require([sum(h[j] for h in law.values()) for j in range(3)]==[2**N,0,0], "jet mass")
        require(all(p>0 and abs(f)<=N*p and abs(g)<=N*N*p for p,f,g in law.values()), "bounds")
    x,y=maps
    keys=set(x)|set(y)
    dist=[]
    for i in range(3):
        e=F(sum(abs(x[k][i]-y[k][i]) for k in keys),2**N)
        require(0<e<=F(44*b*b*N**i,2**J), f"mask difference order {i}")
        dist.append(e)
    print(f"PASS scored carry test, J={J}, total rows=2^{N}, "
          f"support union={len(keys)}, exact L1 distances {', '.join(map(str,dist))}")

if __name__=='__main__':
    size_checks()
    for j in (3,7,10):
        small_model(j)
