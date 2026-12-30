# Two explicit lists of positive integer weights

**Wanxia Wu** · 30 December 2026 · Research draft

[Overview](README.md) · [Analytical existence proof](general/Proof_in_English.md) · [Numerical bounds](general/binary/check_points_run.txt) · [Generator](general/binary/weights.py)

This AI-assisted note describes a finite counterexample to [Conjecture 3.1, arXiv:2609.05546v2](https://arxiv.org/abs/2609.05546v2), also posed in [MO 514729](https://mathoverflow.net/questions/514729). The supporting estimates are in the linked proofs. The draft has not undergone external peer review.

All bits are independent and have the same parameter $p$. For a list of length $n$, let $H_n(p)$ be the natural-log entropy of its weighted sum. The corresponding recursive sequence is $a_j=1+\sum_{i\le j}w_i$. These examples use a different construction from the analytical paper.

## First list

Order the following weights as indicated, including all multiplicities. Let

$$
A=2^{55},\qquad L=141313,\qquad o_s=2048(s-1)+\mathbf1_{\{s>1\}}\quad (1\le s\le69).
$$

For each $g=0,\dots,A-1$, include the following block.

1. For $s=1,\dots,69$, include three copies of the list $2^{Lg+o_s+j}$, $j=0,\dots,511$.
2. For $i=1,\dots,70$ and $j=1,\dots,2048$, include the weight

$$
2^{Lg+2048-j}\sum_{s=1}^{69}c_s2^{o_s},
    \quad c_1=(1-70\mathbf1_{\{i=70\}})\bmod 2^{j+1},
    \quad c_s=(\mathbf1_{\{i=s\}}-\mathbf1_{\{i=70\}})\bmod 2^j\quad(s>1).
$$

   Use least nonnegative residues. Use multiplicity one for $j=1$ and two otherwise. Each copy carries an independent bit.

Finally include three copies of the list $2^{LA+j}$, $j=0,\dots,511$. All weights are positive since $c_1$ is odd, and the first weight is 1. The resulting $n=392634\cdot2^{55}+1536<2^{74}$ weights are allowed to repeat. The associated $a_j$ are strictly increasing.

The [finite torus estimate](general/binary/fourier70.md), [carry bound](general/binary/digital_mask.md) and [binary encoding](general/binary/dyadic_70.md) give $H_n''(1/2)>412$, where this derivative is with respect to $p$. In particular, the fair coin is a strict local minimum. For the explicit points $p_\pm=1/2\pm10^{-14}$, put $\tau=2\cdot10^{-14}$, $b=392634$, $h_0=1536$, $N=Ab+h_0$. The [three-point argument, equation (7)](general/binary/three_points.md) gives

$$
H_N(p_\pm)-H_N(1/2)>
 \frac{(A\,10^{-14}-256)\tau^2}{2}
 -\frac{160(Ab^2+h_0^2)\tau^4}{24}
 -(N+1)A\,2^{-492}.
$$

For $A=2^{55}$ the right side exceeds $10^{-26}$.

## Second list

To obtain strictly increasing weights as well, repeat the recipe with $A=2^{149}$. Denote the resulting weights by $u_1,\dots,u_N$. Put $R=2^{LA+1024}$, so $\sum_i u_i<R$. Take

$$
w_1=1,\qquad w_{i+1}=2[(N^2+1+i)R+u_i]\qquad (1\le i\le N).
$$

The new sum determines the first bit by parity. After removing that bit and dividing by 2, its remainder modulo $R$ is the old sum, and its quotient records both $\sum_i X_i$ and $\sum_i iX_i$, since the latter is smaller than $N^2+1$. Hence equal sums imply equal cardinalities. The old lower bound exceeds $1300$, and the extra information has entropy at most $\log[2(N+1)(N(N+1)/2+1)]<508$. Thus

$$
H_{N+1}(p_\pm)-H_{N+1}(1/2)>790 .
$$

The [weight generator](general/binary/weights.py) and [rational checks](general/binary/check_points.py) use a compact representation. The full lists have not been enumerated. These examples give upper bounds on the length needed for a counterexample.
