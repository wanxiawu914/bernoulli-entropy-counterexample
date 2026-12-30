# The fair coin need not maximize the entropy of a weighted sum

**Wanxia Wu** · 30 December 2026 · Research draft

[Three-page PDF](../paper/bernoulli-entropy-counterexample.pdf) · [LaTeX source](../paper/bernoulli-entropy-counterexample.tex) · [Explicit examples](../examples.md) · [Overview](../README.md)

This note addresses Jörg Neunhäuserer's [Conjecture 3.1, arXiv:2609.05546v2](https://arxiv.org/abs/2609.05546v2) and [MathOverflow 514729](https://mathoverflow.net/questions/514729/a-recursive-overlap-construction-of-finite-bernoulli-sum-laws-and-an-entropy-con). All logarithms are natural.

> **AI disclosure.** Generative AI was used to develop the mathematical argument and prepare this note. It is a draft for independent review and has not undergone external peer review.

**Claim.** There exist positive integers $1=w_1<w_2<\cdots<w_b$ and $0<s<1/2$ for which, with independent $X_i\sim\operatorname{Bernoulli}(p)$,

$$
H_w(1/2-s)=H_w(1/2+s)>H_w(1/2),
 \qquad H_w(p)=H\left(\sum_i w_iX_i\right).
$$

The equality follows by complementation. The strict inequality rules out concavity. Taking $a_i=1+\sum_{j\le i}w_j$ gives the recursion in the question, up to reflecting the probability vector. The sequence can be continued arbitrarily after the offending index.

The proof constructs a torus model in which a term from the second derivative of the density outweighs the positive quadratic term in the second derivative of negative entropy. We then keep a strict three-point inequality while passing to finite groups and to ordinary integer sums.

## 1. Three Fourier series at the fair coin

Put $t=2p-1$. Let $d$ be a sufficiently large even integer, $D=d-1$, $b_i=e_i-e_d$ for $i<d$, and

$$
B=[b_1,\ldots,b_{d-2},\tfrac12\textstyle\sum_{i<d} b_i],\qquad v_i=B^\top e_i .
$$

Label characters of $\mathbb T^D$ by $k=Bn$, $n\in\mathbb Z^D$. These labels run exactly once over the vectors of sum zero that either have all entries integral or all entries in $\mathbb Z+1/2$. Indeed, twice the last column minus the sum of the others gives $b_{d-1}$, and the last column represents the half-integral coset.

For every $i$ and $1\le j\le J$, use $\ell_j$ independent steps $2^{-j}v_i(X-1/2)$, with $\ell_1=1$ and $\ell_j=4$ for $j\ge2$. All bits have the same parameter. The Fourier transform is

$$
P_{J,t}(k)=\prod_{i,j}
 \left(\cos(\pi k_i/2^j)+\mathrm i t\sin(\pi k_i/2^j)\right)^{\ell_j}.
$$

Take its value and its first two $t$-derivatives at zero, then let $J\to\infty$ coefficient by coefficient. These limits exist by summability of the angles for fixed $k$. Denote the corresponding Fourier series by

$$
1+h,\qquad l,\qquad j_*+K,
$$

with $K$ the integral-frequency part of the last series. All integrals on tori use normalized Haar measure. We use a positive sign in the Fourier transform.

At any nonzero integral label with a nonzero even coordinate, some layer contributes four zero factors. If all nonzero coordinates are odd there are at least two of them, each contributing one zero. Thus the only nonconstant integral-frequency contributions are

$$
\widehat K(m(e_i-e_j))=2\rho\,m^{-8},
 \qquad i\ne j,\qquad m=1,3,5,\dots,\qquad \rho=(2/\pi)^8 .
$$

Here we used $\prod_{j\ge2}\cos(\pi x/2^j)=\operatorname{sinc}(\pi x/2)$, with $\operatorname{sinc}z=\sin(z)/z$. The two vanishing factors multiply to $t^2$.

On the half-integral coset put $r_i=2k_i$. Write

$$
a=32\sqrt2/\pi^4,\qquad c_r=r^{-4}\operatorname{sgn}\cos(\pi r/4),\qquad
 U=\sum_{i,j}\ell_j\tan(\pi r_i/2^{j+1}),\quad
 V=\sum_{i,j}\ell_j\tan^2(\pi r_i/2^{j+1}).
$$

Direct differentiation gives

$$
\widehat h(k)=a^d\prod_i c_{r_i},\qquad
 \widehat l(k)=\mathrm i U\widehat h(k),\qquad
 \widehat j_*(k)=(V-U^2)\widehat h(k).
$$

We have $|U|\le25\sum_i |r_i|$ and $0\le V\le5\sum_i r_i^2$. For each odd $r$, the absolute tangent is at most $2^j$ for $j\le\lceil\log_2 |r|\rceil$ by the distance to a pole, and at most $2|r|2^{-j}$ thereafter. For the square bound use $1+\sum_{j\ge2}\tan^2(\pi r/2^{j+1})\le\operatorname{sinc}(\pi r/4)^{-2}=\pi^2r^2/8$.

These bounds give absolute convergence for each fixed $d$. Moreover, with sums over signed odd integers,

$$
\|h\|_\infty\le(a\sum_r |r|^{-4})^d <0.95^d.
$$

For example $\sum_{r>0,\ r\ {\rm odd}}r^{-4}\le1+3^{-4}+3^{-3}/6$. The argument only needs the three series at zero and makes no density assumption for the infinite biased expansion.

## 2. The sign

Use normalized integration $\langle\cdot\rangle$ on the circle and set

$$
Q(\theta)=\sum_r c_r^2 e^{\mathrm i r\theta},\quad
 C_m(\theta)=\sum_r c_r c_{2m-r} e^{\mathrm i r\theta},\quad
 W=a^{2d}\langle Q^{d-2}\rangle>0 .
$$

The real function $Q$ is raised to an even power. Extracting a constant term to enforce $\sum r_i=0$ gives, for $s=0,2,4$,

$$
\sum_k|\widehat h(k)|^2\sum_i|r_i|^s
 =d a^{2d}\left\langle Q^{d-2}Q\sum_r |r|^s c_r^2 e^{\mathrm i r\theta}\right\rangle
 =O(dW).
$$

The implicit constants are absolute since both remaining factors are uniformly bounded. By Parseval the phase terms cancel, giving

$$
\int l^2+\int j_*h=\sum_k V|\widehat h(k)|^2=O(dW).
$$

The fourth moment bound and $(\sum|r_i|)^4\le d^3\sum |r_i|^4$ also give
$\|l\|_2^2+\|j_*\|_2\|h\|_2=O(d^2W)$.

At a frequency of the form above, convolution gives

$$
\widehat{h^2}(m(e_i-e_j))=a^{2d}\langle |C_m|^2 Q^{d-2}\rangle\ge0.
$$

In the convolution the two distinguished coordinates give conjugate factors because $c_{-r}=c_r$. All other coordinates give squares. For $m=1$ the term $r=1$ has modulus one and the rest have total modulus at most
$2\sum_{j\ge1}(4j^2-1)^{-4}\le(2/81)(1+1/7)<0.04$.
Consequently

$$
\tfrac12\int Kh^2\ge (0.96)^2\rho\, d(d-1)W .
$$

Finally $\int Kh=0$ by disjoint Fourier support and $\|K\|_\infty=O(d^2)$. Expanding the logarithm to order two in the $K$ term and to order one in the $j_*$ term gives

$$
\mathcal F:=\int\frac{l^2}{1+h}+\int(j_*+K)\log(1+h)
 =\int l^2+\int j_*h-\tfrac12\int Kh^2+O(0.95^d d^2 W)<0
$$

for all sufficiently large even $d$. The error follows by bounding it by
$2\|h\|_\infty(\|l\|_2^2+\|j_*\|_2\|h\|_2+\|K\|_\infty\|h\|_2^2)$.
Fix such a $d$.

## 3. Returning to finitely many independent bits

Smooth the finite $J$ model by a wrapped independent Gaussian of covariance $\sigma^2(1-t^2)I_D$. The resulting positive density $g_t$ has coefficients $P_{J,t}(Bn)e^{-b_n(1-t^2)}$ with $b_n=2\pi^2\sigma^2|n|^2$. The first two parameter derivatives of $P_{J,t}$ are bounded by a quadratic polynomial in $|n|$ independently of $J$, by summing the absolute sines of the angles. At fixed $\sigma>0$, Gaussian domination therefore gives uniform convergence of the three series at zero as $J\to\infty$. Their limiting coefficients are

$$
e^{-b_n}\widehat{1+h},\quad e^{-b_n}\widehat l,\quad
 e^{-b_n}(\widehat j_*+\widehat K+2b_n\widehat{1+h}).
$$

As $\sigma\downarrow0$ these converge in $\ell^1$ to the three original coefficient sequences by absolute summability and boundedness of $be^{-b}$. This includes the parameter dependence of the smoothing.

Since $1+h$ is bounded away from zero, first choose small positive $\sigma$, then large finite $J$, so that for $\mathcal H(t)=-\int g_t\log g_t$ one has

$$
-\mathcal H''(0)=\left.\left(\int(g'_t)^2/g_t+\int g''_t\log g_t\right)\right|_{t=0}<0 .
$$

Fix $0<t_*<1/2$ and $\Delta>0$ such that the mean of $\mathcal H(\pm t_*)$ exceeds $\mathcal H(0)$ by more than $2\Delta$.

For odd integers $M_a$ use the grid $G=\prod_{a=1}^D\mathbb Z/M_a\mathbb Z$, scaling coordinate $a$ by $1/M_a$. Round each step vector in grid units to the nearest even integer in each coordinate so that centering the bit adds just a grid translation. Replace the Gaussian by $\lfloor2\sigma^2 M_a^2\rfloor$ independent pairs with steps $+1,-1$ in each grid coordinate $a$. The bits in each pair again have the same $p$ as all other bits. The Fourier multiplier in that coordinate is

$$
\big[1-(1-t^2)\sin^2(\pi n_a/M_a)\big]^{\lfloor2\sigma^2 M_a^2\rfloor}
 \longrightarrow e^{-2\pi^2\sigma^2(1-t^2)n_a^2}.
$$

For $|n_a|\le M_a/2,\ |t|\le1/2$ this is bounded by $e^{-3\sigma^2 n_a^2}$ once the moduli are large. Thus Fourier inversion gives uniform convergence on the grids to the continuous density at the three fixed parameters. By Riemann sums the grid entropy minus $\log |G|$ converges to $\mathcal H$. Each such joint grid output has a midpoint deficit exceeding $\Delta$ once the smallest modulus is sufficiently large.

## 4. One ordinary integer sum

Take $m$ independent grid models using $mD$ different odd primes in $[m,2m^2]$ as their moduli. For large $m$ there are enough primes, as follows from $4^k/(2k+1)\le\binom{2k}{k}\le (2k)^{\pi_{\rm pr}(2k)}$ with $k=m^2$. For the upper bound each prime contributes at most $2k$ to the binomial coefficient by the factorial valuation formula. There are $b=O(m^5)$ bits altogether.

Write $M$ for the product of all moduli. Drop fixed translations. By the Chinese remainder theorem give each bit a representative $u_i\in[1,M]$ with the prescribed steps in its own grid and zeros in all other grids. Take weights $u_i+(i-1)M$. The ordinary sum modulo $M$ records exactly the joint grid outputs. Its quotient by $M$ takes at most $1+b(b+1)/2$ values. Thus the ordinary sum has a midpoint deficit at least

$$
m\Delta-\log(1+b(b+1)/2)>0
$$

for large $m$. Doubling these strictly increasing weights and prepending a single weight 1 costs at most $\log2$ in this estimate. This proves the claim with $s=t_*/2$.

One can also force equal sums to come from equal cardinalities by adding a common constant greater than the total of the integer weights before doubling. This additionally records the number of chosen bits and costs at most $\log(b+1)$, which still leaves a strict inequality.
