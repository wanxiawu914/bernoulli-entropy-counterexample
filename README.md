# The fair coin need not maximize the entropy of a weighted sum

**Wanxia Wu** · 30 December 2026 · Research draft

[Three-page paper](paper/bernoulli-entropy-counterexample.pdf) · [English proof](general/Proof_in_English.md) · [LaTeX source](paper/bernoulli-entropy-counterexample.tex) · [中文证明](proof.zh.md) · [Explicit examples](examples.md)

Jörg Neunhäuserer asks whether every recursive overlap Bernoulli distribution has entropy concave in its common bias. See [Conjecture 3.1 of arXiv:2609.05546v2](https://arxiv.org/abs/2609.05546v2) and [MathOverflow 514729](https://mathoverflow.net/questions/514729/a-recursive-overlap-construction-of-finite-bernoulli-sum-laws-and-an-entropy-con). This draft gives a counterexample to the universal assertion.

> **Review status.** Generative AI was used to develop the arguments, write the verification programs and prepare the manuscript. The supporting calculations have been replayed. Independent expert review is welcome. No external peer review or formal proof verification is claimed.

## Main result

Let $X_1,\ldots,X_N$ be independent Bernoulli variables, all with the **same** parameter $p$. Put $H_w(p)=H(\sum_i w_iX_i)$, with natural logarithms. There exist strictly increasing positive integers $1=w_1<\cdots<w_N$ and $0<s<1/2$ such that

$$
 H_w(1/2-s)=H_w(1/2+s)>H_w(1/2).
$$

One can additionally require equal sums to come from subsets of equal cardinality. Taking $a_j=1+\sum_{i=1}^j w_i$ recovers the sequence in the question. A right shift has probability $1-p$, so its output law is the reflection of the weighted-sum law. Reflection leaves entropy unchanged.

The [paper](paper/bernoulli-entropy-counterexample.pdf) proves existence without numerical computation. In a torus model, the contributions from ordered pairs of directions all have the same sign. They dominate the remaining curvature terms. A strict midpoint inequality survives passage to finite groups and finally to an ordinary positive integer sum.

## Two reproducible constructions

The [fixed-parameter proof](general/共同参数反例与受限族证明.md) gives explicit estimates using 512 auxiliary directions. A separate construction uses 70 directions and [binary encoding](general/binary/README.md). With $p_\pm=1/2\pm10^{-14}$, the latter gives the following two examples.

| Positive integer weights | Number of bits | Lower bound on $H_w(p_\pm)-H_w(1/2)$ |
|---|---:|---:|
| Repetitions allowed, first weight 1 | $392634\cdot2^{55}+1536$ | $10^{-26}$ |
| Strictly increasing from 1, equal sums imply equal cardinalities | $392634\cdot2^{149}+1537$ | $790$ |

For the first list, $H_w''(1/2)>412$ with respect to $p$, so the fair coin is a strict local minimum. The second list gives a much larger three-point gap. These are upper bounds on the size required for a counterexample. The weight lists are defined by formulas and have not been fully enumerated.

## Verification

Use Python 3.10 or later with the standard library. From the repository root, run

~~~sh
python -B verify.py
~~~

This runs eight verifiers and compares their results with the saved records. For an unchanged ZIP extraction, add the option `--hashes` to check file integrity as well. The checks cover the numerical inequalities, small test models, all 392634 entries in one basic block, the top 1536 weights and selected further indices. The analytic derivations in the papers require separate scrutiny.

To compute a weight by its one-based index, run

~~~sh
python -B general/binary/weights.py 392634 --mod 37
python -B general/binary/weights.py 2 --distinct --hex
~~~

The output retains large powers of two symbolically. The [English construction](examples.md) describes the ordering and the [Chinese verification guide](general/README.md) links the proofs, programs and logs. The [TeX source](paper/bernoulli-entropy-counterexample.tex) can be compiled directly with pdfLaTeX. It contains the complete text and typesets its own running heads.

## Related positive results

The two special cases have independent repositories. Neither is required by the counterexample. The bounds below are those reported in the public drafts for $n\ge1$ and $0<p<1$.

- [Fibonacci-type sequences](https://github.com/wanxiawu914/fibonacci-bernoulli-entropy-concavity) with $a_{n+1}=a_n+a_{n-1}+1$, $a_1=2$ and integer $a_2\ge3$ satisfy $-p(1-p)H_n''(p)>n/20$. [Revised English manuscript](https://github.com/wanxiawu914/fibonacci-bernoulli-entropy-concavity/blob/main/fibonacci_entropy_en_revised.pdf).
- [Square sequence](https://github.com/wanxiawu914/square-bernoulli-entropy-concavity) with $a_n=n^2+1$ satisfies $-p(1-p)H_n''(p)>3/100$. [English manuscript](https://github.com/wanxiawu914/square-bernoulli-entropy-concavity/blob/main/docs/square-entropy-proof.pdf).

These results concern specific choices of the increments. The construction in this repository concerns the quantifier over *all* strictly increasing integer sequences.
