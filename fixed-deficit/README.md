# Poisson-binomial density ratios at a fixed relative variance deficit

[Read the paper](transitions.pdf) · [LaTeX source](transitions.tex) · [Exact verification](verify.py) · [Expected output](expected.txt)

For an independent Bernoulli sum $X$ with mean $\lambda>0$ and variance $v$, fix $d=1-v/\lambda\in(0,1)$. The mean and variance may both vary. The paper determines the sharp factor

$$
C(d)=\sup_X\sup_{j\ge 0}
\frac{\Pr(X=j)}{e^{-\lambda}\lambda^j/j!}
$$

over finite sums with probabilities below one. The same value is a maximum if the class allows a summable countable family of trials with probabilities in $[0,1]$ and an independent Poisson term. In this extended class the constraint is $\sum_i p_i^2=d\lambda$.

## Which law attains the bound?

Theorem 1.1 gives an increasing sequence $0=d_0<d_1<d_2<\cdots$ tending to one. For $d_{n-1}<d<d_n$ the unique optimizing law is $X_n(d)$ and its unique optimizing count is $n$. At $d_n$ exactly the two pairs with sizes $n$ and $n+1$ attain the bound. Each transition is transverse and occurs at a transcendental deficit.

The first law is $X_1(d)=\operatorname{Bern}(d)$, with score $C_1(d)=e^d$. For $n\ge 2$ put $a=np(p-d)/d$ and let $R_i$ be the mass at $i$ of $\operatorname{Bin}(n-1,p)+\operatorname{Poi}(a)$. Choose the unique $p\in(d,1)$ satisfying $R_{n-2}=R_n$. Then

$$
X_n(d)=\operatorname{Bin}(n,p)+\operatorname{Poi}(a),\qquad
C_n(d)=\frac{\Pr(X_n(d)=n)}{\pi_{np^2/d}(n)}.
$$

Here $\pi_\mu(n)=e^{-\mu}\mu^n/n!$. Each $d_n$ is specified by $C_n(d_n)=C_{n+1}(d_n)$ in the open interval given by (1.6). For example, $d=4/5$ selects $n=3$ and $d=81/100$ selects $n=4$. The [verification output](expected.txt) gives strict intervals of width $10^{-24}$ for the first six transitions.

**Bernoulli sums alone attain the supremum exactly when $0<d\le d_1$.** The only attaining law in this model is then the single trial. Allowing countably many trials or deterministic successes preserves this statement. For $d>d_1$, finite sums with probabilities strictly below one approximate the supremum while preserving both moments of an optimizing mixed law at every step.

For any real input the formula is finite. Up to $3/5$ use $C_1$. For $d>3/5$ take the maximum over

$$
1\le n\le\max\left\{5,\left\lceil \frac{5}{3(1-d)}\right\rceil-1\right\}.
$$

An effectively specified real algebraic input admits exact comparisons by root isolation and rational enclosures. The result does not give a finite equality test for arbitrary real inputs supplied only by successive approximations.

## Reproduce the computer-assisted proof

Keep [verify.py](verify.py) and [interpolation.py](interpolation.py) together. Run the following command from this directory with Python 3.9 or later. The scripts use the standard library and make no network requests.

~~~sh
python -B verify.py
~~~

The command recomputes all inequalities from integer or rational data. It prints the results to standard output and raises an error if any test remains undecided. Compare the output with [expected.txt](expected.txt). The expected output is a reference for comparison and is never read by the programs.

| Part of the paper | Verification |
| --- | --- |
| Sections 2, 6 and 8, Appendix A | Scalar bounds and 36 polynomial positivity tests using exact interval endpoints and Bernstein coefficients |
| Section 7, Appendix B.1–B.2 | Seven domains with 16,886 terminal boxes, including exclusions, and rigorous bounds for differentiated infinite tails |
| Section 1, Appendix B.3 | Two strict rational endpoint checks for each of the first six transitions |

The derivative and polynomial checks are part of the proof. The six example intervals illustrate the theorem. The classification for all sizes follows from the analytic reductions and the uniform certified inequalities. This is a research manuscript with a computer-assisted proof. It has not been formally verified or externally peer reviewed.

## Rebuild the PDF

Use a current LaTeX installation with the packages named in the preamble. No bibliography processor or shell escape is needed.

~~~sh
pdflatex -no-shell-escape -halt-on-error transitions.tex
pdflatex -no-shell-escape -halt-on-error transitions.tex
~~~

## Relation to earlier work

The [Evidence Press release, project 2](https://evidencepress.org/releases/poisson-binomial-density-ratio/) asks for the sharp factor bracketed in [Anonymous, Proposition 8.1](https://doi.org/10.5281/zenodo.23913938). The fixed-deficit problem differs from prescribing both moments.

- [Yang, Theorem 63](https://github.com/yangyangguang1991-tech/inequality-problems-01/blob/82544c6c3fadd07cd72bc0cb1d8b8af39faac7d8/entries/PC-IP-01-017/proof.md#s080) gives arbitrary-precision evaluation throughout the interval. The [main article](https://github.com/yangyangguang1991-tech/inequality-problems-01/blob/82544c6c3fadd07cd72bc0cb1d8b8af39faac7d8/entries/PC-IP-01-017/article.md) identifies the first transition, gives the classification through $d=71/100$ and proves adjacent transitions with finer corrections sufficiently near one. The present argument covers the intervening range and treats every size in a single classification.
- [He, Theorem 4.1](https://worldresearchstate.com/research/papers/WRS-P009124/v/1/) gives the sharp limiting coefficient as $d$ tends to one. The envelope over the narrower binomial family is discussed in [Dümbgen, Samworth and Wellner, Section 3.1](https://arxiv.org/pdf/1905.03009#page=6).
- The interpolation specializes [Schubr, edition 3, equation (11.3)](https://doi.org/10.5281/zenodo.25644973) to a single Poisson component. Here the prescribed deficit and the equal-mean Poisson denominator enter the derivative inequalities. Section 7 and Appendix B give the details.
