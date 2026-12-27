# Poisson-binomial density ratios with prescribed mean and variance

[Read the preprint](moments.pdf) · [LaTeX source](moments.tex) · [Run the exact search](RUN.md)

For independent Bernoulli trials with prescribed mean $\lambda>0$ and variance $v>0$, how large can the probability of a single count be relative to a Poisson law of mean $\lambda$? The quantity of interest is

$$
 F(\lambda,v)=\sup_X \ \sup_{j\ge0}
 \frac{\Pr(X=j)}{\exp(-\lambda)\lambda^j/j!}.
$$

The closure allows a Poisson component and a finite or countable summable sequence of success probabilities in $[0,1]$. The strict model requires all success probabilities to be below one. The paper gives all maximizing laws and indices and determines when the same value can be attained by a finite Bernoulli sum.

## Results

- **Maximizers and attainment** (§§2–5). For $\tau=\lambda-v>0$, each central index admits at most one finite Bernoulli maximizer. At integer mean the supremum requires a positive Poisson component. At nonintegral mean two finite laws of different lengths can tie.
- **Exact search** (§§6–8). The refined search retains at most $10\lceil\lambda\rceil$ scores for final comparison. When $\lambda\le2$, a separate procedure needs at most four. Root counts and derivative tests are counted separately.
- **Large multiplicities** (§§9–10). Even with bounded mean, every sufficiently large integer $m$ can be the unique optimal binomial multiplicity for rational inputs of length $O(\log m)$. Two worked examples include independent interval checks.

If $v=\lambda$, the only law is pure Poisson and every index attains the value 1.

The starting point is [Yang's countable formula and moment-preserving approximations](https://github.com/yangyangguang1991-tech/inequality-problems-01/blob/82544c6c3fadd07cd72bc0cb1d8b8af39faac7d8/entries/PC-IP-01-017/proof.md#s074). Section 1 discusses this and other related results.

## Try a tie

With Python 3.10 or later, run

```text
python -B fast_moments.py 31/22 1829/6292 --small --digits 32
```

The arguments are the mean and variance. The winning law at $j=1$ has three positive parameters, one deterministic. The winning law at $j=2$ has two interior parameters. Their common ratio is $e^{31/22}176/403$. Only the second law remains a maximizer in the strict model.

The program reports all globally maximizing pairs in `winners`. The field `F_interval` is a JSON array of two decimal strings giving the lower and upper bounds, in that order.

The default mode uses the list in Section 2.2. The `--refined` mode uses the individual lists in Section 2.1. The `--small` mode uses the small-mean theorem in Section 8. See [RUN.md](RUN.md) for the output fields, verification commands and examples.

The program accepts rational inputs and uses the Python standard library. Its bit bound is polynomial in the input bit length, the **numerical** value of $\lceil\lambda\rceil$ and the requested precision. This gives a polynomial bound in input length at bounded mean with fixed display precision. The paper also proves decidability for effective real algebraic inputs.

## Build the paper

Run pdfLaTeX twice in this directory. The bibliography is included in the source.

```text
pdflatex -interaction=nonstopmode -halt-on-error moments.tex
pdflatex -interaction=nonstopmode -halt-on-error moments.tex
```
