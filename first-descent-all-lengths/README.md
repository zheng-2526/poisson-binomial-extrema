# First-descent minimizers of Bernoulli sums at every length

[Read the paper](first-finite.pdf) · [LaTeX source](first-finite.tex) · [Exact checker](verify.py) · [Expected output](checks.txt)

This sequel determines the exact cutoff left open in the [earlier paper](https://github.com/zheng-2526/poisson-binomial-extrema/tree/8ae9c30fd7a678a2b2663c832ff8212a71c4f2e9/first-descent). The earlier sufficient range was $n\ge10^{12}$. The minimizer with tied modes first appears at **exactly ten trials**.

For a sum of $n$ independent Bernoulli variables write $f_j$ for its mass at $j$ and $V$ for its variance. Let $D$ be the first index with $f_{D-1}>f_D>0$. At a tie it follows the rightmost mode. The problem is to minimize

$$
K=V\left(1-\frac{f_{D-1}f_{D+1}}{f_D^2}\right)
$$

under $V\ge1$, with zero mass outside the support. The probabilities may include $0$ and $1$. No row is feasible for $n<4$. At every feasible length there is a unique minimizing multiset, all entries are strictly between zero and one, and $V=1$.

| Length | Minimizing probabilities | $D$ | Minimum |
| --- | --- | --- | --- |
| $4$ | All $1/2$ | $3$ | $5/8$ |
| $5\le n\le9$ | All $(1-\sqrt{1-4/n})/2$ | $2$ | $(n+1)/(3(n-1))$ |
| $n\ge10$ | $n-1$ copies of $x$ and one $1-y$ | $3$ | $1-f_2f_4/f_3^2$ |

In the last row, $0<x,y<1/2$ and the masses are evaluated at the unique solution of $(n-1)x(1-x)+y(1-y)=1$ and $f_1=f_2$. The same system has a unique solution in that range of $x,y$ at each length from 5 through 9. There its value is strictly larger than that of the [binomial example of Reynolds](https://doi.org/10.5281/zenodo.23137930). The minima decrease strictly to $1/3$. No finite length attains that infimum.

## Reading guide

- Pages 1–2 state the classification and compare the two candidates near the transition.
- Pages 2–7 prove the local inequalities, handle deterministic trials and derive first and second derivative tests.
- Pages 7–11 exclude higher modes at a minimum.
- Pages 11–15 reduce tied modes to three variables, locate the admissible root and prove the strict comparison. Equation (6.1) gives $x,y$ from the scalar root $T_0$.
- Pages 15–18 specify the exact sign certificates. Page 19 lists the references.

## Checking the proof

The polynomial sign checks are **part of the proof**. Run the following command from this directory with Python 3.10 or later. The script uses only the standard library, takes no inputs and requires no network access. It refuses to run with assertions disabled.

```sh
python -I -B -S verify.py
```

Compare all 28 lines with [checks.txt](checks.txt), allowing for native line endings. The last line should read `All exact sign checks passed.`

| Tests | Function | Paper | Purpose |
| --- | --- | --- | --- |
| A, B | `large_c` | §7.2 | Kernel and derivative bounds for higher modes |
| C | `far` | §7.3 | Four regions excluded by 352, 55, 1 and 84 terminal boxes |
| D | `near` | §7.4 | Strict comparison near the equal lower group and root brackets |
| E | `candidate` | §7.5 | Variance derivative and rational enclosures for selected lengths |

The proof for unbounded lengths uses signs on entire regions. The final numerical table illustrates the transition. Its two integer columns are the floors of $10^8T_0$ and $10^8K_*$ for the tied candidate. The comments referring to `02-high.md` and `04-verification` in the checker refer to the derivations now in §§4 and 7. No separate notes are needed.

## Rebuilding the PDF

Use pdfLaTeX with Latin Modern, the AMS packages, booktabs, microtype, xcolor, fancyhdr, geometry and hyperref. The bibliography is in the [source](first-finite.tex). Run both commands in a directory containing that file.

```sh
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode first-finite.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode first-finite.tex
```
