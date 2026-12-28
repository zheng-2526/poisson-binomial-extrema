# Sharp sampling radii and certified localization for Poisson-binomial density ratios

[Preprint](localization.pdf) · [LaTeX source](localization.tex) · [Selector](locator.py) · [Run all checks](verify.py)

With the relative variance deficit $d=1-\operatorname{Var}(X)/\mathbb E X$ fixed and the mean free, let $C_k(d)$ be the optimized Poisson density ratio on branch $k$. At $d_k$ the maximizing count changes from $k$ to $k+1$. The paper studies the slope of $\log C_{k+1}-\log C_k$ near each such transition and gives exact algorithms for locating the transitions and selecting the maximizing count.

## How close must a sample be?

For each $k$ take an independent derivative or secant slope $u_k$ within $\Lambda/k^5$ of $d_k$. Put $L=\lim u_k$, $v_k=k(u_k-L)$ and $w_k=k^2(u_k-L-1/(6k))$. At the true transitions $u_k$ and $w_k$ decrease strictly, $v_k$ decreases to index six and then increases strictly, and $w_k$ changes sign between three and four.

| Requirement | Sharp coefficient | What happens at equality |
|---|---|---|
| All comparisons from index one | $0.0009987843310216587\ldots$ | Only $v_6=v_7$ is possible, and only for the right endpoint derivative at six and the left endpoint derivative at seven. All nondegenerate secants retain strict order. |
| Eventual order | $0.034267150258064399\ldots$ | Even nondegenerate secants can reverse infinitely many comparisons. |

Sections 3–5 derive the expansion and certify the comparisons. Theorems 3 and 4 give separate estimates for curvature, third derivatives and a ratio of derivatives evaluated at possibly different points. Sections 6 and 7 use the estimates to refine rational brackets and select the winner.

## Run the checks

Use Python 3.10 or newer with the standard library. The checks were tested with CPython 3.14.7. From this directory run

```sh
python -I -B -X utf8 verify.py
```

The driver starts six fresh Python processes with assertions enabled. All computational inputs are included. No network connection or external data files are needed. The final line on success is

```text
PASS: all assertions and all 128 transcript lines agree.
```

| File | What it checks or implements |
|---|---|
| [finite.py](finite.py) | Root brackets, finite interval estimates and the signed tests for the critical pair |
| [coefficients.py](coefficients.py) | Exact Laurent coefficients, gap cancellation and the six seed rows |
| [tail.py](tail.py) | Uniform Taylor enclosures from index 16 and margins for the adjacent comparisons |
| [locator.py](locator.py) | Rational and isolated algebraic selection, brackets and worked examples |
| [checks.py](checks.py) | Error budgets, first-round signs, endpoint decisions and input assumptions |
| [large.py](large.py) | Independent interval checks of the evaluation routines and large-index brackets |
| [enclosure.py](enclosure.py) | Outward-rounded integer interval arithmetic |
| [kernels.py](kernels.py) | Evaluation of the Laguerre polynomial, its derivative, the limiting series and logarithms |
| [expected.txt](expected.txt) | Reference transcript compared after the mathematical checks |

For an individual test, replace `verify.py` in the command with the desired script. Keep assertions enabled. Run `large.py` in its own process because it changes the interval grid. Decimal arithmetic in `finite.py` proposes enclosures. Acceptance uses integer and rational bounds.

## Use the selector

In a Python session started in this directory, try

```python
from fractions import Fraction as Q
from locator import Isolated, bracket, locate

assert locate(Q(9, 10)) == 7
assert locate(Isolated([2, 0, -1], 0, 1)) == 2
for mode in (1, 2):
    lo, hi = bracket(7, 160, mode)
    assert 0 < hi - lo <= Q(1, 2**160)
    assert (locate(lo, mode), locate(hi, mode)) == (7, 8)
```

- `locate(value, mode=2, trace=None)` returns the winning integer. Use an exact `Fraction` in $(0,1)$ or an `Isolated` object. Pass an empty list as `trace` to record the tested triples `(k, lo, hi)`. The optimizing law is specified implicitly by equation (1.3).
- `Isolated(poly, lo, hi)` takes dense integer coefficients in descending order and rational endpoints $0\leq\mathrm{lo}<\mathrm{hi}\leq1$. Leading zeros are allowed. The open interval **must contain exactly one real root in total, and that root must be simple**. Neither endpoint may be a root. The constructor checks the format, bounds and opposite endpoint signs. It assumes the interior isolation condition. Section 7.1 shows how an extra double root can invalidate the answer.
- `bracket(k, bits, mode=2)` returns two rational numbers strictly enclosing $d_k$, with width at most $2^{-\mathrm{bits}}$. Use positive integers for `k` and `bits`. `switches(k, mode=2)` yields successive open brackets starting with the seed.
- One correction takes radius $e$ to $e^2/k$ in mode 1 and $e^2/k^2$ in mode 2. The center can change sides between corrections. Appendix C gives a checked example at $k=8191$ in mode 2. Use both bounds.

## Scope and dependencies

This paper uses the earlier [classification theorem](../fixed-deficit/transitions.pdf) and [uniform displacement and candidate bounds](../two-branches/two.pdf). In a standalone copy, see the fixed revisions of the [classification and its certificates](https://github.com/zheng-2526/poisson-binomial-extrema/blob/afbc65e5a18e4a4744830291d9c850a18a6172cf/fixed-deficit/README.md) and [displacement theorem and its certificates](https://github.com/zheng-2526/poisson-binomial-extrema/blob/afbc65e5a18e4a4744830291d9c850a18a6172cf/two-branches/README.md). This package replays the additional calculations in the present paper.

Theorem 8 bounds the bit cost of enclosing a given transition in terms of the index length and requested precision. The selection costs also depend on the log gap at an unresolved input. A polynomial worst-case bound in rational input length alone remains open here. The cost models specify the integer arithmetic being charged. They give no wall-clock guarantee for an interpreter.

To rebuild the paper, copy `localization.tex` to a separate build directory and run the following command three times there. The bibliography is included in the source.

```sh
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode localization.tex
```
