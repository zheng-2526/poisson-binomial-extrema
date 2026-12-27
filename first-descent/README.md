# Sharp local log-concavity at the first descent of a Bernoulli sum

[Read the paper](first-descent.pdf) or [inspect the LaTeX source](first-descent.tex).

The paper answers [Reynolds's question](https://doi.org/10.5281/zenodo.23137930) in equation (1.4) and the paragraph after Proposition 1.2. For a finite sum of independent Bernoulli variables with variance at least one, the first descent is the first **strict** drop between positive masses. At a tie it follows the rightmost mode.

## Reading guide

- Pages 1–3 prove that the variance times the normalized Turán deficit at this index has infimum 1/3. No finite sum attains it.
- Pages 4–5 characterize all sequences approaching 1/3, allowing the length to vary. If `r` counts the probabilities above 1/2 in each row, the mass at `r+1` must eventually be at least that at `r`. The paper gives an example showing why convergence to Poisson with mean one after translation alone is insufficient.
- Pages 6–9 identify the unique minimizing multiset for each sufficiently large length. It has variance one and tied modes 1 and 2. The first two corrections to 1/3 are $16/(27n)$ and $283/(243n^2)$.
- Pages 9–11 give a sharper bound at a mode and all its equality cases. With deterministic trials allowed, a minimum exists at every length $n\ge4$. At length four only the fair row is feasible and the minimum is 5/8.
- Page 11 also combines [Schubr's convexity result](https://doi.org/10.5281/zenodo.25644555) with the modal estimate to give $\kappa_n\ge 1/(3-4/n)$ for $n\ge4$. Its first correction has coefficient $4/9$, below the sharp $16/27$.
- Page 12 lists the references. Pages 13–15 give an optional proof that $n\ge10^{12}$ suffices for the large-length result. The least possible cutoff is undetermined here.

## Rebuilding the paper

Use a standard LaTeX installation with pdfLaTeX, Latin Modern, the AMS packages, booktabs, microtype, xcolor, fancyhdr, geometry and hyperref. Run both commands in the directory containing the source. The bibliography is embedded.

```sh
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode first-descent.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode first-descent.tex
```

To build the main text and references alone in a separate PDF, run this command twice in a POSIX shell or PowerShell.

```sh
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -jobname=main-only '\def\OmitQuantitativeAppendix{1}\input{first-descent.tex}'
```

## Exact arithmetic

Run [the checker](exact_checks.py) with Python 3.10 or later. It uses the standard library and requires no data files. Compare standard output with [the expected output](expected.txt), allowing for native line endings.

```sh
python -I -B -S exact_checks.py
```

The checker enumerates all unordered rows of lengths 1 through 6 on the grid of multiples of 1/6, skipping rows of zero variance. It tests the descent bound, coordinate estimates, modal equality cases and propagation. It checks polynomial identities on interpolation grids and solves the two candidate equations through degree two in the Taylor variable. It also recomputes the two direction examples, the linear comparison by signed Poisson shifts and the scalar margins used in the appendix.

A failed check raises an exception even with Python optimization enabled. Successful execution ends with `PASS`. The paper supplies the proofs for arbitrary rows, including the uniform bounds that justify the appendix's endpoint arithmetic.
