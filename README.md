# Poisson-binomial extrema

## [Sharp local log-concavity at the first descent of a Bernoulli sum](first-descent/)

The paper gives the sharp variance bound, characterizes sequences approaching that bound and determines the unique minimizing multiset for every sufficiently large number of trials. The directory includes the paper, its LaTeX source and exact arithmetic checks.

## [Poisson-binomial density ratios with prescribed mean and variance](two-moments/)

The paper determines all maximizing laws and indices for prescribed positive mean and variance, including ties and finite attainment. The exact search keeps at most $10\lceil\lambda\rceil$ scores for final comparison in its refined mode and at most four for $\lambda\le2$ in its small-mean mode.

[Preprint](two-moments/moments.pdf) · [LaTeX source](two-moments/moments.tex) · [Python search and verification](two-moments/RUN.md)

## Fixed relative variance deficit

[Paper](fixed-deficit/transitions.pdf) · [Source and exact verification](fixed-deficit/README.md)

With $d=1-\operatorname{Var}(X)/\mathbb E X$ fixed and the mean free, the paper determines the sharp Poisson density ratio for every $0<d<1$. In the extended class allowing an independent Poisson term, the optimizing count advances through all positive integers in order. Exactly two laws tie at each transition. Bernoulli sums alone attain the bound exactly for $0<d\le d_1$, and their only attaining law is $\operatorname{Bern}(d)$. The other optimizer at $d_1$ has a positive Poisson component. The paper connects Yang’s classification through $d=0.71$ with the known transitions near one. The accompanying Python checks are part of the proof.
