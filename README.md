# Poisson-binomial extrema

## [Sharp local log-concavity at the first descent of a Bernoulli sum](first-descent/)

The paper gives the sharp variance bound, characterizes sequences approaching that bound and determines the unique minimizing multiset for every sufficiently large number of trials. The directory includes the paper, its LaTeX source and exact arithmetic checks.

## [Poisson-binomial density ratios with prescribed mean and variance](two-moments/)

The paper determines all maximizing laws and indices for prescribed positive mean and variance, including ties and finite attainment. The exact search keeps at most $10\lceil\lambda\rceil$ scores for final comparison in its refined mode and at most four for $\lambda\le2$ in its small-mean mode.

[Preprint](two-moments/moments.pdf) · [LaTeX source](two-moments/moments.tex) · [Python search and verification](two-moments/RUN.md)

## Fixed relative variance deficit

[Paper](fixed-deficit/transitions.pdf) · [Source and exact verification](fixed-deficit/README.md)

With $d=1-\operatorname{Var}(X)/\mathbb E X$ fixed and the mean free, the paper determines the sharp Poisson density ratio for every $0<d<1$. In the extended class allowing an independent Poisson term, the optimizing count advances through all positive integers in order. Exactly two laws tie at each transition. Bernoulli sums alone attain the bound exactly for $0<d\le d_1$, and their only attaining law is $\operatorname{Bern}(d)$. The other optimizer at $d_1$ has a positive Poisson component. The paper connects Yang’s classification through $d=0.71$ with the known transitions near one. The accompanying Python checks are part of the proof.

## Direct selection of the winning branch

[Paper](two-branches/two.pdf) · [Algorithm and proof certificates](two-branches/README.md)

At fixed relative variance deficit, one approximate lattice coordinate selects at most two consecutive candidates without a search over the indices. For each pair $k,k+1$, the algorithm compares their scores only within a deficit interval of length less than $0.00115/k^8$. A uniform expansion of every transition places the unique minimum of its scaled sixth-order remainder at index three.

The standard-library Python implementation returns the winning index for rational and real algebraic inputs. Section 6 bounds the bit cost in terms of the input and the gap between adjacent optimized logarithmic scores. Appendix B applies Waldschmidt's Theorem A to give a single-exponential worst-case upper bound in the input length.

## [First-descent minimizers of Bernoulli sums at every length](first-descent-all-lengths/)

This sequel settles the cutoff left open in the [earlier first-descent paper](first-descent/). Four trials must be fair. At lengths 5 through 9 the binomial example of Reynolds minimizes the objective. From length 10 onward the minimum occurs at one large probability and equal smaller ones, with tied modes 1 and 2. The minimizing multiset is unique at each feasible length.

[Paper](first-descent-all-lengths/first-finite.pdf) · [Source and exact verification](first-descent-all-lengths/README.md)

## [Sharp sampling radii and certified localization for Poisson-binomial density ratios](sharp-localization/README.md)

Near the transition from count $k$ to $k+1$, how far can one move a slope measurement while preserving the order of the slopes and two normalized residuals? The sharp radius has scale $k^{-5}$. At the threshold for all indices, only endpoint derivatives at six and seven can tie. Secants preserve strict order. At the larger threshold for eventual ordering, even secants can reverse infinitely many comparisons.

The paper gives a certified correction that reduces a transition bracket of radius $e$ to one of radius $e^2/k^2$. The standard-library Python implementation encloses individual transitions and selects the winning count for rational and isolated real algebraic inputs. The selection cost depends on the gap between the two competing logarithmic scores.

[Paper](sharp-localization/localization.pdf) · [LaTeX source](sharp-localization/localization.tex) · [Algorithm and certificates](sharp-localization/README.md)
