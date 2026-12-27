# Direct localization of Poisson-binomial density-ratio maximizers

[Paper](two.pdf) · [Main source](two.tex) · [Appendix A](shape-appendix.tex) · [Appendix B](separation-appendix.tex) · [Python implementation](locate.py)

For a sum $X$ of independent Bernoulli variables and an optional independent Poisson variable, fix $d=1-\operatorname{Var}(X)/\mathbb E X$ in $(0,1)$. The mean $\lambda$ is positive and finite. We maximize the ratio of a point probability to the Poisson point probability with mean $\lambda$.

The [classification at fixed relative variance deficit](https://github.com/zheng-2526/poisson-binomial-extrema/tree/2184eb739734f6c3c6a1eddb8c8fad4ee249c74e/fixed-deficit) gives the possible winners and their order. This paper gives a direct rule for finding the winning index without searching the indices. It uses Theorem 1.1, Lemma 5.1 and Sections 8.1–8.3 of that classification.

## What the rule guarantees

For $d\le3/5$, return index one. Otherwise let $z$ be the positive root of $(1/2-z)I_0(z)+zI'_0(z)=0$, and put $w=z/(1-d)-(6z+7)/12$. Given **any** rational approximation to $w$ with absolute error at most $1/4$, add $1/2$, take the floor and clamp the result below by one. The resulting integer $k$ and its successor contain all winners. For each pair, the algorithm compares the two optimized scores only within a deficit interval of length less than $0.00115/k^8$.

The proof locates every transition $d_h$ by

$$
\frac{z}{1-d_h}=h+\sum_{i=0}^5 a_i h^{-i}+q_h h^{-6}.
$$

Theorem 1 gives a uniform pair of bounds. Appendix A shows that $q_1>q_2>q_3$ and $q_h$ increases strictly from $h=3$ to its limit. It gives the thresholds $0.019<q_1<0.020$ and $0.011974<q_h<0.013026$ for all $h\ge2$. The error after the quadratic displacement term is positive through $h=19$ and negative for every $h\ge20$.

## Use the locator

Run with Python 3.9 or later from this directory. Only the standard library is needed.

~~~python
from fractions import Fraction
from locate import Isolated, locate

locate(Fraction(99, 100))                   # 79
locate(Isolated([2, 0, -1], 0, 1))          # 2, at d = sqrt(2)/2
locate(1 - Fraction(1, 10**20))            # 78997842134356795815
~~~

Pass an exact fraction or a dense descending list of integer polynomial coefficients with rational isolating endpoints in $[0,1]$. For the latter, the interval must contain exactly one root, which must be simple. Both endpoints must be nonroots. The program checks their signs and assumes the isolation promise. The optional argument `trace=True` displays the retained indices.

The output is the unique winning integer at that algebraic input. At $n=1$ the maximizing law is $\operatorname{Bern}(d)$. At $n\ge2$ it is $\operatorname{Bin}(n,p_n)+\operatorname{Poi}(np_n(p_n-d)/d)$, with $p_n$ the unique interior stationary point in (1). The count is $n$. For Bernoulli sums alone the sharp factor is attained exactly through the first transition. For general real inputs the two-candidate rule still applies, including ties. A stream of rational approximations alone need not settle equality.

## Bit cost

Section 6 gives schoolbook bit bounds $O(M_Q^4)$ for rational and $O(M_A^6)$ for algebraic input. Both parameters include the precision $S$ needed to resolve the actual difference of adjacent optimized **logarithmic** scores. The program determines sufficient precision adaptively.

Appendix B applies [Waldschmidt's Theorem A](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/JAustralMS25-1978-445-465.pdf#page=7) to obtain a **single-exponential worst-case upper bound** in the input length. Let $m$ be the length of the dense coefficient list minus one, $H_0$ the maximum coefficient bit length and $E_0$ the total bit length of the isolating endpoints. For a reduced fraction $u/v$ use $vX-u$ with endpoints zero and one for this accounting.

When the comparison runs, put $N=k+1$ and $B=H_0+\log(2mN)$. Theorem 4 gives

$$
S=O\!\left(\frac{m^3N^7B^2}{\log(2mNB)}\right).
$$

In every case the decision costs $2^{O(2+m+H_0+E_0)}$ bit operations. This covers the winning integer and an implicit description of the optimizer. The estimates imply no polynomial bound in input length alone.

## Verify the calculations

Run these commands in the indicated order to reproduce the accompanying text outputs. The expected files use UTF-8 and LF line endings. Normalize CRLF to LF before byte comparison on Windows.

~~~sh
python -B -X utf8 uniform.py
python -B -X utf8 formal.py
python -B -X utf8 verify_shape.py
python -B -X utf8 locate.py
python -B -X utf8 crosscheck.py
~~~

| File | Expected output | Role |
| --- | --- | --- |
| [uniform.py](uniform.py) | [uniform.txt](uniform.txt) | Thirty directed finite comparisons and two interval Taylor calculations covering all $h\ge16$ |
| [formal.py](formal.py) | [formal.txt](formal.txt) | Exact Laurent forms of the six coefficients, including the sensitivity test in Section 6.1 |
| [verify_shape.py](verify_shape.py) | [verify_shape.txt](verify_shape.txt) | A separate certificate for the shape theorem using 31 exact specializations, 16 finite pairs and complex disk estimates on the full tail |
| [locate.py](locate.py) | [locate.txt](locate.txt) | Examples with rational and algebraic inputs |
| [crosscheck.py](crosscheck.py) | [crosscheck.txt](crosscheck.txt) | Threshold equalities, six early switches, short sums and both sides of the transition at $k=10^{20}$ |

The first three files are self-contained proof calculations. The selector imports the Laurent recurrence. The last file exercises the implementation, with expected signs obtained separately. In particular it restricts the Taylor bounds from Section 5 to $0<s\le1/4096$ and checks large-index inputs at scaled offsets within $10^{-8}$ of $0.0125$ and $0.01302595$. Both require a score comparison. The proof of the sharper thresholds is independent of those tests.

To rebuild the paper, keep all three TeX files together and use a LaTeX installation with the packages named in the preamble.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error two.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error two.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error two.tex
~~~

The source suppresses time-dependent PDF metadata and trailer identifiers under pdfTeX. Byte comparison is intended for the same TeX distribution and fonts.

## Earlier results

Yang already gives [full-range approximation](https://github.com/yangyangguang1991-tech/inequality-problems-01/blob/82544c6c3fadd07cd72bc0cb1d8b8af39faac7d8/entries/PC-IP-01-017/proof.md#L295-L376), [late adjacent candidates](https://github.com/yangyangguang1991-tech/inequality-problems-01/blob/82544c6c3fadd07cd72bc0cb1d8b8af39faac7d8/entries/PC-IP-01-017/article.md#L458-L478), [transverse crossings](https://github.com/yangyangguang1991-tech/inequality-problems-01/blob/82544c6c3fadd07cd72bc0cb1d8b8af39faac7d8/entries/PC-IP-01-017/article.md#L524-L540), [local analyticity and arbitrary-order recursion](https://github.com/yangyangguang1991-tech/inequality-problems-01/blob/82544c6c3fadd07cd72bc0cb1d8b8af39faac7d8/entries/PC-IP-01-017/article.md#L546-L577) and [the sign of the first correction](https://github.com/yangyangguang1991-tech/inequality-problems-01/blob/82544c6c3fadd07cd72bc0cb1d8b8af39faac7d8/entries/PC-IP-01-017/article.md#L616-L624). His [numerical checks](https://github.com/yangyangguang1991-tech/inequality-problems-01/blob/82544c6c3fadd07cd72bc0cb1d8b8af39faac7d8/entries/PC-IP-01-017/Switch-Checks.py#L31-L79) use the positive short-sum recurrence. Analyticity implies an asymptotic $O(h^{-8})$ deficit window after fifth-order displacement truncation. The explicit bounds for every index, the minimum at three and the costed decision rule require further control.

For the pure binomial model, [Dümbgen, Samworth and Wellner, Section 3.1, equation (9)](https://arxiv.org/pdf/1905.03009#page=6) attribute the piecewise linear log envelope to Christensen et al. (1995). The paper also discusses [Schubr's return series and complex tail estimates](https://research.luminaryoddities.org/LO-2026-0352/v/3/files/global_maximizers_of_standardized_bernoulli_point_probabilities_ed3.pdf#page=15), [Johansson's rigorous hypergeometric summation](https://arxiv.org/pdf/1606.06977#page=7) and [Kawamura et al. on analytic maximization](https://arxiv.org/pdf/1211.4974#page=28).

This is a computer-assisted research manuscript. It has not undergone external peer review or formal verification.
