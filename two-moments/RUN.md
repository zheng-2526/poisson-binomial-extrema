# Exact fixed-moment density ratios

Use Python 3.10 or later. The scripts use only the standard library and run offline. Run the commands from the directory containing this file.

## Quick start

```text
python -B fast_moments.py 31/22 1829/6292 --small --digits 32
python -B fast_moments.py 7/5 89/250 --refined
python -B fast_moments.py 4/3 1e-80 --tau --digits 96
python -B -m unittest -v test_cli
```

The first two arguments are the mean $\lambda$ and variance $v$. With `--tau`, the second argument is $\tau=\lambda-v$. Integers, fractions and decimal strings are read as exact rationals. Use fractions or strings in the Python API to avoid rounding a decimal input to binary floating point.

The first example has two winning distributions. The law with two nonzero Bernoulli parameters wins at $j=2$. A different law with one deterministic success and two interior probabilities wins at $j=1$. Both have ratio $e^{31/22}176/403$. Only the first law attains the value when all success probabilities must be below one.

## Problem and output

For independent summands $X=\mathrm{Poi}(a)+\sum_i\mathrm{Bern}(p_i)$, allow $a\ge0$, a finite or countable summable sequence $0\le p_i\le1$, and prescribed positive mean and variance. The program maximizes

$$
 \frac{P(X=j)}{e^{-\lambda}\lambda^j/j!}
$$

over the laws and all nonnegative integer indices. The input must satisfy

$$
0\le\tau\le\lfloor\lambda\rfloor+(\lambda-\lfloor\lambda\rfloor)^2,\qquad \tau < \lambda.
$$

- Each entry in `winners` describes a distribution and a maximizing index. The law is $t+\mathrm{Bin}(m,x)+\mathrm{Bin}(h,y)+\mathrm{Poi}(a)$. Omit the first binomial when `m` is null or zero. A null `m` indicates positive Poisson intensity. Pure Poisson returns one symbolic entry for all indices.
- In `ratio`, evaluate the expression as $\exp(\mathrm{exp})\,\mathrm{base}^{\mathrm{power}}\,\mathrm{factor}$. The large power is kept symbolic. Algebraic quantities are displayed as rational or quadratic expressions. The exact comparisons select the winners independently of `--digits`. The two decimal endpoints in `F_interval` have outward rounding and width at most two units in the last place.
- `finite` requires a finite Bernoulli sum with $a=0$. `strict_finite` additionally requires $t=0$. `strict_closure` allows a Poisson component but requires $t=0$. The values `attained`, `supremum_only` and `infeasible` distinguish the three cases. When a finite maximum exists, `min_trials` counts nonzero Bernoulli parameters including deterministic successes.

## Choosing a search

| Option | JSON mode | Scope | Scores retained for comparison |
|---|---|---|---|
| Default | C1 | All feasible inputs | At most $5(j-t)+1$ per mixed branch, plus the finite and shifted cases |
| `--refined` | D1 | All feasible inputs | At most $10\lceil\lambda\rceil$ in total |
| `--small` | F5 | $0<\lambda\le2$ | At most four in total, with no Sturm chain |

In a mixed branch $L=\lambda-t,\ Q=\tau-t>0,\ Q < h < H=L^2/Q$. The default and refined modes use a polynomial recurrence and Sturm counts to split the integer grid. The small-mean mode uses a single-peak test at index 2. Searching a peak can take $O(\log(2+\lceil H\rceil))$ derivative sign tests even when just two adjacent scores survive.

The `counts` object reports the uncompressed score count within the selected mode, the number actually scored, comparison and sign-test counts, and the largest requested binary precision. The three modes start with different lists. The precision counters do not include internal guard bits.

## Replaying a complete record

Use `--certificate` when creating a record. The default display omits the branch trace. Give `--verify` a complete record, including its original input, mode and precision. It recomputes the search and compares every JSON field.

```text
python -B fast_moments.py --verify examples/algebraic-tie.json
python -B fast_moments.py --verify examples/interior80.json
python -B fast_moments.py --verify examples/target80.json
```

To create a new record in a POSIX shell, use

```sh
python -B fast_moments.py 7/5 89/250 --refined --certificate > result.json
python -B fast_moments.py --verify result.json
```

In PowerShell, choose UTF-8 explicitly.

```powershell
python -B fast_moments.py 7/5 89/250 --refined --certificate | Set-Content -Encoding utf8 result.json
python -B fast_moments.py --verify result.json
```

## Independent checks of the two large examples

```text
python -B check_giant.py 80 --certificate examples/interior80.json
python -B check_giant.py --target 100000000000000000000000000000000000000000000000000000000000000000000000000012345 --certificate examples/target80.json
```

Here `check_giant.py --certificate FILE` reads an existing record. The checker uses integer intervals, explicit tail bounds, and specialized derivative inequalities for $5/4\le\lambda\le13/10$ and $0<\tau\le1/100$. It imports none of the search code. It checks all reported mathematical claims for these families, including the winning law, exact score expression, decimal enclosure, and attainment flags. Use the separate replay commands above to check search metadata, traces and counters. Both checks take the mathematical candidate classification as given.

For `interior80.json` the input is $D=10^{80},\ \tau=1/D,\ \lambda=3-\lfloor\sqrt{3}\,D^2\rfloor/D^2+1/D$. The unique maximizing law has $t=0,\ j=2$ and

```text
h = 42955048690136826826531081495460913025819559310862733559979433790782366154264337
```

For `target80.json` the construction prescribes $h=10^{80}+12345$. Both examples have a positive Poisson component. If the checker returns `scale_exponent` equal to $q$, divide each scaled integer by $10^q$ to read the interval endpoints. The score gaps concern the other entries in the central candidate list.

The Python functions `check_giant.family(80)` and `check_giant.target_family(10**80+12345)` return pairs $(\lambda,\tau)$. The function `fast_moments.solve(lam, lam-tau, digits=96)` returns the full record. The optional keywords `refined=True` and `small=True` are mutually exclusive.

Keep the JSON as UTF-8 text when moving records between commands. Use Python's `json` module to inspect very large integers. Other readers may reject or round them. In particular, PowerShell's `ConvertFrom-Json` can reject the scaled integers in the independent proof output.

## Limits

The implementation accepts rational moments. The bit bound is polynomial in the rational input length **and** $\lceil\lambda\rceil$, plus the requested display precision. Large means can be expensive even if the input strings are short. Scientific notation is charged at the size of the resulting rational. Arbitrarily long output strings are subject to the host Python integer-to-decimal conversion limit, available through `sys.get_int_max_str_digits()` on versions exposing it. Long numerators, denominators and JSON integers can reach that limit. The program leaves the interpreter setting unchanged. Memory, time and precision requirements also depend on score separation. The independent whole-list oracle in `reference.py` is for small tests only.
