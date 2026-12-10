# Expected flips at the optimal slope

[Proof](../../notes/fast-fair-extraction.pdf) · [Source](../../notes/fast-fair-extraction.tex) · [Full comparison](../../figures/fair-bit-comparison.png) · [Calculator](../../figures/fair-bit-calculator.html)

The rule takes independent bits with unknown probability $p$ of zero and outputs a sign with equal probabilities. Write $q=1-p$. The initial constant run has length $L$, and the first change arrives at flip $L+1$. We count the extra flips after that change.

$$
R(p)=\mathbb{E}_p[\tau-(L+1)]=\mathbb{E}_p[\tau]-\left(\frac1{pq}-1\right).
$$

Von Neumann has $R(p)=1$. The fast rule has $R(p)\lt 0.0967$ for every bias. The two versions share a short decision tree and differ in how they finish on the exceptional prefixes consisting of $16(i+1)$ equal bits followed by 16 copies of the opposite bit, for integers $i\ge0$.

| Version | Worst total flips | Where to find it |
| --- | --- | --- |
| Critical slope | $T(L)\le C_{\mathrm{opt}}L+78$ | [Analytic construction](../../notes/fast-fair-extraction.pdf), sections 3–7 |
| Elementary | $T(L)\le2L$ except for $T(7)\le24$ | [Python implementation](verify_fast.py), sections 1, 2 and 7 of the note |

The proof uses the critical conformal map and Appendix B of the [capacity paper](../../logarithmic_capacity_fair_extraction.pdf). The executable version uses dyadic merging in place of the analytic completion. The [earlier allowance of 3.5](../../notes/critical-splicing.md) belongs to a separate rule.

## Run the extractor

From the repository root with Python 3.10 or later, provide an iterator of independent input bits. A finite iterator must hold enough bits for the chosen branch.

```python
from scripts.fast.verify_fast import extract

sign, flips = extract(iter([0, 0, 1]))
assert (sign, flips) == (-1, 3)
```

The default uses the faster startup in section 7. With `optimized=False`, block sizes `d=8` and `d=16` give overhead bounds of 0.1612 and 0.1594, respectively, and deadline $2L$ throughout. Their critical completions admit allowances 62 and 78, respectively.

## Verification

Run the checker with assertions enabled. It uses only the standard library.

```sh
python3 scripts/fast/verify_fast.py > /tmp/fast-verification.txt
diff -u scripts/fast/verification.txt /tmp/fast-verification.txt
```

The [transcript](verification.txt) records the following checks.

- For mixed blocks of lengths 4, 8 and 16, pad early decisions to the block boundary and verify sign balance in each class with a fixed number of zeros.
- For the improved startup, check all 65,536 suffixes at $L=7$, recover the continuation counts, and check symmetry of the signed counts at horizon 24. The startup and every later decision have matching complementary branches.
- For the mean bound, clear the positive denominators and use symmetry to reduce to 32 intervals on $[0,1/2]$. The checker verifies all 2,656 strictly positive coefficients of the transformed degree-82 polynomial. The result covers the whole open bias interval.
- For the graph, the sum of the two exceptional-cost bounds is less than $3.633\times10^{-8}$ flips. A second polynomial test verifies all 77 coefficients. The plotted envelope is therefore this close to either mean at every bias.
- Check finite arithmetic in the contour estimates and the integer rounding argument. The analytic estimates and the existence of the computable critical rule use the mathematical proof.

## Reproduce the graph

The optional plotting script requires NumPy and Matplotlib. The tracked figures use Inter for the comparison and DejaVu Sans for the note. If Inter is unavailable the script falls back to DejaVu Sans.

```sh
python3 scripts/fast/draw_figures.py --out build/figures --svg
```

The files are `extra-flips.png` for the README, `fair-bit-comparison.png` for the full comparison, its optional SVG, and `fast-overhead.pdf` for the note. Download [the calculator](../../figures/fair-bit-calculator.html) and open it in a browser to select a bias, compare totals, or zoom in on the fast rule. It works offline.

The first panel compares algorithms that work without knowing the bias. The fast curve uses the section 7 upper bound. The earlier [affine and uniform schedules](../../notes/critical-splicing.md#the-schedules) use the full prescribed number of flips after the change, with $b\approx0.37752462975$ in the floors. These curves use a numerical slope estimate. For [streaming Elias](https://arxiv.org/abs/0910.5952), section III, we measure time to the first bit. Each class of odd size leaves one survivor at depth $n$ before the first output. Factoring the survival sum by the binary digits of $n$ gives the mean

$$
\prod_{j\ge0}\left(1+p^{2^j}+q^{2^j}\right).
$$

The second panel adds two benchmarks with different assumptions. The [known-bias threshold rule](https://en.wikipedia.org/wiki/Fair_coin#A_better_algorithm_when_P(H)_is_known) uses $1/(2pq)$ flips on average when run without an early exit at ties. With a known fair input one can simply take the first bit. The Shannon limit $1/H_2(p)$ is a long-run cost per output bit.
