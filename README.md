# A Critical Linear Bound with Logarithmic Savings for Glazer's Time-Limited Fair-Coin Problem

## Abstract

Let a coin have unknown bias `p in (0,1)`, and let `L` be the length of its maximal initial constant run. This repository accompanies a deterministic, bias-independent fair-bit extractor satisfying

```text
T(L) <= ceil(C_* L)
T(L) <= C_* L - log_5(L) + 6
C_* = 1 + 2 log(phi)/log(5) = 1.597987435665...
phi = (1 + sqrt(5))/2.
```

The construction separately balances every dyadic block at common horizon `2N`. For `N <= L < 2N`, with `N >= 2` a power of two, the exact blockwise guarantee is

```text
s_N = max(0, floor(log_5(N)) - 3)
T(L) <= min(2N, ceil(C_* L) - s_N).
```

The argument is uniform for dyadic `N >= 128`; the six smaller blocks have exact integer certificates. The leading coefficient `C_*` is optimal for all separately balanced horizon-`2N` rules, without assuming complement symmetry, and the lower bound persists with `o(N)` additional horizon. The manuscript also bounds the possible logarithmic saving, extends the fairness statement to exchangeable binary sources with almost surely finite initial run, and characterizes why powers of two are the admissible block lengths at horizon `2N`.

## Manuscript and source

- [Research draft PDF](deterministic_von_neumann_fair_extractor.pdf)
- [LaTeX source](deterministic_von_neumann_fair_extractor.tex)
- [Exact verifier](scripts/verify_glazer_critical.py)
- [Finite packet certificates](scripts/certificates/finite_blocks.json)
- [Recorded verification output](scripts/verification_output.txt)
- [Supplementary exact checks](scripts/supplementary_checks.py)
- [Formalization plan](FORMALIZATION_PLAN.md)
- [Formalization ledger](FORMALIZATION_LEDGER.csv)

The manuscript is a research draft dated September 20, 2026. It has been model-assisted and internally audited, but is not yet independently peer reviewed or formally verified.

## Follow-up research on the unrestricted affine constant

For a pathwise deadline `T(L) <= C L + D` with finite additive constant `D`, a separate research note brackets the unrestricted infimum between **1.375 and 1.380** and characterizes it by logarithmic capacity. The construction at `C = 1.380` is an existence result with an unspecified startup allowance. For rules that must separately balance every group `[N,4N)`, the note proves an irrational lower bound of **1.550520198955…**. Its sharpness for that class remains open. These are model-assisted research results awaiting independent review. [Proof (PDF)](notes/global-affine-constant.pdf) · [LaTeX source](notes/global-affine-constant.tex)

The upper and lower numerical bounds use rational polynomials and outward-rounded interval arithmetic. The second command checks a smaller certificate for the unrestricted coefficient 1.4.

```sh
python3 scripts/check_capacity_bracket.py
python3 scripts/check_global_domain.py
```

## Follow-up research on grouped blocks

A separate research note gives a deterministic extractor with `T(L) <= ceil(317 L / 200)` for every positive run length. It balances pairs of consecutive dyadic blocks and gives the unrestricted lower bound `16/13 <= C_opt` for the infimum of affine coefficients. These results are model-assisted research drafts. [Proof (PDF)](notes/grouped-extractor.pdf) · [LaTeX source](notes/grouped-extractor.tex) · [Exact checker](scripts/check_grouped_extractor.py)

Run the follow-up checks from the repository root with Python 3.10 or later and assertions enabled.

```sh
python3 scripts/check_grouped_extractor.py scripts/verify_glazer_critical.py 4 16 64 256
python3 scripts/check_grouped_extractor.py scripts/verify_glazer_critical.py 1024 --reserve-only
```

## What is improved over the earlier critical-bound draft

The leading constant remains

```text
C_* = 1 + 2 log(phi)/log(5).
```

The revised theorem strengthens the earlier ceiling bound in several directions:

- a logarithmic saving `T(L) <= C_* L - log_5(L) + 6` while preserving separate fairness within each dyadic block;
- optimality of the leading coefficient for the full separately balanced horizon-`2N` class, not only complement-symmetric packet rules;
- persistence of that lower bound under `o(N)` additional horizon;
- an exact deadline inequality restricting second-order logarithmic improvements;
- extension from fixed-bias i.i.d. inputs to exchangeable binary sources with almost surely finite initial run;
- a necessity-and-sufficiency explanation for dyadic block lengths at horizon `2N`, together with a two-output-bit obstruction.

The paper does **not** claim unrestricted optimality among all globally fair extractors when imbalance may cancel between different dyadic blocks.

## History and related work

Elliot Glazer posed the time-limited problem on Puzzling Stack Exchange in August 2024, initially for a loaded six-sided die and with a bonus asking for the best linear efficiency constant:

- [Elliot Glazer, “Extracting a fair coin flip from a biased die, with a time limit”](https://puzzling.stackexchange.com/questions/127763/extracting-a-fair-coin-flip-from-a-biased-die-with-a-time-limit).

There are two historical conventions for the parameter called `n`, differing by one. To avoid ambiguity, write `n_SE` for the Puzzling/Stack Exchange convention and `n_AMM` for the *Monthly* convention. In Glazer's Puzzling post and Wagon's answer, `n_SE` counts flips **through the first change**, so `n_SE=L+1`. In *Monthly* Problem 12592, the critical value `n_AMM` is the length of the maximal initial constant run, so `n_AMM=L`.

Thus the conversion is:

```text
n_SE = L + 1
n_AMM = L
2 n_SE - 2 = 2L     = 2 n_AMM
2 n_SE - 3 = 2L - 1 = 2 n_AMM - 1
```

Charles Wang proposed a `2 n_SE - 2` construction; Glazer pointed out a flaw in the initially posted version, and Wang edited the answer to make the recursion greedy. That corrected construction is valid and gives `2L`. Wang also proposed a recursive binary refinement with asymptotic coefficient `7/4`, but that refinement was later found to be invalid; Wagon's later account records that Peter Winkler pointed out the error and Wang acknowledged it. Stan Wagon later reported using the problem as a Macalester Problem of the Week; his posted answer describes recursive submissions and a formulaic construction found with Winkler, giving `2 n_SE - 3 = 2L - 1` in the binary case.

Glazer subsequently posed the coin version as **Problem 12592** in *The American Mathematical Monthly*, March 2026. In that formulation `n_AMM=L`, so the requested bounds `2 n_AMM` and `max(2, 2 n_AMM - 1)` are exactly Wang's corrected `2L` bound and the Wagon--Winkler `2L-1` bound, expressed in the *Monthly* convention:

- Elliot Glazer, Problem 12592, in D. H. Ullman, D. J. Velleman, S. Wagon, and D. B. West, “Problems and Solutions,” *American Mathematical Monthly* **133** (2026), no. 3, 290–300, p. 291, [doi:10.1080/00029890.2026.2599721](https://doi.org/10.1080/00029890.2026.2599721).

The manuscript also cites the classical biased-source extraction literature of von Neumann, Hoeffding–Simons, Elias, Stout–Warren, Peres, Juels–Jakobsson–Shriver–Hillyer, and Pae–Loui. Those works largely optimize expected source cost, block efficiency, entropy efficiency, or related random-number-generation criteria; the present paper instead studies a pathwise worst-case deadline indexed by the observed initial-run length.

## Reproducible exact checks

Python 3.10+ is sufficient; the verification code uses only the standard library. Do not use Python's `-O` flag because assertions are part of the checker.

```sh
python3 scripts/verify_glazer_critical.py
python3 scripts/verify_glazer_critical.py \
  --check-certificate scripts/certificates/finite_blocks.json
python3 scripts/verify_glazer_critical.py --extra 128 256 512 1024 \
  --export /tmp/finite_blocks.json
python3 scripts/supplementary_checks.py
```

The verifier's SHA-256 digest is

```text
07801d62aedf91b87e122bd96f53a9bd450d64dd4e265caaff364f3da0dced61
```

which is the digest recorded in the manuscript. The extended run checks 471,442 packet sites for `N=1024`; all supplied checks use exact integer or rational arithmetic.

Compile the manuscript with:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error deterministic_von_neumann_fair_extractor.tex
```

## Formalization status

No Lean formalization is claimed. `FORMALIZATION_PLAN.md` records a proposed decomposition of the proof, and `FORMALIZATION_LEDGER.csv` inventories the numbered mathematical statements and auxiliary obligations. They are planning documents only.

## Citation

Citation metadata is provided in [`CITATION.cff`](CITATION.cff). The draft does not yet have an arXiv identifier or DOI.

## License

Code and repository infrastructure are provided under the [MIT License](LICENSE). The mathematical manuscript remains attributable to Christopher D. Long as stated in the paper.
