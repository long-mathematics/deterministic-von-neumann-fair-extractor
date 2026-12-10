# Deterministic von Neumann Fair Extraction: Optimal Pathwise Deadlines

Let a coin have unknown bias `p in (0,1)`, with independent, identically distributed tosses. We seek a deterministic stopping rule, independent of `p` and using no external randomness, that outputs one bit. The two outputs must have equal probability for every `p in (0,1)`, and the rule must terminate on every nonconstant infinite binary sequence.

Let `L >= 1` be the length of the maximal initial constant run: the first change occurs at toss `L+1`. Write `T(L)` for the worst-case number of tosses over all sequences with that run length, for either initial symbol. The bounds below are pathwise, not expected stopping-time bounds.

The main problem is the unrestricted affine deadline. Two related formulations impose separate fairness within each dyadic block or remove the additive startup allowance.

## 1. Unrestricted affine deadline (main problem)

Find the infimum `C_opt` of all coefficients `C` for which there exist a single deterministic fair extractor and a finite constant `D` satisfying

```text
T(L) <= C L + D    for every L >= 1.
```

**Assumptions:** the extractor and constants must work for every unknown bias and every nonconstant sequence. The constant `D` may depend on the chosen extractor and coefficient, but not on the bias, run length or input sequence. Fairness is global; neither individual run lengths nor individual dyadic blocks are required to balance separately.

**Original conjecture:** `C_opt = 1`, meaning that every coefficient greater than 1 is achievable with some finite additive allowance. The coefficient 1 is the elementary lower limit because a fair rule cannot stop before the first change.

**Current result:** the December 1, 2026 research note establishes

```text
1.375 <= C_opt <= 1.380.
```

More precisely, it constructs a rule at `C = 69/50` with a finite, existential startup allowance, and rules out a rule at `C = 11/8` with any finite additive constant. Thus the original conjecture is contradicted by the current research results (subject to independent verification). Even the earlier unrestricted lower bound of 16/13 in the grouped-block note excludes 1.

### Exact characterization by logarithmic capacity

The central theoretical result for the unrestricted affine problem is an exact geometric characterization of the optimal coefficient, not merely a pair of numerical bounds.

For a complex variable `z` and a real parameter `b > 0`, define

```text
S(z) = |z| + |1-z|
K_b = {0} union {1/[z(1-z)] : min(|z|, |1-z|) S(z)^b >= 1}.
```

Write `cap(K_b)` for the logarithmic capacity of this compact set. The theorem states

```text
C_opt = 1 + inf {b > 0 : cap(K_b) >= 1}.
```

The sets `K_b` are filled Jordan compacta symmetric about the real axis and strictly nested as `b` increases. Logarithmic capacity measures their size in the sense of potential theory (equivalently, the leading coefficient of the normalized exterior conformal map is the reciprocal of the capacity).

The theorem gives matching necessary and sufficient conditions away from the threshold:

- **Obstruction:** if `cap(K_b) < 1`, no globally fair deterministic extractor admits the affine coefficient `1+b` with any finite additive constant.
- **Construction:** if `cap(K_b) >= 1`, every coefficient `1+b'` with `b' > b` is achievable with a finite additive constant.

The lower-bound argument combines analytic continuation of signed probability generating functions, parity constraints on integer Taylor coefficients and Hankel determinants. The upper-bound argument constructs an analytic target using monic polynomial approximation, represents it by real Bernstein packets and rounds the packets to integer signings while preserving parity, capacity constraints and exact global fairness.

In particular, the problem of determining the optimal affine coefficient is reduced to a one-parameter problem in classical potential theory. The characterization concerns the **infimum**: it does not assert that the critical coefficient itself is attained or that the startup allowance can be chosen uniformly as the coefficient approaches the threshold.

### Certified numerical bounds and remaining questions

The bracket `1.375 <= C_opt <= 1.380` is certified using two degree-16 monic rational polynomials and outward-rounded interval arithmetic on the full boundary curves. For the lower endpoint, a polynomial has maximum modulus strictly below one on `K_(3/8)`. For the upper endpoint, a polynomial has all its roots strictly inside `K_(19/50)` and minimum boundary modulus strictly greater than one. These strict polynomial inequalities give the lower and upper tests, respectively, directly.

The remaining questions include sharpening the capacity threshold, determining its arithmetic nature, deciding attainment at the endpoint, obtaining an explicit startup allowance for the 1.380 construction, and studying the best second-order stopping-time term. The geometric characterization alone does not resolve the uniform zero-additional-constant problem in Section 3.

[Research note (PDF)](notes/global-affine-constant.pdf) · [LaTeX source](notes/global-affine-constant.tex) · [Capacity certificate checker](scripts/check_capacity_bracket.py) · [Simpler 1.4 certificate checker](scripts/check_global_domain.py)

## 2. Individually balanced dyadic blocks (sharp coefficient)

Impose the additional requirement that for every dyadic block `N <= L < 2N`, where `N = 2^k` and `k >= 0`, the probability of outputting heads on that block must equal the probability of outputting tails on that block, for every bias. Equivalently, the output is fair conditional on the initial run length belonging to any one dyadic block. No cancellation of imbalance between different blocks is allowed.

**Result:** the optimal leading coefficient under this requirement is

```text
phi = (1 + sqrt(5))/2
C_* = 1 + 2 log(phi)/log(5) = 1.597987435665...
```

The construction gives both

```text
T(L) <= ceil(C_* L)
T(L) <= C_* L - log_5(L) + 6.
```

At common horizon `2N`, for a dyadic `N >= 2` and `N <= L < 2N`, the exact blockwise guarantee is

```text
s_N = max(0, floor(log_5(N)) - 3)
T(L) <= min(2N, ceil(C_* L) - s_N).
```

The September 20, 2026 manuscript proves optimality without complement symmetry at horizon `2N`, including robustness under `o(N)` additional horizon. Section 5 of the [grouped-block note](notes/grouped-extractor.pdf) removes the common-horizon assumption entirely: any affine deadline on all sufficiently large individually balanced dyadic blocks, with arbitrary finite per-level deadlines and without complement symmetry, must have `C >= C_*`. Thus the leading coefficient is sharp for separate dyadic balance itself, not merely for the particular construction.

The construction is uniform for dyadic `N >= 128`; the six smaller blocks have exact integer certificates. The manuscript also bounds the possible logarithmic improvement, extends fairness to exchangeable binary sources with almost surely finite initial runs, characterizes admissible block lengths at horizon `2N`, and gives a two-output-bit obstruction.

[Manuscript (PDF)](deterministic_von_neumann_fair_extractor.pdf) · [LaTeX source](deterministic_von_neumann_fair_extractor.tex) · [Exact verifier](scripts/verify_glazer_critical.py) · [Finite packet certificates](scripts/certificates/finite_blocks.json) · [Recorded verification output](scripts/verification_output.txt) · [Supplementary checks](scripts/supplementary_checks.py)

## 3. Unrestricted uniform deadline with zero additional constant

Find the optimal coefficient `C_zero` (the infimum over admissible coefficients) for the uniform integer deadline

```text
T(L) <= ceil(C L)    for every L >= 1.
```

**Assumptions:** the same global fairness and deterministic, bias-independent stopping requirements as in Section 1 apply, with no separate block-balance requirement. The ceiling accounts for integer toss counts, and no additional constant or exceptional startup range is permitted.

**Conjecture:** `C_zero = 3/2`, attained by an extractor satisfying `T(L) <= ceil(3L/2)` for every positive run length.

**Current result:** balancing pairs of consecutive dyadic blocks gives

```text
T(L) <= ceil(317 L / 200) = ceil(1.585 L).
1.375 <= C_zero <= 1.585.
```

The lower bound follows from the unrestricted affine result in Section 1, since a ceiling deadline is an affine deadline with a bounded additive allowance. The affine construction at 1.380 also implies the conjectured 3/2 ceiling deadline for all sufficiently large run lengths, but it does not establish the uniform deadline for every run length. The 3/2 conjecture remains open.

The grouped construction achieves separate fairness on `[N,4N)` for powers of four `N`. For this restricted grouped class the affine note proves the irrational lower bound 1.550520198955... for the leading coefficient, with no common-horizon restriction. Its sharpness remains open. In particular, the conjectured unrestricted 3/2 ceiling cannot be achieved while imposing that specific grouped balance requirement.

**Rounding convention:** zero additional constant here means zero beyond the integer ceiling. The literal unrounded inequality `T(L) <= C L` for every positive `L` would force `C >= 2` at `L = 1`, and the known `2L` construction achieves that coefficient.

[Grouped-block note (PDF)](notes/grouped-extractor.pdf) · [LaTeX source](notes/grouped-extractor.tex) · [Exact checker](scripts/check_grouped_extractor.py)

## Summary

| Formulation | Assumptions | Current coefficient bounds |
| --- | --- | --- |
| Unrestricted affine | Global fairness; finite additive allowance | 1.375 to 1.380 |
| Individually balanced dyadic blocks | Separate fairness on every dyadic block | Exactly 1.597987435665... |
| Unrestricted uniform ceiling | Global fairness; no additional allowance | 1.375 to 1.585 (conjectured 1.5) |

The manuscripts are model-assisted research drafts awaiting independent peer review. The numerical certificates provide exact computational checks of the specified inequalities, not a formal verification of the complete proofs.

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

Run these commands from the repository root with Python 3.10+ and assertions enabled (do not use `-O`). The checkers use only the standard library.

### Unrestricted affine bounds

```sh
python3 scripts/check_capacity_bracket.py
python3 scripts/check_global_domain.py
```

The first checker certifies the bounds 1.375 and 1.380 using rational polynomials and outward-rounded interval arithmetic; the second verifies a simpler upper certificate for 1.4.

### Individually balanced dyadic blocks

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

### Zero-additive-constant grouped construction

```sh
python3 scripts/check_grouped_extractor.py scripts/verify_glazer_critical.py 4 16 64 256
python3 scripts/check_grouped_extractor.py scripts/verify_glazer_critical.py 1024 --reserve-only
```

Compile the dyadic-block manuscript with:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error deterministic_von_neumann_fair_extractor.tex
```

## Formalization status

No Lean formalization is claimed. `FORMALIZATION_PLAN.md` records a proposed decomposition of the proof, and `FORMALIZATION_LEDGER.csv` inventories the numbered mathematical statements and auxiliary obligations. They are planning documents only.

## Citation

Citation metadata is provided in [`CITATION.cff`](CITATION.cff). The draft does not yet have an arXiv identifier or DOI.

## License

Code and repository infrastructure are provided under the [MIT License](LICENSE). The mathematical manuscript remains attributable to Christopher D. Long as stated in the paper.
