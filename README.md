# Deterministic von Neumann Fair Extraction: Optimal Pathwise Deadlines

How quickly can a deterministic rule extract an exactly fair bit from independent tosses of a coin with unknown probability $p\in(0,1)$ of zero? The same rule must work for every bias, use no external randomness and terminate on **every nonconstant infinite binary sequence**.

Let $L\ge1$ be the initial run length, so the first change occurs at toss $L+1$. Write $T(L)$ for the worst total number of tosses over **both initial symbols and all continuations** with that run length. This is a pathwise deadline. The three versions below differ in where fairness must hold and which startup allowances are permitted.

For example, on `00001…` we have $L=4$. Glazer’s online convention counts through the first change and gives $n=5$. His *Monthly* problem uses $n=L=4$. This distinction shifts additive constants. The [history and sources](#classical-references-and-related-work) give both translations.

## 1. Unrestricted affine deadline

**The optimal leading coefficient is approximately 1.37752463.** A logarithmic capacity threshold gives its exact value. The lower bound applies to every deterministic stopping rule in this model, including adaptive algorithms that never group run lengths into blocks.

The [critical splicing note](notes/critical-splicing.md#results) gives two further results. One computable rule achieves the optimal slope with **additive allowance $7/2$**. A different computable rule meets **every [uniform ceiling](#3-unrestricted-uniform-deadline-with-zero-additional-constant) with coefficient $c>27/19$**. This disproves the proposed optimum of $3/2$.

[Capacity manuscript (PDF)](logarithmic_capacity_fair_extraction.pdf) · [LaTeX source](logarithmic_capacity_fair_extraction.tex) · [Splicing proofs](notes/critical-splicing.md) · [Exact checks](#reproducible-exact-checks)

**Hexagon submission.** The capacity manuscript was submitted on December 10, 2026 as **`hexagon:2612.01039`**. Its last recorded status was awaiting moderator review. The linked PDF and source preserve that version. The splicing note gives the subsequent improvements to its startup and uniform bounds.

Define $C_{\mathrm{opt}}$ as the infimum of $C$ for which one globally fair rule satisfies $T(L)\le CL+D$ for every $L$. The finite constant $D$ may depend on the rule and coefficient, and must be independent of the bias, input and run length. Global fairness allows imbalances at different run lengths to cancel.

$$
\boxed{\min_{\mathcal A}\ \limsup_{L\to\infty}\frac{T_{\mathcal A}(L)}{L}
=C_{\mathrm{opt}}=1+b_*}
$$

| Certified strict bounds | Floating-point estimate |
| --- | --- |
| $1.3773<C_{\mathrm{opt}}<1.3777$ | $C_{\mathrm{opt}}\approx1.37752463$ |

* **Universal lower bound.** Every rule has limsup at least $C_{\mathrm{opt}}$. Compactness gives a finite horizon for each fixed $L$. Padding shorter decisions to that horizon preserves their signs, so even a fully adaptive rule obeys the same integer polynomial constraints. A smaller limsup would give a forbidden affine bound after absorbing finitely many exceptions into $D$.
* **Attainment with a logarithmic saving.** A single computable deterministic rule satisfies the following bound with a finite constant independent of the bias, length and input.

$$
T(L)\le C_{\mathrm{opt}}L-\kappa\log(L+1)+D_{\log},\qquad
\kappa=\frac{1}{4\log(1+2x_-)}\approx0.28152,
$$

where $x_-(1+2x_-)^{b_*}=1$ and all logarithms are natural. The ratio $T(L)/L$ converges to the optimum. This rule eventually saves any fixed number of tosses below the critical linear deadline.

* **Limits on the saving.** For a bound of the same form with coefficient $\lambda$, the manuscript excludes every $\lambda\ge 3(1+b_*)/(4\log 2)\approx1.49051$, including equality. Thus the best uniform saving has logarithmic order. The exact coefficient is open. The decimals use the floating-point estimate of $b_*$.

### How much startup allowance is necessary?

For the unrounded bound $T(L)\le C_{\mathrm{opt}}L+D$, let $D_*$ be the infimum of real allowances over all deterministic decision trees. Compactness makes it a minimum. The first change costs two tosses at $L=1$, giving the lower bound. [Theorem 1 of the splicing note](notes/critical-splicing.md#results) gives the upper bound.

$$
\boxed{2-C_{\mathrm{opt}}\le D_*\le\frac72.}
$$

The construction balances $L=1,2,3$ together and handles $L\ge4$ with a separately fair infinite rule. The initial symbol matters even after the cutoff. With $q=1-p$, the tail construction makes the signed mass from a zero start equal to $F(pq)$ and the mass from a one start equal to $-F(qp)$. These cancel for every bias. The [construction](notes/critical-splicing.md#how-the-splice-works) accounts for the unequal probabilities $p^4$ and $q^4$ of the two initial runs.

**Can we take $D=1$?** This remains open. The [reduction at allowance one](notes/critical-splicing.md#reduction-at-allowance-one) shows that $D_*\le1$ holds if and only if there is a separately fair rule on $L\ge4$ using at most $\lfloor b_*L\rfloor$ tosses after the change. This equivalence also holds for computable rules.

There is a [sharp restriction on finite startups](notes/critical-splicing.md#appendix-f-sharp-cutoff-for-separately-balanced-finite-sets-at-allowance-one). At allowance one, any nonempty finite set of lengths balanced separately has maximum at most 15. Together with [startup parity](notes/uniform-ceiling-pass.md#4-which-startup-cutoffs-permit-independent-fairness), this limits the cutoffs for a nonempty separately balanced prefix $1\le L<N$ to $N\in\{2,4,8,16\}$. The manuscript gives the exact allowance $12-8C_{\mathrm{opt}}\approx0.979803$ for the finite event $1\le L<16$ alone. Global fairness permits cancellation across the cutoff, so this finite optimum gives no corresponding lower bound on $D_*$.

Even without any assumption on the finite prefix, [Appendix H](notes/critical-splicing.md#appendix-h-a-separately-fair-tail-cannot-begin-arbitrarily-late-at-the-critical-slope) bounds how late a separately fair tail can start at any fixed allowance.

At the lower endpoint $D=2-C_{\mathrm{opt}}$, the manuscript reduces the problem to a separately fair tail on $L\ge8$ with at most $\lfloor b_*(L-1)\rfloor$ tosses after the change.

### Exact characterization by logarithmic capacity

The optimal coefficient is specified by a **unique root**. For complex $z$ and real $b\ge 0$, define

$$
S(z)=|z|+|1-z|,\qquad
K_b=\{0\}\cup\left\{\frac{1}{z(1-z)}:\min(|z|,|1-z|)S(z)^b\ge1\right\}.
$$

The [capacity companion note](notes/capacity-threshold-pass.md) proves that the logarithmic capacity of $K_b$ is continuous and strictly increasing from a value below one to infinity. Thus

$$
\boxed{C_{\mathrm{opt}}=1+b_*,\qquad \operatorname{cap}(K_{b_*})=1.}
$$

Equivalently, let $\Omega_b$ be the image under $s=z(1-z)$ of the domain where $\min(|z|,|1-z|)S(z)^b<1$. Its conformal radius at zero is the reciprocal of $\operatorname{cap}(K_b)$, so the same root is characterized by $r(\Omega_{b_*},0)=1$.

**Convergent approximations.** No closed form is known to us. Orthonormalize $1,s,s^2,\ldots$ on $\Omega_b$ for ordinary planar area, obtaining $P_{j,b}$. The Bergman kernel formula gives

$$
H_n(b)=\pi\sum_{j=0}^n |P_{j,b}(0)|^2,\qquad
H_n(b)\uparrow\operatorname{cap}(K_b)^2.
$$

Each equation $H_n(b_n)=1$ has a unique solution. The [proof of convergence](notes/affine-optimality-and-finite-groups.md#1-baseline-and-scope-of-the-lower-bound) gives $b_n\downarrow b_*$, with possible ties. The first equation, at $n=0$, is $\operatorname{area}(\Omega_{b_0})=\pi$. It also bounds the cost of balancing finite groups separately.

### Why classical potential theory enters

Determinism gives integer coefficients for signed probabilities. Fairness glues the two initial orientations into one analytic function. Their incompatible parity conditions at zero and one force nonrationality. After the substitution $s=z(1-z)$ and inversion, [Pólya's rationality criterion](https://doi.org/10.1017/fms.2023.112) would force rationality if $\operatorname{cap}(K_b)<1$. This contradiction gives the lower bound.

Above capacity one, Faber polynomials and integer rounding supply a construction related to [Fekete–Szegő](https://doi.org/10.1007/BF01187931). The extractor proof turns the analytic target into integer sign counts for actual words. At capacity one, a normalized conformal map permits triangular integer interpolation. Alternating Bernoulli factors concentrate the Bernstein coefficients. A deterministic choice of the interpolation digits controls every row and leaves room to round exactly. For the converse, cancellation between run lengths gives an integrable boundary limit after multiplication by a quadratic factor. Bounded Faber polynomials and integer Hankel determinants then force rationality.

[Guide to the proof and classical references](notes/potential-theory.md) · [Earlier construction with overhead and the finite-group bound](notes/affine-optimality-and-finite-groups.md)

### Certified numerical bounds and remaining questions

The strict bounds follow from the [degree-64 certificates](notes/capacity-threshold-pass.md#3-certified-numerical-improvement) using two monic rational polynomials and outward-rounded integer interval arithmetic on the full boundary curves. The lower polynomial has maximum modulus strictly below one on `K_(3773/10000)`. The upper polynomial has all 64 roots strictly inside `K_(3777/10000)` and minimum boundary modulus strictly greater than one. These strict inequalities certify the two endpoints. The earlier degree-16 certificates remain available.

The [numerical estimate](notes/numerical-capacity.md) uses a boundary integral equation. Mesh convergence and reference-shape checks support its accuracy but do not certify the quoted digits.

The arithmetic nature of the threshold and the optimal second-order term remain open. A [regularity and effectivity note](notes/critical-affine-regularity.md) proves that any critical-slope rule with sublinear overhead must have a non-D-finite orientation generating function, and gives a terminating construction of some finite allowance above the threshold. The [splicing note](notes/critical-splicing.md) improves the allowance in Appendix B of the capacity manuscript.

[Earlier affine manuscript (PDF)](notes/global-affine-constant.pdf) · [LaTeX source](notes/global-affine-constant.tex) · [Capacity geometry and improved certificates](notes/capacity-threshold-pass.md) · [Degree-64 exact checker](scripts/capacity_threshold_pass.py) · [Original degree-16 checker](scripts/check_capacity_bracket.py)

## 2. Individually balanced dyadic blocks (sharp coefficient)

Impose the additional requirement that for every dyadic block `N <= L < 2N`, where `N = 2^k` and `k >= 0`, the probability of outputting heads on that block must equal the probability of outputting tails on that block, for every bias. Equivalently, the output is fair conditional on the initial run length belonging to any one dyadic block. No cancellation of imbalance between different blocks is allowed.

The **optimal leading coefficient** under this requirement is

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

The September 20, 2026 manuscript proves optimality without complement symmetry at horizon `2N`, including robustness under `o(N)` additional horizon. Section 5 of the [grouped-block note](notes/grouped-extractor.pdf) removes the common-horizon assumption entirely. Any affine deadline on all sufficiently large individually balanced dyadic blocks, with arbitrary finite per-level deadlines and without complement symmetry, must have `C >= C_*`. Thus the leading coefficient is sharp for separate dyadic balance itself, not merely for the particular construction.

The construction is uniform for dyadic `N >= 128`. The six smaller blocks have exact integer certificates. The manuscript also bounds the possible logarithmic improvement, extends fairness to exchangeable binary sources with almost surely finite initial runs, characterizes admissible block lengths at horizon `2N`, and gives a two-output-bit obstruction.

[Manuscript (PDF)](deterministic_von_neumann_fair_extractor.pdf) · [LaTeX source](deterministic_von_neumann_fair_extractor.tex) · [Exact verifier](scripts/verify_glazer_critical.py) · [Finite packet certificates](scripts/certificates/finite_blocks.json) · [Recorded verification output](scripts/verification_output.txt) · [Supplementary checks](scripts/supplementary_checks.py)

### What if several blocks are balanced together?

Grouping run lengths for convenience is allowed in Section 1. Requiring **equal output masses within each group for every bias** has a provable cost.

* For pairs of consecutive dyadic blocks $[N,4N)$ with $N$ a power of four, the [affine manuscript, Theorem 2](notes/global-affine-constant.pdf) gives the irrational lower bound $1.550520198955\ldots$ without a common horizon. The [grouped construction](notes/grouped-extractor.pdf) gives $1.585$. Sharpness remains open. See the [source](notes/grouped-extractor.tex) and [exact checker](scripts/check_grouped_extractor.py).
* For **any** finite groups of run lengths with arbitrarily large minimum length, separate fairness implies the following bound. The groups may be nonconsecutive, and their finite sizes may grow without limit.

$$
\limsup_{L\to\infty}\frac{T(L)}{L}\ge 1+\beta\ge 1+b_0>\frac{13}{9},
\qquad \operatorname{cap}(\overline{\Omega_\beta})=1.
$$

Here $\beta$ is the unique crossing for the closure of the original $s$-domain. The unrestricted threshold uses $K_b$ in the reciprocal plane. The [finite-group proof](notes/affine-optimality-and-finite-groups.md#2-a-uniform-gap-for-every-separately-balanced-finite-grouping) uses a nonzero integer polynomial for each group, Pólya's area inequality and an [exact sector certificate](scripts/check_finite_group_gap.py). In particular, **no partition into separately fair finite groups can attain the unrestricted optimum**. The bound for arbitrary groups need not be sharp.

## 3. Unrestricted uniform deadline with zero additional constant

Keep the deterministic model and global fairness of Section 1. Here $C_{\mathrm{zero}}$ is the infimum of coefficients $c$ for which a single rule satisfies $T(L)\le\lceil cL\rceil$ for **every** $L\ge1$. No extra tosses beyond the ceiling are allowed.

$$
\boxed{C_{\mathrm{opt}}\le C_{\mathrm{zero}}\le\frac{27}{19}
  \approx1.42105263<\frac32.}
$$

The lower bound follows because the ceiling adds less than one toss. [Theorem 2 of the splicing note](notes/critical-splicing.md#results) gives a single computable tree satisfying both

$$
T(L)\le\left\lfloor\frac{27L}{19}\right\rfloor+1\quad(L\ge1),
\qquad T(L)\le C_{\mathrm{opt}}L+\frac92\quad(L\ge81).
$$

This tree meets every ceiling with $c>27/19$. For example, **$T(L)\le\lceil10L/7\rceil$ for all $L$**. Thus the $3/2$ deadline is feasible and its proposed optimality is false. The tree balances the [first 31 lengths](scripts/splicing/startup32.py) as one event and the entire infinite tail $L\ge32$ as another. The finite-group lower bound in Section 2 requires finite groups with arbitrarily large minimum length, so it does not apply to this split.

**Why the strict inequality matters.** At $L=19$ the tree uses 28 tosses, while the exact $27/19$ ceiling permits 27. In fact, [Appendix G](notes/critical-splicing.md#appendix-g-the-exact-uniform-ceiling-for-the-first-31-lengths) rules out the exact ceiling for *every* tree required to balance $1\le L<32$ separately. In that class the infimum is exactly $27/19$ and is unattained. Whether any **globally** fair rule meets the exact $27/19$ ceiling remains open.

For decision trees, compactness gives

$$
C_{\mathrm{zero}}=C_{\mathrm{opt}}\quad\Longleftrightarrow\quad D_*\le1.
$$

This compares infima. Attainment at the exact ceiling is a separate question. The [uniform-ceiling note](notes/uniform-ceiling-pass.md) gives the finite feasibility hierarchy and the endpoint compactness argument.

**Rounding convention.** If the ceiling is removed as well, $T(L)\le cL$ for every positive $L$ forces $c\ge2$ at $L=1$. The known $2L$ construction attains that coefficient.

## Summary

| Formulation | Fairness and deadline | Result |
| --- | --- | --- |
| Affine infimum | Global, with a finite additive allowance | $C_{\mathrm{opt}}=1+b_*\approx1.37752463$ |
| Minimum limsup | Global, one rule for a fair bit | $C_{\mathrm{opt}}$ attained with a logarithmic saving |
| Allowance at the optimal slope | Global, $T(L)\le C_{\mathrm{opt}}L+D$ for every $L$ | $2-C_{\mathrm{opt}}\le D_*\le7/2$ |
| Individual dyadic blocks | Separate balance for each $[N,2N)$, $N=2^k$ | Exactly $1+2\log(\varphi)/\log 5\approx1.59798744$ |
| Paired dyadic blocks | Separate balance for each $[N,4N)$, $N=4^k$ | From $1.550520198955\ldots$ to $1.585$ |
| Arbitrary finite groups | Separate balance on finite sets with unbounded minima | At least $1+\beta>13/9$ |
| Uniform ceiling | Global, no extra allowance at any length | $C_{\mathrm{opt}}\le C_{\mathrm{zero}}\le27/19$ |
| Uniform ceiling with separate startup | Also balance $1\le L<32$ as a single event | Feasible if and only if $c>27/19$ |

The manuscripts and proof notes are model-assisted research drafts awaiting independent peer review. The exact certificates verify specific finite inequalities. The general results depend on the mathematical proofs.

## Extensions and open questions

**The same affine optimum for every fixed finite output alphabet.** For binary input, the [multi-output capacity theorem](notes/multi-output-capacity.md) proves `C_m = C_opt` for every fixed `m >= 2`, where `C_m` is the affine infimum for a uniform label among `m` values. Every coefficient above the same capacity threshold is achievable with a finite allowance depending on `m`. Coarsening labels and applying the corresponding lower obstruction gives the same infimum for every fixed nontrivial finite rational target distribution. The critical-slope attainment theorem above is stated for one fair bit.

The [extensions note](notes/extensions-grouped-pass.md) also gives elementary constructions for any nondegenerate finite loaded die. A prime-power output cardinality `m` has deadline `T_m(L) <= mL`. On binary input, an elementary construction gives `T_m(L) <= max(2m-3,4L+3)`, with startup cost of order `m`. A matching order is necessary at any fixed affine slope because `T_m(1) > m/e`.

More than two outputs are impossible if each dyadic block must balance separately, even with arbitrary finite horizons. Every universally fair rule in this model also remains fair for infinite exchangeable inputs with almost surely finite initial runs.

| Question | Current status |
| --- | --- |
| Unique capacity-one threshold | Proved, with certified bracket above |
| Arithmetic nature of the threshold | Open |
| Affine endpoint attainment | Proved for a fair bit, with a logarithmic saving |
| Minimum affine allowance | $D_*\le7/2$ proved. The $D=1$ case reduces to a tail starting at $L=4$. |
| Critical second-order term | Logarithmic order proved, optimal coefficient open |
| Uniform ceiling | Every $c>27/19$ works. The exact infimum and feasibility at $27/19$ are open. |
| Sharp coefficient for separately balanced groups `[N,4N)` | Open, between 1.550520198955... and 1.585 |
| Fixed finite uniform outputs from a binary source | Optimal affine infimum equals `C_opt` for every fixed cardinality |
| Fixed nontrivial finite rational target law | Optimal affine infimum equals `C_opt` |
| Loaded finite dice | Pathwise linear constructions proved, optimal coefficients open |

## Classical references and related work

The [annotated references](notes/potential-theory.md#selected-references) cover von Neumann’s pair rule, Carlson and Pólya on integer series, Faber polynomials, the Fekete–Szegő theorem, the Bergman kernel and the area inequality.

Elliot Glazer posed the time-limited problem on Puzzling Stack Exchange in August 2024, initially for a loaded six-sided die and with a bonus asking for the best linear efficiency constant.

- [Elliot Glazer, “Extracting a fair coin flip from a biased die, with a time limit”](https://puzzling.stackexchange.com/questions/127763/extracting-a-fair-coin-flip-from-a-biased-die-with-a-time-limit).

There are two historical conventions for the parameter called `n`, differing by one. To avoid ambiguity, write `n_SE` for the Puzzling/Stack Exchange convention and `n_AMM` for the *Monthly* convention. In Glazer's Puzzling post and Wagon's answer, `n_SE` counts flips **through the first change**, so `n_SE=L+1`. In *Monthly* Problem 12592, the critical value `n_AMM` is the length of the maximal initial constant run, so `n_AMM=L`.

The conventions correspond as follows.

```text
n_SE = L + 1
n_AMM = L
2 n_SE - 2 = 2L     = 2 n_AMM
2 n_SE - 3 = 2L - 1 = 2 n_AMM - 1
```

Charles Wang proposed a `2 n_SE - 2` construction. Glazer pointed out a flaw in the initially posted version, and Wang edited the answer to make the recursion greedy. That corrected construction is valid and gives `2L`. Wang also proposed a recursive binary refinement with asymptotic coefficient `7/4`, but that refinement was later found to be invalid. In an April 28, 2025 comment on [Wagon’s answer](https://puzzling.stackexchange.com/a/131633), Glazer reported that Winkler had identified the error and Wang had acknowledged it. Glazer also addressed the failed recursion under [Wang’s answer](https://puzzling.stackexchange.com/a/127775). Stan Wagon later reported using the problem as a Macalester Problem of the Week. His posted answer describes recursive submissions and a formulaic construction found with Winkler, giving `2 n_SE - 3 = 2L - 1` for binary inputs with `L >= 2`. At `L = 1` the first change costs two tosses.

Glazer subsequently posed the coin version as **Problem 12592** in *The American Mathematical Monthly*, March 2026. In that formulation `n_AMM=L`, so the requested bounds `2 n_AMM` and `max(2, 2 n_AMM - 1)` are exactly Wang's corrected `2L` bound and the Wagon–Winkler `max(2, 2L-1)` bound, expressed in the *Monthly* convention.

- Elliot Glazer, Problem 12592, in D. H. Ullman, D. J. Velleman, S. Wagon, and D. B. West, “Problems and Solutions,” *American Mathematical Monthly* **133** (2026), no. 3, 290–300, p. 291, [doi:10.1080/00029890.2026.2599721](https://doi.org/10.1080/00029890.2026.2599721).

The earlier dyadic manuscript also cites the classical biased-source extraction literature of von Neumann, Hoeffding–Simons, Elias, Stout–Warren, Peres, Juels–Jakobsson–Shriver–Hillyer, and Pae–Loui. Those works largely optimize expected source cost, block efficiency, entropy efficiency, or related random-number-generation criteria. This paper studies a pathwise worst-case deadline indexed by the observed initial-run length.

## Reproducible exact checks

Run these commands from the repository root with Python 3.10+ and assertions enabled (do not use `-O`). The exact Python checks use the standard library. The splicing suite also requires GNU C++17 with 128-bit integers. The optional numerical solver has separate dependencies.

### Unrestricted affine bounds

```sh
python3 scripts/check_capacity_bracket.py
python3 scripts/check_global_domain.py
python3 scripts/capacity_threshold_pass.py
```

The original checkers certify 1.375 to 1.380 and a simpler upper bound of 1.4. The new degree-64 checker certifies 1.3773 to 1.3777. All use exact integer arithmetic with outward-rounded intervals.

### Critical splicing and uniform ceilings

```sh
python3 scripts/splicing/verify.py > /tmp/splicing.txt
diff -u scripts/splicing/verification.txt /tmp/splicing.txt
```

The [certificate guide](scripts/splicing/README.md) links the checks to the proof. They cover the finite cutoffs, the 31-row witness and obstruction, the interval bounds through degree 4999, and the constants for the analytic estimate from degree 5000 onward. The runner compiles into temporary directories and reproduces the [recorded output](scripts/splicing/verification.txt).

### Capacity manuscript allowance and exact finite reductions

```sh
python3 scripts/critical_startup_eight.py
python3 scripts/d16_proof.py
python3 scripts/check_allowance.py
```

The prefix test leaves 2, 4, 4, 23 and 24 distinct polynomials through lengths 4 to 8. The strict cutoff-16 search reaches 762 simultaneous states and becomes empty at step 52. The first-row check verifies all 47 positive weights with maximum rational bound $81/94$. These finite tests complement the analytic estimates in the appendices.

### Separately fair finite groups

```sh
python3 scripts/check_finite_group_gap.py
```

The checker verifies an outer corner for each of 1,024 sectors in the upper half-plane using integer bounds, then counts the reflected sectors as well. The [sector proof](notes/affine-optimality-and-finite-groups.md#exact-sector-certificate) explains why those inequalities imply containment in $\Omega_{4/9}$. The exact area of the union exceeds $\pi$.

### Finite startup certificates and extensions

```sh
python3 scripts/check_uniform_ceiling_pass.py
python3 scripts/check_extensions_pass.py
python3 scripts/check_multi_output_capacity.py
```

These check the two complete finite startup signings, finite instances of the extension constructions and obstructions, and the formal congruences and bounded vector rounding used by the multi-output proof. The all-parameter analytic statements rely on the proofs in the accompanying notes.

### Optional numerical capacity estimate

```sh
python3 scripts/capacity_threshold.py
```

This separate solver requires NumPy and SciPy. It uses floating-point quadrature and reports a non-rigorous estimate, reference-shape errors, and mesh convergence. It is not part of the exact certificate checks.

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

which is the digest recorded in the manuscript. The extended run checks 471,442 packet sites for `N=1024`. All supplied checks use exact integer or rational arithmetic.

### Paired dyadic blocks with a uniform ceiling

```sh
python3 scripts/check_grouped_extractor.py scripts/verify_glazer_critical.py 4 16 64 256
python3 scripts/check_grouped_extractor.py scripts/verify_glazer_critical.py 1024 --reserve-only
```

### Building the manuscripts

Build the two manuscripts independently.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error logarithmic_capacity_fair_extraction.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error deterministic_von_neumann_fair_extractor.tex
```

## Formalization status

No Lean formalization is claimed. `FORMALIZATION_PLAN.md` records a proposed decomposition of the proof, and `FORMALIZATION_LEDGER.csv` inventories the numbered mathematical statements and auxiliary obligations. They are planning documents only.

## Citation

Christopher D. Long, [*Logarithmic Capacity and Optimal Pathwise Deadlines for Deterministic Fair-Coin Extraction*](logarithmic_capacity_fair_extraction.pdf), December 10, 2026. Hexagon submission `2612.01039`. See [citation metadata](CITATION.cff).

For the improved allowance, uniform ceiling and finite obstructions, see [*Splicing at the Critical Slope for Deterministic Fair Extraction*](notes/critical-splicing.md), December 10, 2026, and its [certificates](scripts/splicing/README.md).

## License

Code and repository infrastructure are provided under the [MIT License](LICENSE). The [capacity manuscript](logarithmic_capacity_fair_extraction.pdf) is by Christopher D. Long and is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
