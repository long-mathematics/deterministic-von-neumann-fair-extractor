# Deterministic von Neumann Fair Extraction: Optimal Pathwise Deadlines

[**Hexagon 2612.01039v1**](https://hexagonmath.org/2612.01039v1) · [PDF](logarithmic_capacity_fair_extraction.pdf) · [Improved deadline](notes/critical-splicing.md#results) · [Expected flips](notes/fast-fair-extraction.pdf)

The upper bound on the least additive constant $D_{\ast}$ at the optimal slope has improved from $50-2C_{\mathrm{opt}}\approx47.245$ to **$7/2$**. A different rule with the same slope saves **more than 0.9033 flips on average** over von Neumann at every bias. The published paper has not yet been revised to include either result.

How quickly can a deterministic rule extract an exactly fair bit from independent tosses of a coin with unknown probability $p\in(0,1)$ of zero? The same rule must work for every bias, use no external randomness and terminate on **every nonconstant infinite binary sequence**.

Von Neumann’s pair rule can run forever on `00110011…`. Here we require a deadline. Let $L$ be the initial run length, so the first change occurs at toss $L+1$. Write $T(L)$ for the worst total number of tosses over **both initial symbols and all continuations** with that run length.

## 1. Unrestricted affine deadline

One [computable deterministic extractor](notes/critical-splicing.md#results) satisfies

$$
\boxed{T(L)\le CL+D=C_{\mathrm{opt}}L+\frac{7}{2}\qquad(L\ge1).}
$$

The **optimal slope** is $C=C_{\mathrm{opt}}=1+b_{\ast}\approx1.37752463$. Our **best proved allowance** at this slope is $D=7/2=3.5$. Whether a smaller allowance suffices remains open.

No deterministic rule can achieve a smaller $C$ with any fixed finite $D$. This includes adaptive rules, regardless of whether they group run lengths into blocks. The only fairness requirement here is that the two outputs have equal probability for every bias. Imbalances at different run lengths may cancel.

**How this extractor works.** For $L=1,2,3$ it decides at the first change, balancing these three lengths together. For $L\ge4$ it uses a [separately fair infinite tail](notes/critical-splicing.md#how-the-splice-works). On `00001…`, the first change occurs at toss five. The extractor reads at most four more tosses, so **$T(4)\le9$**.

[Proof of the deadline](notes/critical-splicing.md#results) · [Proof of the optimal slope](logarithmic_capacity_fair_extraction.pdf) · [Exact checks](scripts/README.md)

### Expected flips

Every universal rule must wait for the first change. With $q=1-p$, that takes $1/(pq)-1$ flips on average. Von Neumann uses exactly **one extra flip** on average. The [fast extractor](notes/fast-fair-extraction.pdf) uses **fewer than 0.0967 extra flips** for every bias. Writing $\tau$ for the actual flip count, the same rule satisfies both bounds.

$$
T(L)\le C_{\mathrm{opt}}L+78,\qquad
\mathbb{E}_p[\tau] < \frac{1}{pq}-0.9033.
$$

For initial runs shorter than 16, only $L=7$ requires any flips after the change. Longer runs use blocks of 16. The rule reserves the capacity construction for the rare case of a whole block of the opposite symbol. At $p=1/2$ it takes **3.037740 flips** on average, rounded to six decimals, compared with 4 for von Neumann.

[![Mean flips after the first change by bias. The fast upper bound stays below 0.0967, while von Neumann uses one extra flip.](figures/extra-flips.png)](figures/fair-bit-comparison.png)

The red curve also bounds the [executable version](scripts/fast/README.md), which uses dyadic merging and stops by $2L$ except for $T(7)\le24$. The earlier affine and uniform rules use their full schedules in this comparison.

[Full graph with total flips](figures/fair-bit-comparison.png) · [Interactive calculator (download HTML)](figures/fair-bit-calculator.html) · [Proof and exact checks](scripts/fast/README.md#verification)

### Ongoing research

[An isolated mode in the affine deadline problem](notes/deadline-mode.md) studies the boundary operator at the optimal slope. A computer-assisted estimate places about **79.71% of the correction to uniform angular measure** in one reflection-even mode. The [spectral derivation](notes/deadline-spectrum.md) and [interval checks](scripts/deadline_spectrum/README.md) accompany the research draft. This concerns the capacity calculation and leaves the extraction guarantees unchanged.

[Bayesian optimization at the critical slope](notes/ongoing-research.md) studies whether the optimal deadline slope can be retained without increasing the infimal expected cost for a specified prior. The finite-prefix approximation argument and fixed-allowance attainment result support this conjecture, and an [exact prior-dependent improvement](scripts/bayesian/verify_branch.py) preserves the fast rule's deadline. Equality of the full expected-cost infima remains open.

### Why logarithmic capacity determines the slope

**Why integers appear.** Give the two outputs signs $+1$ and $-1$. Extend each early decision to the deadline for its run length, keeping its sign. Words with the same numbers of zeros and ones have the same probability. If seven of ten such words give heads, their signed contribution is $7-3=4$ times that probability. This gives integer coefficients for every deterministic decision tree.

**Why a faster rule is impossible.** Fairness for every bias lets us join the signed probability series for the two starting symbols into one analytic function. Modulo two, the signs coincide, so the series remembers only the probability of the starting symbol. This forces incompatible conditions at $p=0$ and $p=1$ for any rational function.

A shorter deadline guarantees convergence over a larger region of complex biases. In the variable $t=1/[p(1-p)]$, a slope $1+b$ confines the possible singularities of the resulting integer series to a [compact set](notes/capacity-threshold-pass.md) $K_b$. [Pólya’s theorem](notes/potential-theory.md#why-the-capacity-test-is-sharp-below-the-threshold) measures this set by its **logarithmic capacity**. If $\mathrm{cap}(K_b)<1$, every such integer series must be rational, contradicting the parity argument.

**From the threshold to an extractor.** The same geometry supplies the construction. At the unique root

$$
\mathrm{cap}(K_{b_{\ast}})=1,\qquad C_{\mathrm{opt}}=1+b_{\ast},
$$

the normalized conformal map $u$ in the variable $s=p(1-p)$ satisfies $u(s)=s+O(s^2)$. Consequently $u(s)^n$ starts with $s^n$. We can adjust the coefficient of degree $n$ to an integer of the required parity without changing earlier coefficients. The proof then turns these coefficients into counts of words assigned to each output, preserving exact fairness and the deadline.

A [boundary integral and energy estimate](notes/specialization.md) sharpens the [previous radius bound](notes/radius-rigidity.md) to an interval of width $9.3\times10^{-79}$. The [certificate](scripts/verified_constants/specialization.txt) gives these lower and upper bounds for the optimal slope.

```text
1.37752462975164157858584725700187001962212048846493039476132881867739752370737665
1.37752462975164157858584725700187001962212048846493039476132881867739752370737758
```

A RIES search recovered the known dyadic formula below. For the unrestricted slope the closest reported level-5 candidate misses the interval by about $1.93\times10^{-13}$. Its arithmetic nature remains open. The [specialization checker](scripts/verified_constants/specialization.py) rules out rational denominators below 1,550,485,147,719,164,629,708,176,035,971,893,907,651.

[Boundary arithmetic](notes/boundary-arithmetic.md) gives necessary conditions for algebraicity using Schanuel’s theorem and exact minimum polynomial heights through degree eight for the original 40-place interval of the slope itself.

A different extractor in the capacity manuscript achieves $T(L)\le C_{\mathrm{opt}}L-\kappa\log(L+1)+D_{\log}$ with $\kappa\approx0.28152$ and its own finite allowance. The logarithmic order is optimal. The best coefficient is open.

### Entropy characterization and PSLQ search

Let $\Omega_b$ be the domain in the $s=p(1-p)$ plane where $\min(|p|,|1-p|)(|p|+|1-p|)^b<1$. On its boundary, divide $|p|$ and $|1-p|$ by their sum and let $\eta$ be the smaller of the two probabilities. Let $A_b$ and $B_b$ be the averages of $-\log\eta$ and $-\log(1-\eta)$ under harmonic measure viewed from the origin. The capacity-one condition gives

$$
b_{\ast}=\frac{A_{b_{\ast}}-B_{b_{\ast}}}{A_{b_{\ast}}+B_{b_{\ast}}},\qquad C_{\mathrm{opt}}=1+b_{\ast}.
$$

Half the denominator is the average cross-entropy for fair binary labels. Both averages depend on the domain, so the characterization is implicit. [Derivation and bounds from the two harmonic witnesses](notes/entropy-and-capacity.md#a-global-log-loss-formula)

A two-pass PSLQ search tested 365 integer-relation models drawn from coding theory, entropy and potential theory. The certified intervals excluded all 237 candidates from the 28-decimal pass. The full-precision pass found no candidate for the unrestricted slope, and the two controls recovered the known block formulas. [Search code](scripts/verified_constants/entropy_pslq.py) · [All 365 results](scripts/verified_constants/entropy_pslq_results.json) · [Witnesses and reproduction commands](scripts/verified_constants/README.md#entropy-and-pslq)

## 2. Individually balanced dyadic blocks

Now require equal output probabilities **within each block** $N\le L<2N$ for every $N=2^k$ with $k\ge0$ and every bias. The sharp slope increases to

$$
C_{\ast} = 1+\frac{2\log\varphi}{\log 5}\approx1.59798744,
\qquad \varphi=\frac{1+\sqrt5}{2}.
$$

The [dyadic extractor](deterministic_von_neumann_fair_extractor.pdf) achieves $T(L)\le\lceil C_{\ast}L\rceil$. The [matching lower bound](notes/grouped-extractor.pdf) holds even if each length has its own deadline. For separately balanced pairs of consecutive dyadic blocks the optimal slope lies between [1.550520…](notes/global-affine-constant.pdf) and [1.585](notes/grouped-extractor.pdf).

More generally, [every partition into separately fair finite groups](notes/affine-optimality-and-finite-groups.md#2-a-uniform-gap-for-every-separately-balanced-finite-grouping) forces a slope of at least $1+\beta$, where [the finite-group capacity threshold](notes/verified-constants.md) gives $1+\beta>1.44852830062458345088972473983209719$. Sharpness is open. The unrestricted extractor avoids this cost by balancing an entire infinite tail together.

## 3. Unrestricted uniform deadline with zero additional constant

Return to global fairness and require $T(L)\le\lceil cL\rceil$ at every length, with no allowance beyond the ceiling. Let $C_{\mathrm{zero}}$ be the infimum of feasible coefficients. Then

$$
C_{\mathrm{opt}}\le C_{\mathrm{zero}}\le\frac{27}{19}\approx1.42105263<\frac32.
$$

A [second splicing construction](notes/critical-splicing.md#results) balances the first 31 lengths together and starts its infinite tail at $L=32$. It satisfies $T(L)\le\lfloor27L/19\rfloor+1$, so **the same rule works for every $c>27/19$**. In particular $c=10/7$ works, disproving the proposed optimum of $3/2$.

At $L=19$ this rule uses 28 tosses, while the exact $27/19$ ceiling permits 27. [Appendix G](notes/critical-splicing.md#appendix-g-the-exact-uniform-ceiling-for-the-first-31-lengths) rules out equality when the first 31 lengths must balance separately. The unrestricted endpoint remains open.

### How small can the allowance be?

At the optimal slope, the least real allowance $D_{\ast}$ satisfies $2-C_{\mathrm{opt}}\le D_{\ast}\le7/2$. The lower bound comes from the two tosses needed at $L=1$. **Can we take $D=1$?** A compactness argument connects this question to the uniform ceiling.

$$
D_{\ast}\le1\quad\Longleftrightarrow\quad C_{\mathrm{zero}}=C_{\mathrm{opt}}.
$$

By the [allowance-one reduction](notes/critical-splicing.md#reduction-at-allowance-one), it is necessary and sufficient to balance the tail $L\ge4$ using at most $\lfloor b_{\ast}L\rfloor$ tosses after the first change. The equivalence concerns infima. Attainment at the exact ceiling is a [separate question](notes/uniform-ceiling-pass.md).

## Classical references and related work

Elliot Glazer [posed the loaded-die version online](https://puzzling.stackexchange.com/questions/127763/extracting-a-fair-coin-flip-from-a-biased-die-with-a-time-limit) in 2024. [Charles Wang’s corrected construction](https://puzzling.stackexchange.com/a/127775) gives $2L$ tosses. [Stan Wagon and Peter Winkler](https://puzzling.stackexchange.com/a/131633) obtained $\max(2,2L-1)$ for binary inputs.

Glazer’s online $n=L+1$ includes the first change. His [*American Mathematical Monthly* Problem 12592](https://doi.org/10.1080/00029890.2026.2599721) uses $n=L$, as we do here. Thus `00001…` has online $n=5$ and *Monthly* $n=4$. This difference shifts the additive constant.

## Where to read more

| Topic | Further reading |
| --- | --- |
| Potential theory | [Proof guide and classical references](notes/potential-theory.md) · [Convergent approximations](notes/affine-optimality-and-finite-groups.md#1-baseline-and-scope-of-the-lower-bound) |
| Optimal slope and logarithmic savings | [Capacity manuscript](logarithmic_capacity_fair_extraction.pdf) · [Source](logarithmic_capacity_fair_extraction.tex) |
| Explicit allowance and uniform ceiling | [Splicing proofs](notes/critical-splicing.md) · [Certificates](scripts/splicing/README.md) |
| Expected flips | [Proof](notes/fast-fair-extraction.pdf) · [Source](notes/fast-fair-extraction.tex) · [Code and comparison guide](scripts/fast/README.md) |
| Separate balance | [Dyadic manuscript](deterministic_von_neumann_fair_extractor.pdf) · [Source](deterministic_von_neumann_fair_extractor.tex) · [Grouped blocks](notes/grouped-extractor.pdf) |
| Extensions | [Same affine infimum for fixed nontrivial finite rational output laws](notes/multi-output-capacity.md) · [Loaded dice](notes/extensions-grouped-pass.md) |
| Reproduction | [Exact checks, recorded results and build instructions](scripts/README.md) |

The manuscripts and proof notes are model-assisted research drafts awaiting independent peer review. The exact checks certify specific inequalities in the proofs. The [Lean plan](FORMALIZATION_PLAN.md) and [ledger](FORMALIZATION_LEDGER.csv) describe proposed work. No formal verification is claimed.

## Citation

Christopher D. Long, [*Logarithmic Capacity and Optimal Pathwise Deadlines for Deterministic Fair-Coin Extraction*](https://hexagonmath.org/2612.01039v1), Hexagon 2612.01039v1, December 10, 2026. [Citation metadata](CITATION.cff).

For the subsequent improvements to the allowance and uniform ceiling, see [*Splicing at the Critical Slope for Deterministic Fair Extraction*](notes/critical-splicing.md), December 10, 2026, and its [certificates](scripts/splicing/README.md). For the expected-cost result, see [*Uniform savings at the optimal fair-extraction slope*](notes/fast-fair-extraction.pdf), December 10, 2026.

## License

Code and repository infrastructure are provided under the [MIT License](LICENSE). The [capacity manuscript](logarithmic_capacity_fair_extraction.pdf) is by Christopher D. Long and is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
