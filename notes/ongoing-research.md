# Ongoing research: Bayesian optimization at the critical slope

Research note · 11 December 2026

This is a living research note, not a claim that the open conjectures below have been resolved. The established deadline and uniform expected-cost results are in the [capacity manuscript](../logarithmic_capacity_fair_extraction.tex), [critical splicing note](critical-splicing.md), and [fast extractor manuscript](fast-fair-extraction.tex). The new arguments are model-assisted research deductions, not independently peer-reviewed.

## 1. Model and leading conjecture

Let $p$ be the probability of zero, $q=1-p$, $L$ the initial constant run length, and $\tau_E$ the stopping time of a deterministic extractor $E$. Universal fairness means each output has probability $1/2$ for **every** $0<p<1$, irrespective of the prior. No external randomness is permitted. Let $\pi$ be a probability measure on $(0,1)$.

Define the Bayes cost $J_\pi(E)=\int\mathbb E_p[\tau_E]\,d\pi(p)$ and the following classes and infima:

- $\mathcal F$: universally fair deterministic extractors terminating almost surely at every bias; $V_\pi=\inf_{E\in\mathcal F} J_\pi(E)$.
- $\mathcal F_{\rm path}$: additionally terminating on every nonconstant infinite input; $V_\pi^{\rm path}$ is the corresponding infimum.
- $\mathcal F_D$: universally fair extractors with $T_E(L)\le C_{\rm opt}L+D$ for every $L$; $V_\pi(D)=\inf_{E\in\mathcal F_D}J_\pi(E)$, with value $+\infty$ if infeasible.
- $\mathcal F_{\rm crit}=\bigcup_{D<\infty}\mathcal F_D$ and $V_\pi^{\rm crit}=\inf_D V_\pi(D)$.

Here $C_{\rm opt}=1+b_\ast\approx1.37752462975164158$ is the optimal slope from the capacity theorem. We allow arbitrary deterministic decision trees when taking infima, and distinguish computable realizations explicitly.

**Conjecture A (no expected-cost penalty at the critical slope).** For every prior with finite first-change expectation,

$$
\boxed{V_\pi=V_\pi^{\rm path}=V_\pi^{\rm crit}.}
$$

The middle equality would follow from equality of the outer terms, since the classes are nested. The allowance $D$ may depend on the desired approximation; no claim is made that $D=3.5$, $D=78$, or any other fixed allowance suffices.

**Conjecture B (strong density).** For every $E\in\mathcal F$ with $J_\pi(E)<\infty$, there are computable $E_n\in\mathcal F_{\rm crit}$ such that

$$
\mathbb E_\pi|\tau_{E_n}-\tau_E|\longrightarrow0,
$$

with both stopping times evaluated on the same toss sequence. This implies Conjecture A. A stronger useful target is to preserve the entire original finite decision prefix as well.

**Conjecture C (attainment).** For each such prior, there is a finite $D_\pi$ with $V_\pi(D_\pi)=V_\pi^{\rm crit}$.

**Question D (effective attainment).** For feasible fixed $D$, does an optimal tree admit a computable realization? For an arbitrary noncomputable prior or allowance this is an especially strong assertion; first address rational beta parameters and computably specified feasible allowances. Existence of a tree alone does not establish computability.

Conjectures A–C and Question D remain open.

## 2. Bounds and the beta-prior objective

A universally fair deterministic rule cannot stop on a constant word: that word has probability exceeding $1/2$ for some bias. Thus

$$
B(\pi):=\mathbb E_\pi[L+1]=\int\left(\frac1{pq}-1\right)d\pi(p).
$$

If $B(\pi)=+\infty$, all the expected costs are infinite. Otherwise the [fast extractor](fast-fair-extraction.tex) gives

$$
B(\pi)<V_\pi\le V_\pi^{\rm crit}\le V_\pi(78)<B(\pi)+0.0967.
$$

The strict lower bound follows from compactness: if a sequence of universally fair trees had overhead tending to zero under $\pi$, a diagonal subsequence would converge label by label. Any continuation at a first-change cylinder in the limiting tree has strictly positive integrated probability and would imply a positive overhead for all sufficiently late trees, a contradiction. The limiting tree therefore stops on every first change. For every fixed bias it is fair, by bounded convergence of the eventual output (all first changes are finite almost surely). This contradicts the optimal slope theorem, since such a tree has slope one. This argument needs only that $\pi$ is a probability on the open interval.

For $\pi=\operatorname{Beta}(\alpha,\beta)$ with $\alpha,\beta>1$,

$$
B(\pi)=(\alpha+\beta-1)\left(\frac1{\alpha-1}+\frac1{\beta-1}\right)-1.
$$

For symmetric beta priors $\operatorname{Beta}(a,a)$, this is $3+2/(a-1)$. Von Neumann's expected cost is exactly $B(\pi)+1$. The canonical prior $\operatorname{Beta}(2,2)$ therefore has unrestricted and critical-slope infima in $(5,5.0967)$; their exact values are not known.

Every live prefix with $h$ zeros and $t$ ones costs one further toss with integrated probability

$$
w_\pi(h,t)=\int p^h q^t\,d\pi(p)
=\frac{\mathrm B(\alpha+h,\beta+t)}{\mathrm B(\alpha,\beta)}
$$

for a beta prior. These weights are rational at positive integer parameters. Summing them over all internal nodes gives the exact Bayes objective by Tonelli's theorem. The prior changes the objective, never the fairness constraint. A randomized mixture of individually universally fair deterministic rules cannot improve the deterministic infimum. Unrestricted external randomness is a different, trivial model (an external fair bit takes no source tosses).

## 3. Fixed-allowance attainment

**Proposition.** If $\mathcal F_D$ is nonempty and $B(\pi)<\infty$, its infimum is attained by a deterministic decision tree.

Label the full binary tree with continue, output zero, or output one. Labels below terminal nodes can be assigned arbitrarily. Take a minimizing sequence and a subsequence converging coordinatewise in the compact product of finite label sets. A violation of the deadline or a stop on a constant word would have a finite witness and persist eventually, hence is impossible. On each nonconstant input, its first-change length is finite and the stopping time and output stabilize along the subsequence by the common deadline. For each fixed $p$, bounded convergence preserves output probabilities $1/2$. The common bound $\tau\le C_{\rm opt}L+D$ is integrable under the joint prior–input law, so dominated convergence preserves the Bayes cost. The limit attains $V_\pi(D)$. No effective selection from the compact set is asserted.

## 4. Finite-prefix universality

**Proposition (conditional on the analytic construction of the capacity manuscript, with the fixed-cut extension detailed below).** Given any $E\in\mathcal F$ and any finite horizon $n$, there is a computable $E'$ at the critical slope agreeing with all reachable decisions of $E$ through time $n$.

Let $A_n(p)$ and $B_n(p)$ denote the probabilities of the two outputs by depth $n$. These are polynomials and satisfy $0\le A_n,B_n\le1/2$. In fact both are strictly below $1/2$ everywhere on $[0,1]$:

- At the endpoints they vanish because no constant prefix can be terminal.
- If one equals $1/2$ at an interior bias, there can be no later terminal cylinder carrying that output: any such cylinder has strictly positive probability at every interior bias. Hence the finite polynomial would be identically $1/2$ on $(0,1)$ by universal fairness, contradicting its endpoint values.

Consequently there is a uniform positive margin. At a sufficiently large dyadic horizon $M=2^k>n$, the degree-$M$ normalized Bernstein coefficients of $A_n$ and $B_n$ are each strictly below $1/2$: for a fixed polynomial, these coefficients converge uniformly to its values at $j/M$ as $M\to\infty$.

The unnormalized coefficients count exactly the length-$M$ words already assigned to each output. Every interior binomial coefficient $\binom Mj$ is even, by $(1+x)^M=1+x^M$ modulo two. Retain the given decisions through $n$, and assign enough of the unassigned words in each interior Hamming class to each output to split the entire class in half. The two constant words remain live. All decisions on the event $L<M$ now have identically zero signed mass (separate fairness), with no termination later than $M$ on that event.

Attach a separately fair critical-slope tail on $L\ge M$. The combined allowance is finite (it may depend heavily on $M$). A finite table can encode the given prefix even if the original extractor is noncomputable. Bernstein coefficients are rational and a sufficient dyadic horizon can be found by enumeration.

### Fixed-cut analytic extension

The [capacity manuscript](../logarithmic_capacity_fair_extraction.tex), sections "The target and the contour" through "Computability", constructs the infinite tail for the fixed cut $N=16$. Its existence argument extends to any fixed dyadic $N=M\ge2$, as follows. This is a proof-level adaptation of the manuscript's analytic lemmas, not a new independent verification of those lemmas.

1. Use the same critical domain and normalized map $u(s)=s+O(s^2)$, the same boundary multiplier $B(s)=(1-s/s_-)^3$, and replace the initial mode index $16$ by $N$. Choose $e_N=1$ and subsequent bounded digits exactly as in the manuscript so that $F_0=B\sum_{n\ge N}e_n u^n$ is integral with parity $p_0(s)^N$, where $p_0=s+p_0^2$. The leading term is $s^N$, compatible with that parity. The two alternatives for each later digit are unchanged.
2. Put $F=(1-2s)^A F_0$ and $G(p)=F(pq)/(p^Nq)$. The quotient is holomorphic after removing endpoint singularities, with $G(0)=1$, $G(1)=0$ for $N\ge2$, and integral Taylor coefficients of parity $1/q$ at zero. Indeed $p_0(pq)=p$ as a germ at zero, and multiplication by $(1-2s)^A$ preserves parity.
3. The same compact-uniform bounds on the undamped family and its derivatives hold for each fixed $N$. Choose the damping exponent $A$ to give the derivative margin and strict real-interval bound on $G$ used for row zero. The fixed multiplier $(1-2s)^A/(w^N(1-w))$ is bounded on the reference contour, which avoids both foci. The localization and boundary square-integral lemmas are unaffected. The square-sum estimate acquires a constant depending on $N,A$ but retains its decay in the row index and the exponentially small factor in the degree allowance. Thus the same potential selects bounded digits with small positive-row norms by taking the degree allowance sufficiently large.
4. The initial-row approximation, subsequent degree elevation, integer transfer identities, rounding, and effective computations apply unchanged with those larger fixed allowances. The resulting signed zero-initial tail is $F(pq)$ and its complementary, sign-reversed one-initial tail is $-F(pq)$. The slope remains critical (indeed the logarithmic saving in that manuscript is preserved).

No bound uniform in $N$ for the resulting additive allowance has been obtained by this adaptation. The only use of the original fixed dyadic startup is its finite separately balanced block; the new finite prefix replaces it.

## 5. Consequences and the missing expectation estimate

For every finite horizon the critical class realizes exactly the same set of finite decision prefixes as the unrestricted class. Hence, for every prior and every positive integer $m$,

$$
\inf_{E\in\mathcal F_{\rm crit}}\mathbb E_\pi[\min(\tau_E,m)]
=\inf_{E\in\mathcal F}\mathbb E_\pi[\min(\tau_E,m)].
$$

The same equality of infima holds for any bounded function of the stopping time: couple the finite-prefix approximants on the original input and use bounded convergence. Finite-horizon CDF values are exactly attainable in either class whenever attainable in the other.

For each original $E$, choose a splice $E_n$ agreeing through $n$. Then $\tau_{E_n}\to\tau_E$ almost surely under every bias and under the prior, and the total variation distance between their stopping-time laws is at most $\Pr_\pi(\tau_E>n)$. This does not imply convergence of the means.

Let $M_n>n$ be the dyadic horizon and $D_n$ the full affine allowance of $E_n$. A sufficient bound is

$$
J_\pi(E_n)-\mathbb E_\pi[\min(\tau_E,n)]
\le (M_n-n)\Pr_\pi(\tau_E>n)
+\mathbb E_\pi[(C_{\rm opt}L+D_n-M_n)_+\mathbf1_{\{L\ge M_n\}}].
$$

On $L<M_n$ the new rule stops by $M_n$; on $L\ge M_n$ it obeys its affine bound. The first term includes all inputs surviving $n$. Integrability of the original rule gives $n\Pr_\pi(\tau_E>n)\to0$, but does not control an arbitrary $M_n/n$, nor the allowance $D_n$. Bounding the two terms by quantities tending to zero would prove the no-penalty conjecture (and the strong density conjecture with the same splice).

The remaining issue is quantitative completion, not finite-prefix feasibility. In particular, one must not interchange the infimum over allowances with a limit of truncated costs without an additional uniform-integrability argument.

## 6. Exact finite integer models

For a finite horizon $N$, count reachable words by depth $n$, zero count $k$, and initial run length $\ell$ once the first change has occurred. Include constant-prefix states explicitly. For each state split its incoming count into the two output counts and the continuation count, all nonnegative integers. Each continued word generates one child of either symbol, giving exact flow conservation. Every such integer flow can be realized by assigning decisions to actual words in each state.

At fixed $D$, forbid continuation at the last permissible depth for each nonconstant state; constant prefixes cannot stop. Require each cumulative output probability through $N$ to be at most $1/2$ at a finite set of rational biases. Minimize the sum of prior-weighted continuation counts at depths below $N$ (the truncated expected cost).

Use nested increasing horizons and nested bias grids whose union is dense in $(0,1)$. These finite problems give monotone lower bounds on $V_\pi(D)$, converging to it for feasible fixed $D$. Indeed, realize minimizers as finite trees and take a diagonal subsequence. For each finite depth and each bias in the dense union, the limiting partial output probabilities are at most $1/2$, hence by polynomial continuity the same holds for every bias. The fixed deadline gives almost-sure termination, so the limiting probabilities sum to one and must both equal $1/2$. The limit's truncated costs at each fixed depth are bounded by the limiting lower bound, and monotone convergence gives the result. This is an abstract convergence theorem, not an effective error estimate for the lower bounds.

For a finite startup balanced separately at a common terminal horizon, exact fairness reduces to integer equalities for its signed Hamming-class counts. Such finite models yield constructive upper bounds when a known critical tail is attached.

## 7. Reproduced strict prior-dependent improvement

The $L=7$ exceptional branch in the [fast extractor manuscript](fast-fair-extraction.tex), section 7, can be reoptimized without changing any other decision, the padded positive counts, its 16-toss suffix horizon, or the critical completion. For the zero-start branch let $a_{mk}$ and $c_{mk}$ count positive and continued live suffixes at suffix depth $m$ and zero count $k$; the other orientation is complement-and-sign-reversal. The recurrence is $w_{00}=1$, $w_{mk}=c_{m-1,k-1}+c_{m-1,k}$, with $a_{mk}+c_{mk}\le w_{mk}$ and $c_{16,k}=0$. Hold fixed each padded positive count $\sum_{m,k}a_{mk}\binom{16-m}{j-k}$ from the original table. The symmetric beta-prior objective for this branch is $2\sum_{m,k}c_{mk}w_\pi(7+k,1+m-k)$.

A floating-point mixed-integer optimization reproduced a replacement whose feasibility and rational cost differences can be verified exactly by [the standalone checker](../scripts/bayesian/verify_branch.py). The reported figures are contributions of this branch (both orientations) to the expected excess after the first change, **not total expected overhead**.

| Prior | Original branch | Replacement branch |
| --- | ---: | ---: |
| Beta(2,2) | 0.0595860643 | 0.0595918574 |
| Beta(10,10) | 0.0475003318 | 0.0474992361 |

The exact saving under Beta(10,10) is $12991/11856729402>0$. The exact increase under Beta(2,2) is $1077/185910725>0$. Thus the two rules are strictly preferred in opposite orders under these two priors. Both retain the critical slope and allowance $78$ since the only changed decisions are inside the same branch with the same horizon. This proves prior-dependent improvement over a specified existing rule, not Bayesian optimality of either rule. Solver optimality is not certified, and no assertion is made about retaining the original uniform numerical overhead bound for the replacement.

Run the exact verifier with:

    python3 scripts/bayesian/verify_branch.py

## 8. Priorities and further open questions

1. Quantitative splicing: control the first-change tail allowance as the dyadic cut grows, and avoid a large single Bernstein elevation by incremental completion of partial trees.
2. Determine the exact Bayes optimum for Beta(2,2), and then characterize the symmetric beta family, asymmetric priors and more general prior measures.
3. Jointly optimize startup decisions, rather than one exceptional branch at a time. Exploit the full signed-polynomial cancellation conditions rather than unnecessarily forcing per-class or per-length balance early.
4. Introduce prior-weighted objectives into conformal-digit selection, contour row representation, and integer rounding, while maintaining exact fairness and critical-slope feasibility.
5. Compute and certify the expected-cost/allowance frontier $D\mapsto V_\pi(D)$, and address attainment and computability.
6. Strengthen the bounded-cost density result to $L^1$ density, or find a prior exhibiting a strictly positive expectation penalty. In particular investigate priors with slow integrable decay toward the bias endpoints.

The central open question is whether the sharp pathwise slope and unrestricted Bayesian optimum are compatible at the level of infima. The finite-prefix theorem removes a qualitative obstruction, but the full expected-cost conjecture is not proved.
