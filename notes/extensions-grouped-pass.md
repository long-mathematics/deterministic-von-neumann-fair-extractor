# Uniform outputs, loaded dice, and separate-block obstructions

## Scope

The input alphabet has $d\ge 2$ symbols, drawn independently with a fixed
unknown probability vector. At least two symbols have positive probability.
The rule is deterministic, uses no external randomness, and must stop on
**every nonconstant input sequence**, including eventually constant sequences.
The initial constant run has length $L$. A uniform $m$-output extractor,
where $m\ge2$ is fixed, has outputs $0,\ldots,m-1$, each of probability
$1/m$, for every allowed input probability vector.

These results concern that pathwise model. Classical entropy-efficiency
results for loaded dice, such as [Juels, Jakobsson, Shriver and Hillyer
(2000)](https://doi.org/10.1109/18.841170), concern a different optimization
criterion. No priority claim is made for the elementary constructions below.

## 1. The two-output obstruction persists at arbitrary finite horizons

**Theorem 1.** On a binary source, a deterministic rule which separately
balances a dyadic run block $N\le L<2N$, for $N$ a power of two, cannot
have $m>2$ equally likely outputs conditional on that block. This holds
with arbitrary finite per-level deadlines, without a common-horizon
restriction or complement symmetry. The same obstruction holds on a group
$N\le L<4N$ with $N$ a power of four.

**Proof.** There are finitely many run lengths in either block. Pad all
decisions to the largest of their finite deadlines. The probability of each
output on the block is a polynomial in $p$ with integer coefficients,
because each terminal cylinder has probability $p^a(1-p)^b$.

For the dyadic block, the total probability is

$$
B_N(p)=p^N+(1-p)^N-p^{2N}-(1-p)^{2N}.
$$

Its coefficients are all even: modulo two, the Frobenius identity gives
$p^N+(1-p)^N=1=p^{2N}+(1-p)^{2N}$. Its leading coefficient is $-2$.
Thus its integer-polynomial content is exactly two. If $m$ output
polynomials were equal, each would be $B_N/m$, so $m$ would divide two.
For the grouped block replace $2N$ by $4N$; the same two observations
give content two. This proves the claim. $\square$

This extends the manuscript's fixed-horizon two-bit obstruction. It does
not prohibit multiple output bits under global fairness: the next two
constructions explicitly achieve them. Their intermediate residual events
are not complete dyadic intervals of initial run lengths.

## 2. Every fixed prime-power number of outputs is achievable

**Theorem 2.** For any finite input alphabet and any prime power
$m=\ell^a$, there is an explicit deterministic uniform $m$-output
extractor satisfying

$$
\boxed{T_m(L)\le mL\quad(L\ge1).}
$$

The word "explicit" permits finite enumeration of type classes; no
claim of computational efficiency is intended.

**Construction and proof.** Put $M=\ell^{a-1}$. At stage $r\ge0$, put
$N_r=\ell^r$, $h_r=MN_r$, and let $R_r$ consist of the words of
length $h_r$ whose $M$ consecutive blocks of length $N_r$ are each
constant. No output is made at stage zero: $R_0$ consists of all words
of length $M$.

For formal variables $x_1,\ldots,x_d$, the type-count polynomial of $R_r$
is

$$
Q_r(x)=\left(\sum_{i=1}^d x_i^{N_r}\right)^M.
$$

Coefficientwise,

$$
Q_r(x)\equiv \left(\sum_{i=1}^d x_i\right)^{h_r}\pmod{\ell^a}.
\tag{1}
$$

Indeed Frobenius gives the congruence modulo $\ell$ before taking the
$M\text{th}$ power. If $A\equiv B\pmod{\ell}$, then
$A^{\ell^{a-1}}\equiv B^{\ell^{a-1}}\pmod{\ell^a}$. This follows
inductively by the binomial theorem: a congruence modulo $\ell^k$
improves to one modulo $\ell^{k+1}$ on raising to the $\ell\text{th}$ power.
This argument also applies when $\ell=2$.

A word in $R_{r+1}$ has its first $h_r$ letters in $R_r$, since every
block of length $N_r$ in that prefix lies inside a constant block of length
$\ell N_r$. Thus the residual sets are nested as cylinder events.

At stage $r+1$, extend every still-active word to length $h_{r+1}$,
retain exactly $R_{r+1}$, and stop on the others. By (1), the number of
newly stopped words of every type is divisible by $m$: their polynomial is
$Q_r(x)(\sum_i x_i)^{h_{r+1}-h_r}-Q_{r+1}(x)$, which is coefficientwise
zero modulo $m$. In each type,
distribute those words equally among the $m$ outputs, using a fixed
lexicographic order. Words of a type have equal probability for every
input probability vector, so each stage contributes equal probability to
each output.

Every residual word at stage $r$ begins with $N_r$ equal symbols. A
sequence of initial run length $L$ therefore stops no later than the
first stage with $N_r>L$. For that stage $N_r\le \ell L$, and hence
$h_r=MN_r\le mL$. This is a pathwise statement. Under any nondegenerate
i.i.d. law all constant sequences have probability zero, so total output
probabilities sum to one and are each $1/m$. $\square$

For $m=2^k$, the uniform label can be identified with $k$ jointly
independent fair bits. For $m=2$, this gives the familiar $2L$ deadline
for a loaded die of any finite number of faces. For $m=3$, it gives
$3L$; for $m=4$, it gives $4L$. The theorem resolves existence under
the required pathwise termination condition and supplies a simple
purely multiplicative deadline. The sharper optimal affine coefficient
for binary sources is identified in Section 5.

## 3. Arbitrary output cardinality with a coefficient independent of *m*

**Theorem 3.** For every $d,m\ge2$, put

$$
h_0=\max\left(1,\left\lceil\frac{m-2}{d-1}\right\rceil\right).
$$

There is a deterministic uniform $m$-output extractor such that

```math
\boxed{T_{d,m}(L)\le
\max\{dh_0+1,\ d^2L+d+1\}.}
\tag{2}
```

In particular, for a binary source and every fixed $m\ge2$,

```math
\boxed{T_{2,m}(L)\le \max\{2m-3,\ 4L+3\}.}
\tag{3}
```

Thus the affine slope can be bounded by four independently of the number
of requested output values; the finite startup allowance depends on $m$.
This elementary bound also controls that allowance explicitly. The
capacity construction cited in Section 5 gives a sharper affine slope
for binary sources, without a quantitative bound on its allowance.

**Proof.** Use horizons $h_{r+1}=dh_r+1$, beginning with every word of
length $h_0$ active. At a subsequent horizon $H=dN+1$, where $N$ was
the previous horizon, write

```math
B_H(\mathbf n)=\binom{H}{n_1,\ldots,n_d},\qquad
\rho_H(\mathbf n)=B_H(\mathbf n)\bmod m\in\{0,\ldots,m-1\}.
```

Retain exactly $\rho_H(\mathbf n)$ words of each type, chosen from
descendants of the $d$ constant words of length $N$. Such descendants
are all active because the constant words have never been stopped.

We check that there are enough choices. For a constant type there is
exactly one available word and $\rho_H=1$. For a nonconstant type,
$H=dN+1$ ensures that some $n_i\ge N+1$. Among words with the first
$N$ symbols equal to $i$, the remaining type has at least two positive
entries and length $H-N$. Its multinomial coefficient is at least
$H-N\ge(d-1)h_0+1\ge m-1$. Consequently every required residual count
can be realized.

By induction the active count at every type, after padding earlier
decisions to the current horizon, is congruent to the full multinomial
count modulo $m$: previously stopped words were split equally among
the outputs within each type. Removing the chosen residues therefore
leaves a nonnegative multiple of $m$ in every type. Split those words
equally among the outputs, again lexicographically. This proves exact
fairness at every stage.

After horizon $h_r$, every residual sequence has initial run at least
$h_{r-1}$. If $`L<h_0`$, stopping occurs by $h_1=dh_0+1$. Otherwise,
at the first stage $r\ge2$ with $h_{r-1}>L$, one has
$h_{r-2}\le L$, and

$$
h_r=d^2h_{r-2}+d+1\le d^2L+d+1.
$$

All nonconstant sequences therefore stop. The stagewise equal type
counts imply uniform output under every nondegenerate i.i.d. law, just as
in Theorem 2. For $d=2$, (3) follows directly, including $m=2$, when
the startup case is empty. $\square$

The proof supplies finite, computable choices. It does not require
sampling from an auxiliary distribution, deciding an equality between
unknown real probabilities, or restarting on a tail that might be constant.

### A necessary startup cost

**Proposition 3a.** Any binary uniform $m$-output rule in this model must
satisfy

```math
T_m(1)\ge t_m,\qquad
t_m:=\min\{t\ge2:m(t-1)^{t-1}\le t^t\}.
\tag{4}
```

In particular, $T_m(1)>m/e$. A bound $T_m(L)\le CL+D$ therefore requires
$D\ge t_m-C$. At any fixed slope, a startup allowance growing at least
linearly with $m$ is unavoidable. For $k$ jointly uniform output bits this
is exponential in $k$, since $m=2^k$.

**Proof.** Consider the nonconstant sequence $01^\infty$, whose initial
run is one. If it stops at time $t$, all sequences with the same prefix
$01^{t-1}$ produce the same output. That output has probability at least
$p(1-p)^{t-1}$, whereas uniformity requires probability $1/m$. Maximizing
over $p$ gives

$$
\frac1m\ge\frac1t\left(1-\frac1t\right)^{t-1}.
$$

This is the exact integer inequality in (4). Its reciprocal is
$`t(1+1/(t-1))^{t-1}<et`$, giving $`m<et`$. $\square$

Thus the $O(m)$ startup in Theorem 3 has the correct order as the number
of output values grows, although its constant has not been optimized.

## 4. Exchangeability is an automatic extension of global fairness

**Theorem 4.** A deterministic rule with the preceding pathwise stopping
property, fair for every nondegenerate i.i.d. law on a fixed finite
alphabet, remains fair for every infinite exchangeable law under which
$L<\infty$ almost surely. The pathwise deadlines are unchanged.

One can deduce this from the de Finetti representation, but the following
finite sampling argument proves precisely the assertion needed here.

**Proof.** Write $A_j$ for output $j$. Fix $N$, and choose
$`H\ge\max_{L<N}T(L)`$. If a worst-case profile was not specified in
advance, these maxima still exist: for each fixed $L$, the corresponding
two-symbol or finite-alphabet cylinder set is compact, and its finite
stopping cylinders form an open cover.

The following bounded function of the first $H$ coordinates

```math
F_{H,j}=\mathbf1_{\{\tau\le H,A_j\}}
-\frac1m\mathbf1_{\{\tau\le H\}}
```

has absolute i.i.d. expectation at most
$\Pr(\tau>H)\le\sum_i p_i^N$, because the eventual output is uniform.
The same inequality holds at degenerate probability vectors: both sides
are continuous polynomials in the probabilities for fixed $H,N$.

For an exchangeable sequence, condition on its first $M\ge H$ values
and sample $H$ indices uniformly. Sampling without replacement has,
after averaging, the same law as its first $H$ coordinates. Sampling
with replacement gives an i.i.d. law with the empirical probability
vector $\widehat p_M$. Their expectations of a bounded function differ
by at most a constant times the collision probability, which is at most
$H(H-1)/(2M)$. Hence, after sending $M\to\infty$,

$$
|\mathbb E F_{H,j}|\le \Pr(L\ge N).
$$

Here the same without/with-replacement comparison at sample size $N$
shows that $\mathbb E\sum_i\widehat p_{M,i}^N\to\Pr(L\ge N)$.
Also $\Pr(\tau>H)\le\Pr(L\ge N)$ pathwise. Therefore

$$
\left|\Pr(A_j)-\frac1m\right|\le2\Pr(L\ge N)\longrightarrow0.
$$

This proves uniformity. $\square$

This applies to the unrestricted affine extractor, not only the dyadic
construction. The stronger conditional-on-block or conditional-on-type
fairness of the dyadic construction is a separate property. Infinite
exchangeability and almost-sure finite initial run are essential to this
formulation; arbitrary dependent binary sources are not included.

## 5. The binary capacity threshold is independent of *m*

This section uses the analytic lower test proved in
[the affine manuscript](global-affine-constant.tex).
The matching upper test is proved in the companion note
[The same affine capacity threshold for every fixed finite output alphabet](multi-output-capacity.md).

**Proposition 5.** Let $C_m$ denote the infimum of affine coefficients
for uniform $m$-output extraction from a binary source. Then

```math
C_m\ge 1+\inf\{b>0:\mathrm{cap}(K_b)\ge1\}
=C_{\rm opt}.
```

**Proof.** Suppose a rule has deadline $(1+b)L+D$. Fix one output
category and let $A(p)$ be its probability restricted to inputs starting
with zero, and $B(q)$ its probability restricted to inputs starting with
one. Each is an integral Taylor germ at zero and is holomorphic in the
same orientation domain $D_0$ as in the affine manuscript. Fairness is
$A(p)+B(1-p)=1/m$.

Set $f(p)=mA(p)-p$ near zero. It glues near one to
$(1-p)-mB(1-p)$. If $\ell$ is any prime divisor of $m$, its two
local reductions are $-p$ and $1-p$, respectively. A rational
$f=P/Q$ in jointly primitive integer form would give
$P\equiv-pQ$ and $P\equiv(1-p)Q\pmod\ell$. Subtraction forces both
$P,Q$ to vanish modulo $\ell$, a contradiction.

The same symmetric transforms
$U(s)=f(p)+f(1-p)$ and
$V(s)=(f(p)-f(1-p))/(2p-1)$, $s=p(1-p)$, have integral Taylor
coefficients. At least one is nonrational. If $\mathrm{cap}(K_b)<1$,
the manuscript's monic-polynomial/Hankel argument forces both to be
rational. Thus the same obstruction holds. $\square$

The companion note constructs an antisymmetric analytic target modulo
$m$, spreads its endpoint contribution across finitely many rows, and
rounds real color packets into the integer simplex. It proves the
matching strict upper test for every fixed $m$. Consequently,

$$
\boxed{C_m=C_{\rm opt}\qquad(m\ge2).}
$$

In particular, each strictly feasible slope in the binary affine
manuscript, including $1.38$, permits any fixed finite number of uniform
outputs with a finite $m$-dependent allowance. This equality concerns an
infimum: neither attainment at the critical slope nor a common allowance
as $m$ grows is asserted. Proposition 3a rules out a common allowance at
any fixed slope.

The same companion argument proves that every fixed nontrivial finite
rational target law has affine infimum $C_{\rm opt}$. Combine uniform
labels for its upper bound; a nontrivial event of rational probability
gives the corresponding modular lower obstruction.

The elementary bounds in Theorems 2 and 3 remain useful because they have
explicit deadlines and apply to every finite input alphabet. The optimal
affine coefficient for sources with more than two input symbols is still
open. In the model used here, probability vectors with zero coordinates
are allowed, so restricting to a two-symbol face always gives the lower
bound $C_{\rm opt}$.

## 6. A general algebraic obstruction for groups [N,4N)

The grouped coefficient remains unresolved between the manuscript's
$1.550520198955\ldots$ lower bound and $1.585$ upper bound. The
following test broadens the possible lower-bound witnesses.

Let $H\in\mathbb Z[s]$ be monic, with $H(0)$ and $H(1)$ both odd,
and let $a_1,\ldots,a_{2d}$ be the roots, with multiplicity, of
$H(p(1-p))$, where $d=\deg H$. Put

$$
v_j=\min(|a_j|,|1-a_j|),\quad S_j=|a_j|+|1-a_j|,
\quad g_j(b)=\log v_j+b\log S_j.
$$

**Proposition 6.** If

```math
\sum_{j=1}^{2d}\max\{g_j(b),4g_j(b)\}<0,
\tag{5}
```

no affine coefficient $1+b$ is possible for rules separately fair on
all sufficiently large groups $[N,4N)$, $N$ a power of four.

**Proof.** The zero-run signed mass $J_N(p)$ is integral and satisfies
$J_N\equiv p^N-p^{4N}\pmod2$. The roots of the latter polynomial over
an algebraic closure of $\mathbb F_2$ are exactly $\mathbb F_4$,
because $N$ is a power of four. For $p\in\mathbb F_4$,
$p(1-p)=p+p^2\in\mathbb F_2$. The assumptions on $H(0),H(1)$
therefore show that $H(p(1-p))$ and $J_N(p)$ are coprime modulo two.
Their resultant is a nonzero odd integer; up to sign it is
$\prod_j J_N(a_j)$, so the product of absolute values is at least one.

Separate fairness allows each conjugate to be bounded using the smaller
of its two initial-run orientation moduli, giving

$$
|J_N(a_j)|\le K_j\sum_{L=N}^{4N-1}e^{L g_j(b)}.
$$

The $K_j$ depend on the finite additive allowance and the witness but
not on $N$. Taking logarithms, dividing by $N$, and taking upper limits
gives the right side of (5) as an upper bound for the normalized log
resultant. A negative bound contradicts its nonzero integer magnitude.
$\square$

Taking $H(s)=s^2+s+1$ recovers the manuscript's bound. An exploratory
floating-point search through monic $H$ of degrees one through four
with all other coefficients in $[-4,4]$ found no stronger witness.
This search is not an optimality proof and is not a certified bound.

## Status after this pass

| Question | Result |
| --- | --- |
| More than one bit under separate dyadic/grouped balance | Impossible, even at arbitrary finite horizons |
| Fixed uniform $m$ outputs with every-nonconstant termination | Constructed for every $m\ge2$ |
| Loaded finite dice with pathwise linear deadlines | Constructed for every $d,m\ge2$ |
| Prime-power outputs from any finite alphabet | Elementary purely multiplicative $T(L)\le mL$ |
| Arbitrary fixed uniform outputs from binary source | Exact affine infimum $C_m=C_{\rm opt}$; companion capacity proof |
| Fixed nontrivial rational output laws from binary source | Exact affine infimum $C_{\rm opt}$; companion capacity proof |
| An explicit elementary binary deadline for every $m$ | $`T(L)\le\max\{2m-3,4L+3\}`$ |
| Startup dependence on output cardinality | Linear order in $m$ is necessary at any fixed slope |
| Exchangeable-source extension | Holds for every universally fair rule in this model |
| Capacity lower obstruction for $m$ outputs | Same obstruction as for one fair bit |
| Optimal grouped-block coefficient | Still open; broader algebraic test obtained |
| Optimal affine coefficient for more than two input symbols | Still open |

The proofs above are mathematical arguments. The accompanying
`scripts/check_extensions_pass.py` checks selected finite integer
instances of the residue constructions and polynomial-content
obstructions, as well as the exact startup thresholds; those computations
do not replace the all-parameter proofs. The companion capacity note has
its own finite algebra checks in
[the multi-output checker](../scripts/check_multi_output_capacity.py).
