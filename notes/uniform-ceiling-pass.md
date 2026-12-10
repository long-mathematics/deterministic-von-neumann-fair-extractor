# Uniform ceilings, finite certificates, and endpoint compactness

This note studies deterministic fair extraction with pathwise deadlines. The input is an i.i.d. binary sequence with unknown zero probability `p in (0,1)`. The rule has no external randomness, must be exactly fair at every bias, and must terminate on every nonconstant sequence. Let `L` be the initial constant run length. Thus the first change occurs at `L+1`.

**Status.** The unrestricted uniform `3/2` conjecture is not resolved here. The results below give a complete finite feasibility characterization, endpoint-attainment results, an explicit strict-slack lemma, a restriction on independent startup patches, and two exact finite startup certificates. None of these finite certificates is an infinite extractor at its displayed coefficient.

## 1. Packet representation and a complete finite hierarchy

Fix any integer deadline profile `t_L >= L+1`, and put `R_L=t_L-L-1`. Padding a decision to its deadline preserves its probability. For orientation `o in {0,1}` and tail weight `0 <= j <= R_L`, let `x_(L,o,j)` be the number of read tails labelled heads, where the weight counts symbols equal to the initial symbol. The allowed integers are precisely

$$
 0\le x_{L,o,j}\le {R_L\choose j}.
$$

Any such counts are realizable: choose that many of the tails of each weight, for example in lexicographic order. There is no complement-symmetry assumption. A universally fair rule cannot stop at a constant prefix: its output would have probability at least `p^t` or `(1-p)^t`, exceeding one half for some bias. Consequently the packet representation includes every rule satisfying the profile.

Write `q=1-p`. The heads probability from run lengths below `N` is

$$
 P_N(p)=\sum_{L=1}^{N-1}\sum_{j=0}^{R_L}
 \left(x_{L,0,j}p^{L+j}q^{R_L-j+1}
       +x_{L,1,j}q^{L+j}p^{R_L-j+1}\right).
$$

The probability of the remaining event is exactly

$$
 r_N(p)=\Pr_p(L\ge N)=p^N+q^N.
$$

Let `Q_N` be any nested finite sets of rational biases whose union is dense in `(0,1)`. For example, use all fractions with denominator at most `N`. Define the finite feasibility problem `H_N` by the integer packet bounds and, for every `p in Q_N`,

$$
 \frac12-r_N(p)\le P_N(p)\le\frac12. \tag{1}
$$

These are finite rational linear inequalities in bounded integer variables. Equivalently, for the signed prefix mass `F_N=2P_N-(1-r_N)`, they say `|F_N(p)| <= r_N(p)`.

**Theorem 1 (complete finite hierarchy).** A fair deterministic rule with deadline profile `t_L` exists if and only if every `H_N` is feasible.

*Proof.* Necessity follows because the unassigned heads mass lies between zero and `r_N`. For sufficiency, the restriction of a feasible assignment at level `N` to a smaller level `m` is feasible there. Indeed, for each `p in Q_m`,

$$
 0\le P_N(p)-P_m(p)\le r_m(p)-r_N(p),
$$

so (1) at `N` implies (1) at `m`. The bounded integer assignments form a finitely branching tree with nonempty levels. An infinite branch exists by Koenig's lemma and provides packet counts at every run length. Realize these counts deterministically. For any bias in the union of the `Q_N`, the interval in (1) shrinks to `{1/2}`, proving fairness at that bias. The full heads probability is continuous on `(0,1)`: on each closed interval `[delta,1-delta]`, the remaining mass is at most `2(1-delta)^N`, so the polynomial prefix probabilities converge uniformly. Fairness on a dense set therefore gives fairness at every bias. Every sequence with finite `L` stops at the prescribed finite deadline. ∎

Thus an infeasible profile always has a finite exact obstruction. This is a completeness statement, not a claim that a fixed computational cutoff is enough, or that a floating-point mixed-integer solver's answer is a certificate. A rational infeasibility witness or a finite exhaustive proof is still needed to certify a negative computational result.

## 2. Endpoint compactness for the uniform coefficient

Let

$$
 C_{\rm zero}=\inf\{c:\text{a fair rule satisfies }T(L)\le\lceil cL\rceil
                    \text{ for every }L\ge1\}.
$$

The familiar `2L` construction makes the admissible set nonempty. Rules with a common finite deadline at each fixed `L` form a compact product of finite decision sets. Fairness is closed in this product, because the omitted probability beyond `L>=N` is bounded by `p^N+q^N`, independently of the rule.

**Theorem 2 (periodic endpoint allowance).** There exists a fair rule satisfying

$$
 T(L)\le\lfloor C_{\rm zero}L\rfloor+1\qquad(L\ge1). \tag{2}
$$

In particular:

- If `C_zero` is irrational, the infimum is attained with the ceiling deadline.
- If `C_zero=u/v` in lowest terms, (2) exceeds the desired ceiling by one toss only when `v` divides `L`.

*Proof.* If the infimum is already attained there is nothing to prove. Otherwise take admissible `c_n` decreasing to `C_zero`. For each fixed `L`, their integer deadlines eventually equal `floor(C_zero L)+1`. Pad all rules to the deadlines of the first rule, then extract a subsequence whose decisions stabilize successively at each run length. The limiting rule satisfies (2), and fairness passes to the limit by the uniform tail bound just stated. When `C_zero L` is not integral, the right side of (2) equals its ceiling. ∎

Consequently, endpoint nonattainment for the uniform ceiling problem would force the optimal coefficient to be rational. In particular, if the infimum were `3/2`, compactness alone would give the desired bound at odd `L` and at most one extra toss at even `L`; removing those even-run exceptions remains a substantive problem.

### Fixed additive constants

For a fixed real `D >= 0`, define

$$
 c_D=\inf\{c:\exists\text{ fair rule with }T(L)\le cL+D\text{ for all }L\}.
$$

**Theorem 3 (fixed-allowance attainment).** Every `c_D` is attained. Moreover, along nonnegative integer `D`, the sequence is nonincreasing and

$$
 \lim_{D\to\infty}c_D=C_{\rm opt},
$$

where `C_opt` is the unrestricted affine infimum. The affine endpoint is attained with some finite additive constant if and only if `c_D=C_opt` for some nonnegative integer `D`.

*Proof.* For coefficients decreasing to `c_D`, the integer deadline `floor(cL+D)` stabilizes at `floor(c_D L+D)` for each fixed `L`; the preceding compactness argument now gives the exact endpoint. Increasing `D` enlarges the feasible class. Every finite real allowance is bounded above by a nonnegative integer allowance, so the infimum over integer `D` is precisely `C_opt`. This also proves the final equivalence. ∎

This theorem isolates the remaining affine-endpoint issue: one must determine whether a minimizing sequence can keep its additive allowance bounded. Compactness does not itself supply such a bound.

## 3. Strict asymptotic slack defeats sharpness of a uniform coefficient

**Theorem 4 (strict-slack lemma).** Suppose a rule satisfies `T(L) <= ceil(cL)` for every positive `L`, and

$$
 \limsup_{L\to\infty}\frac{T(L)}L<c.
$$

Then the same rule satisfies `T(L) <= ceil((c-epsilon)L)` for some `epsilon>0` and every positive `L`.

*Proof.* Choose `a<c` and `M` so that `T(L)<=aL` whenever `L>=M`. For each `L<M`, the ceiling inequality gives the strict inequality `T(L)-1<cL`. There are only finitely many such positive gaps. Choose

$$
 0<\epsilon<\min\left\{c-a,\min_{1\le L<M}
                  \left(c-\frac{T(L)-1}{L}\right)\right\}.
$$

The tail satisfies the smaller deadline directly. On the finite prefix, `(c-epsilon)L>T(L)-1`, which is equivalent to `ceil((c-epsilon)L)>=T(L)`. ∎

There is an explicit version. Suppose `c=u/v` is rational in lowest terms, `T(L)<=aL+D`, and `a<c`. Choose an integer

$$
 M>\max\{1,2\max(D,0)/(c-a)\}.
$$

Any

$$
 0<\epsilon<\min\{(c-a)/2,1/(vM)\}
$$

works. For `L<M`, the positive ceiling gap `c-(ceil(cL)-1)/L` is at least `1/(vL)`. For `L>=M`, the affine bound is at most `((a+c)/2)L`.

**Consequence for the `3/2` conjecture.** If an affine rule with coefficient below `3/2` can be modified on finitely many run lengths so that it satisfies the uniform `3/2` ceiling, then that modified rule has a strictly better uniform coefficient. Such a patch would prove existence at `3/2` and simultaneously disprove the conjecture that `3/2` is the optimal infimum. This conclusion is conditional on constructing the actual fair patch; an eventual bound alone does not provide it.

## 4. Which startup cutoffs permit independent fairness?

A useful splice would balance a finite startup event separately and then use a separately fair tail. There is an arithmetic restriction on the cutoff.

**Theorem 5 (startup parity).** For an integer `N>=2`, the event `1<=L<N` admits a deterministic signing that is fair on that event for every bias and has finite per-level deadlines if and only if `N` is a power of two.

*Proof.* There are finitely many run lengths, so the decisions may be padded to a common finite horizon. The signed probability is an integer polynomial in `p`, after substituting `q=1-p`. Modulo two, signed and unsigned probabilities agree. Separate fairness therefore requires

$$
 1-p^N-(1-p)^N\equiv0\pmod2.
$$

This is equivalent to all the intermediate binomial coefficients of order `N` being even, which holds exactly for powers of two. Conversely, if `N` is a power of two, at horizon `N` the event consists of all nonconstant words. Each interior Hamming class has even cardinality `binom(N,k)` and can be split equally. ∎

When a finite startup and its complementary tail are both separately fair, they can be spliced after observing the first change. But the cutoff must meet the lemma, and the tail deadline must hold from that cutoff onward. In the affine construction the tail starts at a chosen dyadic `N`, while the additive allowance depends on that construction. Its eventual `3/2` bound may begin later than `N`; simply moving the cutoff to that later point can destroy separate fairness. This is a genuine gap in the proposed patching route.

## 5. Exact finite startup certificates

The independent checker [check_uniform_ceiling_pass.py](../scripts/check_uniform_ceiling_pass.py) contains two integer packet certificates:

| Startup event | Deadline on that event | Common horizon | Packet counts checked |
| --- | --- | ---: | ---: |
| `1 <= L < 16` | `T(L) <= min(16, ceil(69L/50))` | 16 | 82 |
| `1 <= L < 32` | `T(L) <= min(32, ceil(37L/25))` | 32 | 352 |

Both signings are exactly fair conditional on their entire startup event for every bias. They need not balance individual dyadic subblocks. The second coefficient is `37/25=1.48`, already below `3/2` on these finite run lengths.

For each tail weight, the verifier checks that its heads count is an integer between zero and the binomial capacity. It pads every decision to the common horizon and checks that each interior Hamming class has exactly half its words labelled heads. It also verifies every stated deadline using integer arithmetic. The certificates were obtained by a mixed-integer search; the verifier has no solver dependency and uses no floating-point arithmetic.

Run:

```sh
python3 scripts/check_uniform_ceiling_pass.py
```

These certificates eliminate a startup obstruction through run length 15 at coefficient `1.38`, and through run length 31 at coefficient `1.48`. They do not provide compatible infinite tails. Feasibility at every finite cutoff in Theorem 1, or an explicit compatible tail construction, is still required to settle the uniform conjecture.

## Remaining uniform questions

1. Is `C_zero=3/2`, or can an infinite rule attain a smaller uniform ceiling coefficient?
2. Can the complete rational feasibility hierarchy produce an exact obstruction near the proposed critical value?
3. Can one construct a tail beginning at one of the certified cutoffs with the required ceiling and exactly matching global fairness?
4. Is `C_zero` equal to `C_opt`, or does the startup constraint create a genuine gap?
5. If the optimal uniform coefficient is rational, is its ceiling endpoint attained? Theorem 2 narrows a possible failure to the corresponding denominator multiples.
