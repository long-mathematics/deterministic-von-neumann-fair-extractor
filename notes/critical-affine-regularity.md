# Critical affine extraction: analytic obstruction and effectivity

This companion note works in the deterministic, bias-independent model of
`global-affine-constant.tex`: exact fairness for every iid Bernoulli bias
in (0,1), termination on every nonconstant sequence, and a finite worst-case
deadline at each initial run length. All constants are uniform in the bias.
The capacity characterization is used as a theorem of that manuscript;
the arguments below do not independently formalize its proof.

## 1. The capacity-one boundary obstruction

Write $b_{\ast} = C_{\rm opt} - 1$. The continuity and strict monotonicity result in
[the capacity note](capacity-threshold-pass.md) gives $\mathrm{cap}(K_{b_{\ast}}) = 1$.

**Theorem.** Suppose a globally fair rule has

$$T(L)\le (1+b_{\ast})L+o(L).$$

Let f be its glued zero-orientation signed probability function, and put
s=p(1-p). At least one of

$$U(s)=f(p)+f(1-p),\qquad
V(s)=\frac{f(p)-f(1-p)}{2p-1}$$

has the property that its Laurent germ G(1/t) has the entire curve
$\partial K_{b_{\ast}}$ as a natural boundary. In particular $f$ is not D-finite
(and therefore is neither algebraic nor rational).

Here a natural boundary means that there is no holomorphic continuation
through any point of the stated curve from its exterior. A D-finite
function is one satisfying a nonzero linear differential equation with
polynomial coefficients.

### Proof

Put $S(p)=|p|+|1-p|$ and $`D_0=\{p: |p|S(p)^{b_{\ast}}<1\}`$.
The contribution of run length L is bounded on compact subsets of D_0
by a fixed factor times

$$\bigl(|p|S(p)^{b_{\ast}}\bigr)^L S(p)^{o(L)}.$$

The exponential decay dominates the subexponential factor uniformly on
each compact subset. Thus the orientation series is holomorphic on D_0.
Fairness glues it to the negative of the opposite orientation on 1-D_0,
as in the original lower-bound argument. The integral Taylor coefficients
and their incompatible residues at zero and one are unchanged by the
o(L) allowance. Hence f is not rational. The descended functions U,V
have integral Taylor coefficients, are holomorphic on the image of
D_0 union (1-D_0), and at least one is nonrational. Consequently the
corresponding G(1/t) is holomorphic on the exterior of $K_{b_{\ast}}$.

We use the following capacity-one form of the integer-series obstruction.
If K is a filled Jordan compactum containing zero in its interior,
$\mathrm{cap}(K)=1$, and a Laurent series with integer coefficients is holomorphic
on the exterior of $K$, then it is either rational or has $\partial K$ as a
natural boundary. Indeed, suppose it extends through one boundary point.
Indent the boundary inside a sufficiently small continuation neighborhood,
keeping zero inside, to obtain a smaller filled Jordan compactum K'.
Its exterior lies in the enlarged holomorphy domain. Strict monotonicity
of exterior conformal radius gives cap(K')<cap(K)=1: for a proper
inclusion of these exterior domains, equality in the Schwarz lemma
would force the domains to coincide. The monic-polynomial/Hankel argument
of the original lower test now applies on K' and forces rationality.
This proves the assertion for every nonrational G among U,V.

For completeness, this last rationality step can be stated independently:
if an integer Laurent series is holomorphic outside a compactum of
capacity below one, a real or complex monic polynomial uniformly smaller
than one yields integral Hankel determinants tending to zero; their
eventual vanishing implies a rational recurrence. Reality of the auxiliary
polynomial is unnecessary, since changing to a monic basis preserves the
original, integral Hankel determinant.

Finally, a D-finite f has only finitely many possible finite singular
points, namely zeros of the leading coefficient of its differential
equation. Algebraic substitution, reflection, addition and division by
the removable factor 2p-1 preserve D-finiteness. Thus U and V would
continue through some boundary arcs. The preceding argument would make
both rational, contradicting nonrationality of f. This proves the theorem.

### Consequences and limits

The theorem applies to a putative affine endpoint rule with finite D,
and also to any asymptotically optimal rule with logarithmic or other
sublinear overhead. Thus a rational, algebraic, or D-finite ansatz for
its orientation generating function cannot attain the critical slope.
A finite-order differential equation cannot supply such an endpoint rule.

This is a necessary obstruction, not a proof of endpoint nonattainment.
Non-D-finite functions with natural boundaries exist, and the present
argument does not decide whether one can meet the integer packet capacities.
Likewise it does not determine the sign or magnitude of an optimal
logarithmic correction. Boundary continuity or differentiability alone
is weaker than analytic continuation and cannot be substituted for it.

## 2. Effective construction above the threshold

**Theorem (effectivity in principle).** Given a rational b in (0,1)
with cap(K_b)>1, there is a terminating procedure producing a finite
integer D and an algorithm for a fair extractor satisfying

$$T(L)\le (1+b)L+D.$$

One can alternatively supply, as input, a rational monic polynomial Q
with all zeros in $\mathrm{int}(K_b)$ and minimum modulus above one on $\partial K_b$.
The procedure is not a claim of a small or practical value of D.

### Effective steps

1. For rational b=h/k, the boundary and interior of K_b can be described
   by real polynomial equalities and inequalities after introducing
   auxiliary variables for moduli. Enumerate rational monic polynomials
   and certify root inclusion and a strict boundary lower bound by real
   algebraic decision procedures or convergent interval subdivision.
   Polynomial approximation in the existing upper test proves that this
   search succeeds when cap(K_b)>1.

2. Convert Q to a monic integer P by the rounding lemma in the existing
   note. Choose rational A>1 below the boundary minimum and rational B
   above max |t|^j for 0<=j<deg Q. An integer H with

   $$dB\sum_{h\ge H}A^{-h}<1/2$$

   is found by integer/rational arithmetic. If m clears the denominators,
   a sufficiently large n divisible by (dH)! m^{dH} gives integral top
   coefficients of Q^n. All subsequent coefficient corrections are rational
   operations. A^n/2>1 and the rounding bound certify the resulting P.

3. Set H(s)=s^d P(1/s), fix a dyadic N>=16, and generate the triangular
   digits e_m in {0,1} from the formal congruence in the source proof.
   On any certified compact set with |s|^d/|H(s)|<=eta<1, grouping the
   terms by m modulo d gives an explicit geometric remainder bound.
   Thus the analytic target and its derivatives are computable uniformly
   on such compact sets. Search for the damping exponent and a rational
   contour enlargement $\delta>0$ satisfying the strict target inequalities.
   At the endpoint where $G(0)=1$, certify a negative derivative and a
   derivative bound on a small interval; certify a strict margin on the
   remaining compact interval. A uniform strict bound $G<1$ at zero is
   neither available nor needed.

4. The contour kernel gives a computable bound

   ```math
   \|W_i\|_{\mathrm{Bernstein}}
      \le C' S_{\ast}^{-M}(1+\delta)^{-i}\quad(i\ge1),
   ```

   with $S_{\ast}>1$ and computably bounded $C'$. Choose M so this is below 1/8.
   Cauchy bounds provide effective convergence of W_0 and its derivatives.
   Its required strict derivative and interval inequalities can therefore
   be certified after increasing M. Then enumerate the elevation degree
   R>=M until all finitely many interior row-zero packets have reserve
   greater than eight, and the upper boundary has magnitude below 1/8.
   The source proof ensures this search terminates. The positive rows are
   covered uniformly by the preceding norm bound.

5. Use the integer-kernel rounding algorithm. Its choices can use
   certified rational approximations: the source proof permits numerical
   error below $1/100$ and leaves a positive capacity reserve. Choose the
   nearest allowed sign or even integer from such a rational approximation,
   fixing ties in that rational approximation. No equality test for an
   unknown computable real is required. Each finite packet requires only
   a finite computation. The integer formal coefficients are computed exactly.

At tail level $L=N+i$ the read length is $L+1+R+\lfloor bi\rfloor$, at most
$(1+b)L+R+1-bN$. The finitely many smaller $L$ are handled by separately
fair dyadic rules with $T(L)\le2L$. Thus an explicit valid output of the
procedure is

```math
D=\left\lceil\max\{R+1-bN,\ (1-b)(N-1),\ 0\}\right\rceil.
```

For example, fixing $N=16$ and requiring $R\ge16$ allows the simpler
choice $D=R+1$.

All choices are eventually certified strict inequalities. This establishes
computability of some finite allowance, but does not give its numerical
value at 1.380 or control its size as $b$ approaches $b_{\ast}$.

## 3. Audit scope

The pass rechecked the source's orientation gluing, integer-series parity
obstruction, monic-basis Hankel estimate, rational-to-integer polynomial
rounding, contour decomposition, and locally finite kernel rounding.
No contradiction was found in those arguments in this pass. This is an
internal mathematical audit, not independent peer review or formal
verification. The exact numerical certificates are separately rerun.

A single uniform deadline profile must still be respected when splicing
a finite startup rule to an affine tail. Existence of an unspecified
allowance D does not establish such compatibility.

## References

- [Affine manuscript](global-affine-constant.tex), the lower test,
  analytic construction, and infinite rounding arguments.
- [Grouped manuscript](grouped-extractor.tex), the elementary Hankel
  recurrence argument.
- [Pólya–Bertrandias rationality theorem, Theorem 4.2 in Habegger and
  Schmidt's capacity paper](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/lower-bounds-for-the-canonical-height-of-a-unicritical-polynomial-and-capacity/FC94393FE8A33A84D3E56BE198E4EAAA).
  The present one-variable integral-coefficient case is also proved directly
  by the existing monic-polynomial argument.
