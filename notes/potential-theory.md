# Why logarithmic capacity determines the deadline

A deadline limits how fast the signed probability of a decision can grow when the bias is continued to complex values. Determinism makes the coefficients integers. Classical potential theory connects those two facts through the size of the set where the resulting series may have singularities.

This guide follows the [affine manuscript](global-affine-constant.pdf), the [geometry and certificates](capacity-threshold-pass.md) and the [proofs for the critical slope and finite groups](affine-optimality-and-finite-groups.md). The [README](../README.md) states the model and compares the deadline conventions.

## From arbitrary stopping rules to integer series

Use signs $+1,-1$ for the two outputs. Write $p$ for the probability of zero, $q=1-p$, $L$ for the initial run length and $T(L)$ for the worst total number of tosses. A constant prefix cannot determine the output because it can have probability greater than $1/2$. For each fixed $L$ the relevant inputs form a compact set, covered by the open cylinders where a decision has been made. A finite subcover gives a finite horizon. Padding shorter paths to this horizon preserves their signs.

For a run beginning with zero, a continuation of length $r=T(L)-L-1$ therefore contributes to a signed polynomial of the form

$$
p^Lq\sum_{j=0}^{r} a_{L,j}p^j q^{r-j},\qquad
|a_{L,j}|\le\binom rj,\qquad a_{L,j}\equiv\binom rj\pmod 2 .
$$

There are $\binom rj$ words with $j$ zeros. Each contributes one sign, which proves both the inequality and the congruence. This step includes adaptive decision trees with no common block structure.

Let $S=|p|+|q|$. If $T(L)\le (1+b)L+D$, the continuation polynomial is bounded by $S^{bL+O(1)}$. Summing over $L$ thus gives a holomorphic function on $|p|S^b<1$. The other orientation gives the analogous series on $|q|S^b<1$. Fairness for every real bias glues the first series to the negative of the second on the connected overlap. Call the resulting function $f$.

Modulo two all signs become $+1$. At zero the series for $f$ reduces to $p$, the unsigned probability of starting with zero. At one it reduces to $1-p$. If $f=P/Q$ over the rationals with jointly primitive integer coefficients, these local identities would give $P\equiv pQ\equiv(1-p)Q$ as polynomials modulo two. Both $Q$ and $P$ would be even. Thus **parity forces nonrationality**.

## Why the capacity test is sharp below the threshold

The substitution $s=pq$ identifies the two orientations. Their symmetric and divided antisymmetric combinations

$$
U(s)=f(p)+f(q),\qquad V(s)=\frac{f(p)-f(q)}{2p-1}
$$

are holomorphic on $\Omega_b=\{pq:\min(|p|,|q|)S^b<1\}$. The apparent singularity at $p=q$ is removable. Both Taylor series at zero are integral because the inverse branch satisfies $p=s+p^2$ and $2p-1$ has constant term $-1$. At least one is nonrational, since the pair recovers $f$.

In the reciprocal coordinate $t=1/s$, either series $G(1/t)$ is holomorphic outside

$$
K_b=\{0\}\cup\{1/(pq):\min(|p|,|q|)S^b\ge1\}.
$$

[Pólya's determinant argument](https://doi.org/10.1007/BF01459120) gives the obstruction. The rational-integer case of [Habegger and Schmidt, Theorem 4.2](https://doi.org/10.1017/fms.2023.112) says that a convergent integer series at infinity extending holomorphically throughout the connected complement of a compact set of capacity less than one must be rational. Applied to both series this contradicts parity.

The affine manuscript gives the argument directly. When the capacity is below one, a monic polynomial $Q$ has norm strictly below one even on a nearby enclosing contour. In the Hankel determinant of Taylor coefficients one can change the monomial basis to monic polynomials built from powers of $Q$. This preserves the determinant and forces its magnitude to tend to zero. An integer determinant then vanishes eventually, yielding a linear recurrence and rationality. The lower bound is universal because the only information used about a rule was the sign count on each padded cylinder and global fairness.

## How the construction works above the threshold

For a filled Jordan set $K$, normalize the exterior conformal map to the exterior disk by $\Phi(t)=t/c+O(1)$ at infinity. Then $c=\operatorname{cap}(K)$. Equivalently this is the exponential scale of the smallest sup norm of monic polynomials,

$$
c=\lim_{n\to\infty}\left(\min_{\substack{Q\ {\rm monic}\\\deg Q=n}}\|Q\|_K\right)^{1/n}.
$$

This relation is part of the classical equivalence between the Chebyshev constant, transfinite diameter and logarithmic capacity developed by [Fekete](https://doi.org/10.1007/BF01504345) and [Szegő](https://doi.org/10.1007/BF01187465). The manuscript uses an explicit approximation on level curves. The polynomial part of $(c\Phi)^n$ is a monic normalization of a [Faber polynomial](https://doi.org/10.1007/BF01444293). On a fixed outer level curve its relative error is exponentially small, by integrating the negative Laurent part on an intermediate curve.

For $\operatorname{cap}(K_b)>1$, choose a slightly smaller compact set inside $K_b$ still of capacity greater than one. The level-curve estimate and winding number place all zeros of a monic polynomial inside $K_b$ with modulus greater than one on its boundary. A rational perturbation, a large power and controlled coefficient rounding give the same strict inequalities for a monic **integer** polynomial $P$.

The [Fekete–Szegő theorem](https://doi.org/10.1007/BF01187931) supplies the classical context. For a conjugation-invariant compact set of capacity at least one, every neighborhood contains infinitely many complete conjugate sets of algebraic integers. The proof in [Rumely, §6.1, Theorem 6.1.2](https://people.math.harvard.edu/~demarco/Math295/Rumely_Chapter6_FeketeSzego.pdf) constructs a monic integer polynomial with its entire unit lemniscate $\{|P|\le1\}$ in that neighborhood. The strict margin above one lets us fit a neighborhood inside $K_b$. At capacity one the neighborhood conclusion alone gives no such margin.

The remaining steps convert a polynomial into actual decisions. For $d=\deg P$ put $H(s)=s^dP(1/s)$. The inequality $|s|^d<|H(s)|$ on the closed image domain makes a triangular series with prescribed parity converge on a neighborhood. Cauchy integrals decompose the analytic target into real Bernstein coefficients for each run length. Rounding along exact polynomial identities preserves the sum while enforcing the binomial bounds and parities. Each resulting integer $a$ in a class of size $m$ can be implemented by giving $(m+a)/2$ words the positive sign. These steps are proved in the [affine manuscript, Sections 3–6](global-affine-constant.tex).

## What changes at capacity one

Let $\psi:\mathbb D\to\Omega_b$ be the normalized Riemann map fixing zero with positive derivative. Then $1/\psi(1/t)$ maps the exterior disk to the exterior of $K_b$, so

$$
\operatorname{cap}(K_b)=1/\psi'(0)=1/r(\Omega_b,0).
$$

The [radial argument](capacity-threshold-pass.md) proves strict increase and continuity in $b$, hence a unique root $b_*$ at capacity one. The [Bergman kernel formula](https://www.mas.ucy.ac.cy/nickp/lectncm.pdf#page=54) gives a convergent equation for it. With area-orthonormal polynomials $P_{j,b}$, the roots of $\pi\sum_{j=0}^n|P_{j,b}(0)|^2=1$ decrease weakly to $b_*$. These roots give upper approximations. The certified two-sided bracket comes from separate polynomial tests.

At $b_*$ the inverse map $u=\psi^{-1}$ has derivative one at zero. Hence $u(s)^n=s^n+O(s^{n+1})$. Successive bounded real corrections impose integral Taylor coefficients of the required parity. On contours at distance of order $1/i$ from the active boundary, Schwarz–Pick bounds the size of the analytic target by $O(i)$ for large row index $i$. Each extra toss gives a fixed geometric gain in the coefficient estimates. Logarithmically many additional tosses absorb the polynomial loss and leave room for integer rounding.

[Section 3 of the critical-slope note](affine-optimality-and-finite-groups.md#3-a-single-rule-attaining-the-optimal-limiting-ratio) carries out the contour deformation and proves computability. It gives one rule attaining the minimum limsup for a fair bit. The [capacity manuscript](../logarithmic_capacity_fair_extraction.pdf) uses alternating Bernoulli factors and simultaneous coefficient bounds to turn that overhead into a logarithmic saving. Its converse combines estimates for cancellation between lengths with a weighted form of the Hankel determinant method at capacity one. The [regularity obstruction](critical-affine-regularity.md) explains why a critical rule cannot have a D-finite orientation series.

### Starting the infinite rule at a prescribed length

The [splicing note](critical-splicing.md#how-the-splice-works) uses the same normalized conformal map to start the infinite rule at $L=N$. Its zero-initial signed mass has the form $p^NqG(p)=F(pq)$. Complementing the input and reversing the output gives $-q^NpG(q)=-F(pq)$ on the other orientation. This accounts for the unequal initial probabilities and lets the finite startup and infinite tail balance independently.

The proof uses normalized squares of binomial probabilities in the Cauchy integrals. It bounds the first rows separately and controls the rest by a summable sequence of estimates. At $N=4$ this gives the critical slope with allowance $7/2$. At $N=32$ a different choice of initial coefficients permits a uniform ceiling with any coefficient above $27/19$.

## Why separate group balance costs more

For a finite set $A$ of run lengths, the signed mass $J_A(p)$ of the zero-initial orientation is a polynomial. Parity makes $J_A(p)J_A(q)$ a nonzero integer polynomial in $s$. Separate fairness on $A$ lets us estimate each factor using whichever orientation is smaller. On every compact subset of $\Omega_b$ this forces the product uniformly to zero as $\min A\to\infty$ under an affine deadline of slope $1+b$.

A nonzero integer polynomial has sup norm at least one on a filled Jordan compact set of capacity at least one, by its leading coefficient and the exterior map. The relevant set is now **inside the original $s$-domain**. This explains the two different tests.

| Fairness requirement | Geometric quantity | Consequence |
| --- | --- | --- |
| Global | $\operatorname{cap}(K_b)=1/r(\Omega_b,0)$ | Its crossing of one gives the exact unrestricted affine infimum. |
| Separately on finite groups with unbounded minima | $\operatorname{cap}(\overline{\Omega_b})$ | Its crossing of one gives a lower bound for this restricted class. |

[Pólya's area inequality](https://kjpearce100.github.io/mathwebsite/papers/bps.pdf) gives $\operatorname{cap}(\overline{\Omega_b})^2\ge |\Omega_b|/\pi$. The [sector calculation](../scripts/check_finite_group_gap.py) certifies $|\Omega_{4/9}|>\pi$ using only integers. [Section 2 of the finite-group proof](affine-optimality-and-finite-groups.md#2-a-uniform-gap-for-every-separately-balanced-finite-grouping) then gives a uniform strict gap above $13/9$. This use of area is distinct from Pólya's rationality criterion.

## Selected references

* J. von Neumann, [Various techniques used in connection with random digits](https://mcnp.lanl.gov/pdf_files/InBook_Computing_1961_Neumann_JohnVonNeumannCollectedWorks_VariousTechniquesUsedinConnectionwithRandomDigits.pdf), in *Monte Carlo Method*, National Bureau of Standards Applied Mathematics Series **12** (1951), 36–38. The classical pair rule extracts a fair bit but can run forever on a nonconstant sequence of equal pairs.
* F. Carlson, [Über Potenzreihen mit ganzzahligen Koeffizienten](https://doi.org/10.1007/BF01378331), *Math. Z.* **9** (1921), 1–13. The unit-circle antecedent of the capacity criterion.
* G. Pólya, [Über gewisse notwendige Determinantenkriterien für die Fortsetzbarkeit einer Potenzreihe](https://doi.org/10.1007/BF01459120), *Math. Ann.* **99** (1928), 687–706.
* P. Habegger and H. Schmidt, [Lower Bounds for the Canonical Height of a Unicritical Polynomial and Capacity](https://doi.org/10.1017/fms.2023.112), *Forum Math. Sigma* **12** (2024), e45, Theorem 4.2 (Pólya–Bertrandias).
* M. Fekete, [Über die Verteilung der Wurzeln bei gewissen algebraischen Gleichungen mit ganzzahligen Koeffizienten](https://doi.org/10.1007/BF01504345), *Math. Z.* **17** (1923), 228–249. G. Szegő, [Bemerkungen zu einer Arbeit von Herrn M. Fekete](https://doi.org/10.1007/BF01187465), *Math. Z.* **21** (1924), 203–208.
* G. Faber, [Über polynomische Entwickelungen](https://doi.org/10.1007/BF01444293), *Math. Ann.* **57** (1903), 389–408. See also E. B. Saff and N. Stylianopoulos, [On the zeros of asymptotically extremal polynomial sequences in the plane](https://mas.ucy.ac.cy/nikos/JAT2014-ip.pdf), for the exterior-map normalization.
* M. Fekete and G. Szegő, [On algebraic equations with integral coefficients whose roots belong to a given point set](https://doi.org/10.1007/BF01187931), *Math. Z.* **63** (1955), 158–172. See also R. Rumely, [Capacity Theory on Algebraic Curves](https://people.math.harvard.edu/~demarco/Math295/Rumely_Chapter6_FeketeSzego.pdf), Lecture Notes in Mathematics **1378** (1989), §6.1.
* N. Papamichael, [Lectures on Numerical Conformal Mapping](https://www.mas.ucy.ac.cy/nickp/lectncm.pdf#page=54) (2008), §§2.3–2.4, especially equation (2.4.7).
* R. W. Barnard, K. Pearce and A. Yu. Solynin, [An isoperimetric inequality for logarithmic capacity](https://kjpearce100.github.io/mathwebsite/papers/bps.pdf), introduction, for the area inequality.
