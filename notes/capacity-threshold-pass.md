# Geometry and improved certificates for the affine capacity threshold

This note studies the compact sets in the unrestricted affine theorem of
[`global-affine-constant.tex`](global-affine-constant.tex). It supplies a
self-contained continuity and strict-monotonicity argument for their
logarithmic capacities, so the previously stated infimum is a unique
capacity-one crossing. The identification of that crossing with the
extractor coefficient uses the analytic theorem in that manuscript.

## 1. A radial description

For $b\ge0$, put $S(p)=|p|+|1-p|$ and

$$
K_b=\{0\}\cup\{1/[p(1-p)]:\min(|p|,|1-p|)S(p)^b\ge1\}.
$$

**Proposition.** Each $K_b$ is a compact set of the form

$$
K_b=\{r e^{i\theta}:0\le r\le R_b(\theta)\},
$$

where $R_b(\theta)>0$ is continuous jointly in $b$ and $\theta$. Its boundary
is a Jordan curve, and $R_b(\theta)$ increases strictly with $b$.

**Proof.** Work first in the $s=p(1-p)$ plane. Along a ray
$s=\rho e^{i\theta}$, take

$$
w=\sqrt{1-4s},\qquad p=(1-w)/2,\qquad q=(1+w)/2,
$$

with $\operatorname{Re}w\ge0$, so $x=|p|\le y=|q|$. Away from the branch
point and its real cut, direct differentiation gives

$$
A:=\frac{d\log x}{d\log\rho}
 =\frac12+\frac12\operatorname{Re}\frac1w\ge\frac12,
$$

and

$$
\frac{dS}{d\log\rho}
=\frac S2-\frac{y-x}{2}\operatorname{Re}\frac1w
\ge\frac{S-1}{2}\ge0.
$$

For the inequality, use $y-x\le|q-p|=|w|$ and
$0\le\operatorname{Re}(1/w)\le1/|w|$. On the positive real ray beyond
$s=1/4$, both moduli equal $\sqrt\rho$, and the same monotonicity follows
directly. Continuity handles the branch point. Therefore

$$
F_b(\rho,\theta):=x S^b
$$

is strictly increasing in $\rho$, with logarithmic derivative at least
$1/2$ wherever it is differentiable. It tends to zero as $\rho\downarrow0$
and to infinity as $\rho\to\infty$. There is exactly one radial solution
$\rho_b(\theta)$ of $F_b=1$. The reciprocal substitution $t=1/s$ gives
$R_b(\theta)=1/\rho_b(-\theta)$.

The function $F_b$ is continuous in all variables, strictly monotone in
$\rho$, and has uniformly separated endpoint values when $(b,\theta)$
ranges over a compact set. Thus its unique root is jointly continuous.
On the level $F_b=1$, one has $S>1$: if $S=1$, then $p\in[0,1]$ and
$x\le1/2$. Increasing $b$ consequently increases $F_b$ strictly at its
root, decreases $\rho_b$, and increases $R_b$. The polar parametrization
by the positive continuous radial function is a Jordan curve. This also
proves compactness and that zero is an interior point. $\square$

## 2. The capacity is continuous and strictly increasing

**Theorem.** The function $c(b)=\operatorname{cap}(K_b)$ is continuous and
strictly increasing on $[0,\infty)$. Moreover,

$$
c(0)\le\frac34<1,\qquad \lim_{b\to\infty}c(b)=\infty.
$$

Consequently there is a unique $b_*>0$ satisfying $c(b_*)=1$, and the
unrestricted capacity characterization can be written

$$
\boxed{C_{\mathrm{opt}}=1+b_*.}
$$

**Proof.** Joint radial continuity is uniform in angle on compact
parameter ranges. For $b'\to b$ and every $\varepsilon>0$, eventually

$$
(1-\varepsilon)K_b\subset K_{b'}\subset(1+\varepsilon)K_b.
$$

Monotonicity and homogeneity of logarithmic capacity give continuity.
If $b'>b$, the positive continuous ratio $R_{b'}(\theta)/R_b(\theta)$ has
minimum strictly greater than one. Hence $(1+\delta)K_b\subset K_{b'}$
for some $\delta>0$, giving $c(b')\ge(1+\delta)c(b)>c(b)$.

For $b=0$, write $x=|p|=1\le y=|q|$ on one boundary arc. The triangle
inequality gives $1\le y\le2$. Writing $t=1/(pq)$, direct algebra yields

$$
\operatorname{Re}t=(3-y^2)/2,\qquad |t|^2=1/y^2.
$$

Therefore

$$
|t-1/4|^2=1/y^2+y^2/4-11/16\le9/16,
$$

because the convex function $r\mapsto1/r+r/4$ has maximum $5/4$ on
$1\le r\le4$. The boundary and hence its filled interior lie in the
closed disk of center $1/4$ and radius $3/4$. Capacity of a disk equals
its radius, proving the first bound.

At the negative real endpoint, write $p=-x$, $q=1+x$. Its defining
condition is $x(1+2x)^b=1$. Its unique solution $x_b$ tends to zero as
$b\to\infty$: for each fixed $x>0$, the left side tends to infinity.
The radial description shows that $K_b$ contains the real interval
$[-1/(x_b(1+x_b)),0]$. The logarithmic capacity of a segment of length
$\ell$ is $\ell/4$, proving divergence. The intermediate value theorem
and strict monotonicity give the unique root. $\square$

The uses of capacity monotonicity and homogeneity are the same standard
properties used in the source manuscript; no continuity theorem for
arbitrary Hausdorff limits of compact sets is needed here.

### Quantitative local conditioning

At a boundary point, put $B=d\log S/d\log\rho$. The preceding calculation
gives $A\ge1/2$, $B\ge0$, and implicit differentiation gives

$$
\frac{\partial\log R_b(\theta)}{\partial b}
=\frac{\log S}{A+bB}>0.
$$

The branch point $s=1/4$ is never on the boundary because $F_b(1/4,0)=1/2$.
The formula extends continuously across the positive real ray by the
explicit equal-modulus formula there. On each compact $b$ interval it
therefore has a positive minimum $m$ and finite maximum $M$. For
$b_1<b_2$ in that interval,

$$
e^{m(b_2-b_1)}c(b_1)\le c(b_2)\le e^{M(b_2-b_1)}c(b_1).
$$

Thus the crossing has no flat parameter interval, and converting a
certified capacity error to a parameter error has quantitative local
control. This establishes local two-sided Lipschitz bounds for
$\log c(b)$, without asserting differentiability of capacity itself.

## 3. Certified numerical improvement

The accompanying new checker
[`capacity_threshold_pass.py`](../scripts/capacity_threshold_pass.py)
uses rational complex-conjugate root lists and the unchanged dyadic
interval implementation of `check_capacity_bracket.py`. The root inclusion
test compares exact powers of endpoint rationals, avoiding fixed-point
underflow at the larger slope denominators.

The new degree-64 certificates prove

$$
1.3773\le C_{\mathrm{opt}}\le1.3777.
$$

The lower contour has 37,440 certified subintervals (maximum depth 26).
The upper contour has 50,720 certified subintervals (maximum depth 27),
and all 64 roots of the upper polynomial lie strictly inside its compact
set. Every numerical statement in these checks uses integer arithmetic;
numerical optimization was used only to discover candidate roots.

The recorded exact output is in
[`capacity_threshold_pass_verification.json`](../scripts/capacity_threshold_pass_verification.json).
The new interval has width 0.0004, a factor of 12.5 smaller than the
previous width 0.005. It does not provide 10–15 certified decimal places.

The strict inequalities and continuity give a strict bracket for the
capacity-one root. The non-strict displayed bracket is sufficient for
the extraction theorem.

## 4. Conformal radius and the classical capacity theorems

Put

$$
\Omega_b=\{p(1-p):\min(|p|,|1-p|)(|p|+|1-p|)^b<1\}.
$$

The radial proof above shows that $\Omega_b$ is a bounded simply connected
Jordan domain containing zero. If $\psi:\mathbb D\to\Omega_b$ is normalized
by $\psi(0)=0$ and $\psi'(0)>0$, its conformal radius is
$r(\Omega_b,0)=\psi'(0)$. The map

$$
\zeta\longmapsto \frac{1}{\psi(1/\zeta)}
 =\frac{\zeta}{r(\Omega_b,0)}+O(1)
$$

maps the exterior disk onto the exterior of $K_b$. Thus

$$
\operatorname{cap}(K_b)=\frac{1}{r(\Omega_b,0)}.
$$

Equivalently, $b_*$ is the unique parameter for which the conformal radius
of $\Omega_b$ at zero equals one.

The lower rationality test belongs to the classical Pólya theorem on
integer Laurent series and logarithmic capacity. A convenient modern
statement is the one-variable rational-integer case of Theorem 4.2
(Pólya–Bertrandias) in
[Habegger and Schmidt, *Lower Bounds for the Canonical Height of a
Unicritical Polynomial and Capacity*](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/lower-bounds-for-the-canonical-height-of-a-unicritical-polynomial-and-capacity/FC94393FE8A33A84D3E56BE198E4EAAA).
The original determinant reference is G. Pólya, *Über gewisse notwendige
Determinantenkriterien für die Fortsetzbarkeit einer Potenzreihe*,
Math. Ann. **99** (1928), 687–706,
[doi:10.1007/BF01459120](https://doi.org/10.1007/BF01459120).
The affine manuscript retains its direct Hankel proof.

The upper polynomial construction is closely related to Fekete–Szegő.
For a conjugation-invariant compact set of capacity at least one,
that theorem places complete conjugate sets of algebraic integers in
every neighborhood of the set; its proof constructs a monic integer
polynomial whose unit lemniscate lies in a prescribed neighborhood.
See Theorem 6.1.2 and its proof in
[Rumely, *Capacity Theory on Algebraic Curves*, Section 6.1](https://people.math.harvard.edu/~demarco/Math295/Rumely_Chapter6_FeketeSzego.pdf).
Here the stricter requirement that all zeros lie inside $K_b$ and
$|P|>1$ on its boundary is used only when $\operatorname{cap}(K_b)>1$.
The capacity-one neighborhood theorem does not settle endpoint
attainment. The passage from such a polynomial to bounded, integral
extraction packets is the additional construction in the affine manuscript.

## 5. Questions not settled by this pass

- The arithmetic nature of $b_*$, or of $C_{\mathrm{opt}}$, remains open.
  A numerical approximation cannot establish rationality, irrationality,
  algebraicity or transcendence.
- The unique-root theorem does not settle whether the critical affine
  coefficient is attained by a rule with finite startup allowance.
- These contour certificates do not determine an effective startup
  constant for the analytic rounding construction.
- The geometric result controls the affine infimum; it does not resolve
  the uniform ceiling problem.
