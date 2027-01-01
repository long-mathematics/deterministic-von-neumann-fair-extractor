# Functional transcendence and rational tests for the deadline radius

Write $R(b)=r(\Omega_b,0)$, $C=1+b$, with the [usual domain](capacity-threshold-pass.md)
in $s=p(1-p)$. The deadline equation is $R(b_*)=1$.
The results here concern the radius itself. They leave irrationality of this particular root open.

## Theorems

1. For $b>0$ the function $R$ is real analytic. As $b\to\infty$,
   $$
   bR(b)=\frac8{\pi^2}\left(\log b-\log\log b+
   O(1+\log\log\log b)\right).
   $$
2. Neither $R$ nor its reciprocal satisfies any nonzero homogeneous linear
   differential equation with coefficients meromorphic in $b^{-1/m}$ at
   infinity for any positive integer $m$. In particular $R$ is transcendental
   over the field of these convergent Puiseux germs. This field already
   contains $C$, $2^{1/C}$, the normalized [corner angle](boundary-arithmetic.md)
   and each boundary sum $T_d$ there with fixed $0\le d<1$.
3. Fix a compact interval in $b>0$, a degree bound $D$, and $A>0$.
   Among reduced rationals of denominator at most $Q$ in the interval,
   only $O_{D,A,I,\epsilon}(Q^\epsilon)$ have radius algebraic of degree
   at most $D$ and primitive minimal polynomial of height at most $Q^A$,
   for every $\epsilon>0$.

The third assertion applies [Pila's bounded-degree counting theorem](https://arxiv.org/pdf/2010.14046#page=25)
to the restricted analytic graph. A polynomial relation on an arc would
continue to infinity, contradicting assertion 2. Thus the graph contains
no positive-dimensional semialgebraic subset, by semialgebraic dimension.
Clearing or normalizing the leading coefficient converts the height bound
to a polynomial bound in $Q$ (multiply by a power of the variable to
reach degree $D$). Apply the counting theorem with a correspondingly
smaller exponent. This controls a sparse exceptional set. It cannot
exclude one point at a prescribed height-independent ordinate.

## Analytic dependence with a quantitative bound

Let $h(\theta)=\log\rho_b(\theta)$ be the log boundary radius.
Use the normalized area element $dt\,d\theta/(2\pi)$ on the half-cylinder
$t<0$ with $s=\exp(t+h(\theta)+i\theta)$. Then
$$
\log R=\operatorname{mean}h-E,\qquad
E=\min_{u(0,\cdot)=h}\int [u_t^2+(u_\theta-h' u_t)^2].
$$
Indeed the minimizer is the harmonic extension of $\log|s|$.
Its cross energy with $\log|s|$ is $\operatorname{mean}h-\log R$
by integrating the radial derivative. This equals its own energy by
Green's identity since the difference is the zero-boundary Green function
and the extension is harmonic even at zero. One can excise a small disk:
the omitted flux term is $O(\epsilon|\log\epsilon|)$.
Equivalently minimize over $e^t h$ plus the gradient-norm completion of
smooth periodic zero-trace tests supported away from $-\infty$.
The puncture does not affect that space, by logarithmic cutoffs of
vanishing energy followed by ordinary zero-trace density.

The [radial formula](deadline-spectrum.md) on the upper half reads
$$
W=\sqrt{1-4s},\quad x=|1-W|/2,\quad y=|1+W|/2,
\quad S=x+y,\quad k=1-b(y-x)/S,
$$
$$
F=\log x+b\log S=0,\quad F_h=(C+k\Re(1/W))/2,
\qquad h'=k\Im(1/W)/(2F_h).
$$
Here $F_h\ge1/2$ for real $b>0$ by radial monotonicity.
The square root with nonnegative real part is taken one-sided at the tip.
The boundary avoids $W=0$ and $xy=0$. Complexify in $h,b$ using
the two analytic continuations from $s=e^{h\pm i\theta}$ for the
conjugate pair, taking products and square roots for moduli. The implicit
function theorem uniformly on the closed half-arc gives analytic
dependence into the Lipschitz norm, using reflection on the other half.
The displayed quadratic form is uniformly coercive locally. Its
zero-trace operator has analytic inverse by Neumann series, so evaluation
of the bilinear energy on the continued solution proves assertion 1's
analyticity.

Here are generous explicit bounds for $1/3\le b\le2/5$.
On the boundary $1.6<S<3$ by $S\ge2^{1/C}$ and $y\le x+1$,
$x>0.6$, $0.36<|s|<2$, $|W|^2=S^2+(y-x)^2-1>1$, and $|h'|\le1$.
On the complex $h$-disk of radius $10^{-4}$ the variation of $4s$ is
below $0.001$, hence each square root $W$ varies by less than $0.001$
by integrating its derivative along the segment in its argument.
Each factor $1\pm W$ initially has modulus above 1.2, so the relative
variations of $x,y$ are below 0.003 by the same square-root bound
on their normalized products. Thus $|\log S|<2$, $|k|<2$ and
$|F_h|$, $|k\Im(1/W)|$ are below 5 there, also for complex $b$
within $10^{-4}$ of the real base point. Real and imaginary parts in
these formulas denote the continued half-sum and scaled difference.

Cauchy's bound gives partial derivatives of the last two expressions
below $10^6$ on the half-sized bidisk. On the $h$-circle of radius
$10^{-10}$ and for $|\Delta b|\le10^{-13}$ the linear term
$F_h(h_0,b_0)\Delta h$ dominates the remainder
$2|\Delta b|+10^6|\Delta h|^2$ by Taylor expansion first at fixed
$b_0$. Rouché gives the unique continued root, and the quotient
for $h'$ gives $|\Delta h'|<0.002$.
The real energy matrix has determinant one and trace at most 3.
Its complex perturbation has operator norm below 0.01 by the displayed
form, so the inverse on zero-trace gradients has norm below 4.
The lift $e^t h$ has gradient norm below 4 and the matrix norm is below 4.
The solution thus has gradient norm below $4+4\cdot4\cdot4=68$.
Consequently $|\log R|<10^5$ on the parameter disk by analytic continuation
of the energy identity. Cauchy's estimate gives
$$
|(\log R)''|<10^{32}.
$$

## The parabolic limit and the second term

Let $w e^w=b$, $a=w/b=e^{-w}$, and put $D_b=a^{-1}\Omega_b$
(in this section only). Write $P(z)=|z|-\Re z$. Uniformly for
$0<|z|\le w^3$, the defining inequality in the scaled plane is
$$
\log x+b\log S=w(P(z)-1)+\log|z|+o(1)<0.
$$
Indeed the small inverse branch is $p=az+O(a^2|z|^2)$,
$\log x=-w+\log|z|+O(a|z|)$ and
$\log S=aP(z)+O(a^2|z|^2)$. The errors are uniform even near zero
after factoring $az$.

The parabola domain $P(z)<1$ has disk map
$g(z)=\tanh^2(\pi\sqrt z/(2\sqrt2))$ onto the disk, since squaring
maps the strip $|\Im\sqrt z|<1/\sqrt2$ onto this domain and the
strip map before squaring is odd and univalent. Its radius is
$K=8/\pi^2$. Scaling the threshold scales the radius.
For large $w$ the scaled domain omits $-1$, so its radius is at most
4 by Koebe. Its normalized disk parametrization on $|\zeta|<1-1/w$
therefore lies in $|z|\le4w^2$ by distortion. There $P<1+3/w$
by the displayed inequality when $|z|\ge1/4$, and trivially otherwise.
Thus $(1-1/w)r(D_b,0)\le K(1+3/w)$.

Conversely $g^{-1}(\zeta)=K\operatorname{artanh}^2\sqrt\zeta$ has
modulus $O(\log^2 w)$ on that same subdisk by the logarithm formula.
Multiply this inverse by $1-4\log\log w/w$. The image lies in $D_b$
for large $w$, since $\log|z|\le 2\log\log w+O(1)$ there.
This proves $bR=K(w+O(1+\log\log w))$. Substitution of
$w=\log b-\log\log b+o(1)$ gives the claimed expansion.
The truncations avoid assuming uniform convergence on the full unbounded parabola.

## Excluding linear differential equations

Set $t=\log b$, $D=d/dt$ and $Y=bR/K$ or its reciprocal.
A putative equation transforms after multiplication by a power of
$e^{t/m}$ to
$$
P(D)Y=\sum_j a_j(t)D^jY,
$$
where $P$ is a nonzero constant-coefficient polynomial and each $a_j$
and all its fixed-order derivatives are $O(e^{-t/m})$. This follows
by taking the first nonzero Laurent coefficient after changing variables.
Convolve on the tail with any smooth compactly supported kernel of integral
one. Integrating by parts moves all derivatives on the right to the
coefficients and kernel. Thus the smoothed function solves the constant
coefficient equation with forcing $O((1+t)e^{-t/m})$, without assuming
any derivative estimates on the asymptotic remainder.

It follows that the smoothed function is a finite exponential polynomial
up to an exponentially small error. Indeed, factor $P$ into first-order
operators and integrate the forcing against each exponential from infinity
or from a fixed initial point, choosing a decay rate strictly between
0 and $1/m$ avoiding the negatives of the real parts of all roots.
The remaining homogeneous solutions are exponential polynomials.
A nonzero finite sum of distinct pure oscillations cannot tend to zero,
by its positive limiting mean square. Applying this observation first
to maximal real part and then maximal polynomial degree excludes all
growing exponentials. For $Y=bR/K$, smoothing preserves
$t-\log t+o(\log t)$. After subtracting $t$, sublinear growth excludes
every positive degree at real part zero, leaving a bounded remainder,
a contradiction. For the reciprocal the smoothed function is asymptotic
to $1/t$, incompatible with exponential decay after all nondecaying
terms are excluded.

Algebraic functions over the germ field satisfy linear equations by
finite-dimensionality under differentiation. The corner angle is analytic
in $b^{-1/2}$ near infinity by its arctangent formula. For $d<1$ apply
the implicit function theorem at $T=1$ to
$\log T+b^{-1}\log((T-d)/2)=0$. This argument deliberately excludes
$d=1$, whose logarithm is singular there.

## A finite separation theorem at the critical level

For every reduced $p/q>1$ with $q<44336781070541471163475$,
$$
|\log R(p/q-1)|>10^{-46}.
$$
The new enclosure for $C_{\rm opt}$ is
$$
1.3775246297516415785858472570018700196221204852
<C_{\rm opt}<
1.3775246297516415785858472570018700196221204917.
$$

Run [radius.py](../scripts/verified_constants/radius.py) with python-flint
0.9.0 and assertions enabled. The [output](../scripts/verified_constants/radius.txt)
reports the endpoint index, panel count and a residual bound in units of
$10^{-48}$. The two original [harmonic witnesses](verified-constants.md)
are reused only at their respective parameters. The new checker uses
Arb balls, 840 bits, and 420 Chebyshev samples on each accepted panel.
It follows the [whole-boundary argument](verified-constants.md#checking-the-whole-boundary):
on a Bernstein ellipse of parameter two the bound $M$ on the analytic
continuation gives interpolation error at most $8M2^{-420}$, and the
interpolant is bounded by $(3+\log420)$ times the largest sampled
absolute residual. The two real end pieces are checked directly.
For clarity, in the code $u$ is the shift from the tip and $w2$ the
squared imaginary part. Where the square root may branch, the condition
$-\Re u>\sqrt{|w2|}$ keeps both fractional-power arguments in the
right half-plane and their symmetric average is analytic. Elsewhere
the nonvanishing tests on $w2$ and $u^2+w2$ permit analytic branches
on the rectangle, continued from the real panel.

One extra interval test near $v=0$ avoids cancellation. For $|v|<0.01$,
$$
h(v)/v=A\left(1+b\int_0^1(1+tv)^{-b-1}\,dt\right),
\qquad A=2^{1/C},
$$
where here $h(v)=S-2S^{-b}$ as in the witness notation.
The deviation from $A(1+b)$ divided by $A$ is below
$0.4\cdot1.4\cdot0.01/0.99^{2.4}<0.02$.
The factored test uses this box in $u/v$ and $w2/v^2$ only when the
rectangle excludes zero. A separate run without this test used 1211
panels per endpoint and also gave errors below $2.8\cdot10^{-45}$.

Let $L,U$ be the old slope endpoints, and let $A_0,B_0$ be the exact
rational witness values at the origin. The affine interpolant through
these two values differs from $\log R(C-1)$ on $[L,U]$ by at most
$$
e=2800\cdot10^{-48}+10^{32}(U-L)^2/8
$$
by the maximum principle and the second derivative bound above.
Solving the two affine equations at levels $\pm e$ gives an interval
$[x,y]$ rounded outward in the displayed enclosure. The checker uses
the unrounded rationals throughout. It finds the unimodular neighbors
$$
\frac{59836435985985682859609}{43437652361086124195068}
<x<y<
\frac{1238571942591548147248}{899128709455346968407}
$$
inside $[L,U]$. Their mediant lies in $[x,y]$ and is the first
denominator not excluded. Every fraction strictly between the neighbors
has denominator at least the sum of theirs by the determinant-one
identity. At either neighbor the interpolant's distance from the error
band exceeds $10^{-46}$ by exact arithmetic. Strict monotonicity then
proves the stated separation even outside the interpolation interval.

## Scope and failure tests

* The first admissible fraction is a rational **inside the enclosure**.
  Thus even this sharper calculation cannot establish irrationality.
* Algebraic independence for fixed finite lists of periods or logarithms
  needs a representation of the value. The finite Bergman matrices in
  [the approximation argument](affine-optimality-and-finite-groups.md)
  have period entries at rational parameters by semialgebraicity, but
  convergence of their kernel values gives no specialization theorem
  for the limit. The differential equation obstruction also rules out
  a single linear Picard–Fuchs equation in this parameter. It does not
  rule out arbitrary quotients of periods or individual period values.
* Functional transcendence alone cannot settle a prescribed rational
  specialization. For any rational test parameter $b_1>0$, adding
  $(1-R(b_1))e^{b_1-b}$ to the radius preserves its displayed asymptotic
  and the differential equation obstruction while giving value one
  at $b_1$. This comparison is a function, not a new deadline domain.
