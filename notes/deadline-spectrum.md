# A corner spectrum and a Fredholm equation for the affine deadline

These are deductions for the polar, circle-normalized single layer. They depend on the choice of reference energy. The underlying capacity is geometric, whereas a change in how the boundary is compared with a circle can change this spectrum.

The [companion note](deadline-mode.md) isolates a simple eigenvalue and computes its share of the capacity correction. Both notes are research drafts.

## 1. Setting and statement

Let $C=1+b$, with $0\le b\le1$. Write $z_\theta=\exp(h(\theta)+i\theta)$ on the boundary of the [affine deadline domain](https://github.com/long-mathematics/deterministic-von-neumann-fair-extractor/blob/1a37f266e3d2272502b0769c2da10c5fd6b0e30f/notes/capacity-threshold-pass.md). At each angle solve

$$
 W=\sqrt{1-4z_\theta},\quad x=|1-W|/2,\quad y=|1+W|/2,\quad
 \log x+b\log(x+y)=0,\quad \Re W\ge0.
$$

The boundary is reflected across the real axis. On the upper arc h is real analytic up to both endpoints, with an even extension at $\pi$. Indeed the radial derivative of the equation with respect to h is $(C+k\Re(1/W))/2>0$, where $k=1-b(y-x)/(y+x)$. The square root has analytic one-sided branches near the positive tip. At that tip $x=y=2^{1/C}/2$ and

$$
 M=h'(0+)=\|h'\|_\infty=\frac{1}{C\sqrt{2^{2/C}-1}},\qquad
 \beta=\arctan M,\qquad \delta=2\beta/\pi,\qquad \alpha=1/(1+\delta).
$$

For the maximum, use $h'=k\Im(1/W)/(C+k\Re(1/W))$ and
$|W|^2=(x+y)^2+(y-x)^2-1\ge2^{2/C}-1$.
The interior angle is $\pi+2\beta$.

Use $d\sigma=d\theta/(2\pi)$, and write P for subtraction of the mean. On zero-mean charges let S have Fourier multipliers $1/(2|n|)$, the energy of the unit circle. Define

$$
 B(\theta,\varphi)=\tfrac12\log\left(1+
 \frac{\sinh^2((h(\theta)-h(\varphi))/2)}{\sin^2((\theta-\varphi)/2)}\right),
 \quad A=S-PBP,\quad T=S^{-1}A .
$$

The raw B is bounded and Hilbert–Schmidt on angular $L^2$. T acts on the completion in the **S energy norm**. On mean-zero $L^2$ its equivalent realization is $S^{-1/2}AS^{-1/2}$. It has a nontrivial continuous spectrum.

Put $f_0=B1-h/2,\ f=Pf_0,\ F_0=\int(h/2-f_0)d\sigma,\ g=S^{-1}f$. Retain the name g under unitary coordinate changes. The energy comparison and scalar identity are

$$
 c^{-1}I\le T\le cI,\quad c=\sqrt{1+M^2},\qquad
 L(b)=\log r(\Omega_b,0)=F_0-\langle g,T^{-1}g\rangle_S .
$$

For a proof, the distance log splits into the circle log, the two half radii in log coordinates and B. Thus A is the actual logarithmic energy on zero-mass charges. Flattening the full cylinder by $z=\exp(h(\theta)+ct+i\theta)$ gives a Dirichlet form with diagonal entries $(1+h'^2)/c,c$, off-diagonal $-h'$ and determinant one. Both this matrix and its inverse have diagonals at most c. The flat potential is even in t, so the cross term integrates to zero on it. Testing the dual energy with this potential gives the lower bound, and pairing its gradient against a general test gradient by matrix Cauchy–Schwarz gives the upper bound. Harmonic measure at 0 minus uniform angular measure solves $Aw=f$, by evaluating potentials of zero-mass charges at 0. Applying the same evaluation to the uniform charge gives $L=F_0-\langle f,w\rangle$. For the trace argument, the usual finite-energy trace space on this bi-Lipschitz radial graph is $H^{1/2}$, as follows by flattening and the Fourier extension on either half-cylinder. Evaluation of a harmonic extension at zero is continuous there. Indeed a bounded extension operator and Dirichlet minimization control the energy, the trace Poincaré inequality controls the interior $L^2$ norm, and the mean value property gives point evaluation. Thus w belongs to the completed charge space. More explicitly, the potential of a smooth zero-mass charge v has trace $Av-\langle B1+h/2,v\rangle$ and value $-\langle h,v\rangle$ at zero. Applying harmonic measure gives $Aw=f$. The trace of the uniform potential is $-B1-h/2-\overline h/2$ and its value is $-\overline h$. The harmonic extension of h takes value L by the [radius identity](verified-constants.md). This proves the scalar identity by subtraction.

The unique critical slope $C_{*}$ has $L(C_{*}-1)=0$.

**Result.** The essential spectra in reflection-even and reflection-odd sectors are respectively

$$
 [1,1+\sinh^2(\delta s_{*})/\cosh^2s_{*}],\qquad [1-\delta^2,1],
 \quad \delta\coth(\delta s_{*})=\tanh s_{*} .
$$

The absolutely continuous multiplicities in the interiors are two and one almost everywhere. Only the even sector enters L. At the deadline, [an interval calculation](deadline-mode.md) forces a contribution from discrete even spectrum below 0.999241. There is no claim that all discrete eigenvalues have been located, or that singular continuous spectrum is absent.

## 2. The logarithmic coordinate

Put $\theta(X)=2\arctan e^X$. Transfer charges on $0<\theta<\pi$ to densities $v(X)dX=u(\theta)d\sigma$, with $+v$ or $-v$ on the reflected side. In the even case $\int v=0$. Using the half-angle sine addition formulas, the circle norm becomes $2\langle v,K_j*v\rangle_{L^2(\mathbb R)}$, where, modulo terms killed by the mass constraint,

$$
 K_e(t)=-\log(2|\sinh t|),\quad K_o(t)=-\log|\tanh(t/2)| .
$$

Indeed the same-side and reflected half-chords have numerators $|\sinh(t/2)|,\cosh(t/2)$ with common denominator $\sqrt{\cosh X\cosh Y}$, $t=X-Y$. Use $\widehat v(k)=\int e^{-ikX}v(X)dX$. Then

$$
 \widehat K_e(k)=\frac{\pi}{k}\coth(\pi k/2),\qquad
 \widehat K_o(k)=\frac{\pi}{k}\tanh(\pi k/2).
$$

Expand the first kernel as $-|t|+\sum_{n\ge1}e^{-2n|t|}/n$, the second as $2\sum_{n\ {\rm odd}>0}e^{-n|t|}/n$, and sum by the partial fractions of coth. The first multiplier is used on the zero-mass form, which removes the ambiguity at zero.

Write $v=D_j w/\sqrt2$ using the smooth multipliers

$$
 d_e(k)=ik\sqrt{\tanh(\pi k/2)/(\pi k)},\qquad
 d_o(k)=\sqrt{k\coth(\pi k/2)/\pi}.
$$

The phase of $d_e$ preserves smoothness at zero and real charges. Since $|d_j|^2\widehat K_j=1$, w has the usual $L^2(\mathbb R)$ norm. This identification is onto by completion. For example, start with smooth compact frequency data away from zero. The resulting Schwartz v is approximable in the indicated energy by compactly supported smooth charges. In the even case cut off its Schwartz primitive first, then differentiate. The multiplier bounds at zero and infinity give convergence. Conversely smooth angular charges have exponentially decreasing transformed tails and the same cutoff argument applies.

Write $B_j(X,Y)=B(\theta(X),\theta(Y))\pm B(\theta(X),-\theta(Y))$, plus for even. In these coordinates $T_j=I-D_j^* B_j D_j$ as a form, and $g=\sqrt2 D_e^*(f_0\circ\theta)$ distributionally. In particular constants are harmless.

## 3. Isolating the one corner

Write $a_0=\frac12\log(1+M^2)$. The same-side kernel tends to $a_0$ at the left end and the cross kernel to $a_0+b_0(X-Y)$, where

$$
 b_0(t)=\tfrac12\log(1-\sin^2\beta\,\operatorname{sech}^2(t/2)).
$$

The cross ratio of angular difference to sum tends to $\tanh(t/2)$. The other end is smooth and both limiting kernels there vanish. Let $\chi$ be smooth, one for $X<-1$ and zero for $X>1$. Subtract $\chi(X)b_0(X-Y)\chi(Y)$ from $B_e$, and add it to $B_o$, calling the results $R_e,R_o$.

Here are details of the needed regularity. The mixed derivative $\partial_X\partial_Y R_e$ and $R_o$ itself are Schwartz on the plane. For $Y\le X\ll0$, take $r=2e^X,\ t=e^{Y-X}$. The two angles are $2\arctan(r/2),2\arctan(rt/2)$. In the same-side divided difference the factor $r(1-t)$ cancels, and on the cross side the denominator after removing r is nonzero even at $t=0,1$. Analyticity on this closed range gives, after subtraction, a constant plus $rF(r,t)$ with all derivatives of F bounded. The odd remainder vanishes at $t=0$, and in the even case a Y derivative supplies $t\partial_t$. Thus the required quantities and all their derivatives are $O(rt)=O(e^Y)$. Exchange X and Y for the opposite ordering. At the right end use $\pi-\theta$ and zero slope. In a single tail with the other variable bounded, the kernels extend smoothly in the vanishing exponential coordinate. The odd difference vanishes at its endpoint, and the even derivative gains that exponential. In opposite tails both factors are gained. The cutoff transitions preserve these estimates. At ordinary diagonals use the removable divided differences.

Consequently $D_j^*R_jD_j$ has a Schwartz kernel. For even parity take the mixed derivative first, since $d_e/(ik)$ is smooth. All remaining Fourier factors and their derivatives grow at most polynomially. Schwartz kernels are trace class, for example by expanding in Hermite functions and applying oscillator powers to obtain absolutely summable matrix entries.

One may commute the D factors past $\chi$ in the model up to trace class. In frequency space the commutator times the convolution has kernel proportional to

$$
 \frac{d_j(k)-d_j(l)}{k-l}\,\widehat{\chi'}(k-l)\widehat b_0(l).
$$

It is Schwartz, also after an extra multiplier on the right. The commutator alone is bounded by the bounded derivative of d and the integrable transform of $\chi'$. Expanding both commutations therefore gives trace-class errors. Replacing the cutoff by $P_-$, multiplication by the indicator of $X<0$, also costs trace class. Each difference is a compactly supported bounded multiplier next to a Schwartz convolution. Insert a smooth compact cutoff equal to one on that support to see this.

The transform needed here is

$$
 \widehat b_0(k)=-\frac{\pi(\cosh(2\beta k)-1)}{k\sinh(\pi k)} .
$$

Indeed $b_0$ is the average of the two imaginary shifts by $\pm2i\beta$ of $\log\cosh(t/2)$, less the unshifted function. Differentiate twice before shifting contours. The transform of $\frac14\operatorname{sech}^2(t/2)$ is $\Gamma(1+ik)\Gamma(1-ik)=\pi k/\sinh(\pi k)$ by substituting $e^t$. No pole is crossed.

## 4. Bands and spectral multiplicity

Let $s=\pi k/2,\ A_+=1+\delta,\ A_-=1-\delta$. With $m(D_X)$ denoting a Fourier multiplier, the conclusion is

$$
 T_j=W_j+Q_j,\quad W_j=I+P_-(m_j(D_X)-I)P_-,\qquad Q_j\text{ trace class},
$$

$$
 m_e=1+\frac{\sinh^2(\delta s)}{\cosh^2 s}
 =\frac{\cosh(A_+s)\cosh(A_-s)}{\cosh^2s},\qquad
 m_o=1-\frac{\sinh^2(\delta s)}{\sinh^2s}
 =\frac{\sinh(A_+s)\sinh(A_-s)}{\sinh^2s}.
$$

These are the **ratios** of the single-layer symbols in [Kang, Lim and Yu, equations (3.17)–(3.18)](https://arxiv.org/pdf/1501.02952v1#page=8) at angles $\pi/2+\beta$ and $\pi/2$. Their setting has two intersecting circles. Here the calculation retains only one corner, and concerns a relative single layer, distinct from the Neumann–Poincaré operator.

The compressed multiplier lies between the extrema of its symbol by the quadratic form. Each symbol value belongs to the essential spectrum by taking increasingly broad normalized wave packets at that frequency, supported farther and farther to the left. This also follows from the multiplicity calculation below. The odd quotient $\sinh(\delta s)/\sinh s$ decreases for $s>0$ since $s\coth s$ increases. For even parity, $\delta\coth(\delta s)-\tanh s$ strictly decreases through zero. This gives the stated bands.

To see the spectral type, split the full-line convolution at 0. Each off-diagonal block is trace class. Its kernel is a Schwartz function of $X-Y$ on opposite half-lines, where $|X-Y|=|X|+|Y|$. Extend to slightly enlarged half-lines by smooth cutoffs and then project to recover the block from a Schwartz kernel. Reflection identifies the two compressions. [Kato's trace-class theorem, Theorem 1](https://doi.org/10.3792/pja/1195525063) therefore identifies the absolutely continuous part of two copies of the compression with that of the full multiplier. Change variables on each monotone frequency interval. Almost every interior value has four preimages in the even case and two in the odd case. The halves have equal multiplicity, so each contributes two or one, respectively. The right identity in W has no absolutely continuous part. Apply the same theorem to Q. This argument does not put g in any particular continuous subspace.

## 5. A special-function evaluation of the model

Set $r=1/2$ for even parity or $r=1$ for odd, $z=-ik/2$ and

$$
 \Lambda=A_+\log A_+ + A_-\log A_-,\qquad
 H_+(k)=(A_+A_-)^{r-1/2}e^{z\Lambda}
 \frac{\Gamma(r+z)^2}{\Gamma(r+A_+z)\Gamma(r+A_-z)} .
$$

Then $m_j=|H_+|^2$ for real k by [Gamma reflection and recurrence](https://dlmf.nist.gov/5.5). The factor and its reciprocal are analytic and bounded in the upper half-plane. There are no poles or zeros there and the normalization gives limit one uniformly at infinity by [Stirling asymptotics](https://dlmf.nist.gov/5.11). Under our Fourier convention the negative half-line corresponds to the upper Hardy space. Multiplication by this analytic factor on that space, extended by identity on the right physical half-line, defines H with $W=H^*H$. Indeed the norm after multiplication is exactly the compressed quadratic form. Therefore on the Hardy space

$$
 W^{-1}u=H_+^{-1}\mathcal P_{\rm Hardy}(\overline{H_+}^{\,-1}u).
$$

This sums the inverse for the half-line model. A free-space reciprocal multiplier alone would miss the projection.

Three scalar consequences are

$$
 J_e=\int_0^\infty\log m_e(k)\,dk=\frac{\pi\delta^2}{6(1-\delta^2)},\quad
 J_o=-2J_e,\qquad
 \int_0^\infty\frac{\log m_e(k)}{k^2}\,dk=\frac{\pi}{2}\Lambda .
$$

Here $J_o$ uses $\log m_o$, and neither J denotes the earlier boundary harmonic mean. For the first two evaluations cancel the linear terms in the log products and integrate the series for $\log(1\pm e^{-2s})$. For the last, integrate by parts in s and use
$\int_0^\infty[\tanh(As)-\tanh s]\,ds/s=\log A$, obtained by differentiation in A. The coefficients of $\tanh s$ cancel.

The first zero of $m_e$ on the positive imaginary axis occurs at $k=i\alpha$, exactly the fractional exponent used in the [deadline harmonic witnesses](https://github.com/long-mathematics/deterministic-von-neumann-fair-extractor/blob/1a37f266e3d2272502b0769c2da10c5fd6b0e30f/scripts/verified_constants/capacity.py).
At that point

$$
 H_+(i\alpha)=e^{\alpha\Lambda/2}
 \frac{\Gamma((1+\alpha)/2)^2}{\Gamma(\alpha)},\qquad
 i\,\operatorname{Res}_{k=i\alpha} m_e(k)^{-1}
 =\frac{\alpha}{\pi}\cot(\pi\alpha/2).
$$

In particular the full-line inverse kernel after subtracting the identity has this latter coefficient times $e^{-\alpha |X|}$, up to $O(e^{-\eta|X|})$ for any $\alpha<\eta<\min(3\alpha,1/A_-)$. Shift the Fourier contour for $m_e^{-1}-1$, which decays exponentially along each such horizontal line. This coefficient belongs to the translation-invariant model. A physical amplitude in the domain also depends on the global solution.

The odd edge $\ell_o$, even log integral and slope consequently satisfy

$$
 1-\ell_o=\delta^2=\frac{6J_e}{\pi+6J_e},\qquad
 C^2(2^{2/C}-1)=\cot^2\!\left(\tfrac{\pi}{2}\sqrt{1-\ell_o}\right).
$$

These are spectral reparametrizations valid throughout the family. They alone do not select the critical slope.

## 6. What is left of the series

Return to the even problem. Set $K=H^{-*}Q_eH^{-1}$ and $z_0=H^{-*}g$, where $H^{-*}=(H^*)^{-1}$. K is self-adjoint trace class, $I+K$ is strictly positive, and

$$
 L=F_0-\langle z_0,(I+K)^{-1}z_0\rangle
 =F_0-\|z_0\|^2+\sum_j \frac{\kappa_j}{1+\kappa_j}
              |\langle z_0,u_j\rangle|^2 .
$$

Here $(\kappa_j,u_j)$ range over the nonzero eigenpairs of K. They are **different** from the eigenpairs of T. In descending absolute order the tail after n is bounded by $c\|W_e\|\|z_0\|^2|\kappa_{n+1}|$ since $I+K\ge I/(c\|W_e\|)$. No speed claim follows without estimating those eigenvalues.

By the rank-one determinant lemma, wherever $F_0\ne0$,

$$
 \boxed{\,L=F_0
 \frac{\det(I+K-F_0^{-1}z_0\otimes z_0)}{\det(I+K)}\,}.
$$

Here $z_0\otimes z_0$ maps u to $z_0\langle z_0,u\rangle$. One can prove the formula first on finite sections and pass by trace-norm convergence. The denominator is nonzero. At the deadline $F_0>0$, so the numerator vanishes and its nullspace has dimension one.

This replaces the corner part of the inverse by Gamma factors and an explicit projection. The rest is an ordinary Fredholm determinant on a specified kernel, without an unknown conformal map. The [interval test](deadline-mode.md) shows that dropping the global correction while retaining the actual forcing cannot work even at the true slope. It leaves open a special-function evaluation of the determinant by some additional structure.
