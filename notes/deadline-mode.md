# An isolated mode in the affine deadline problem

Research draft for review. The results below concern a particular operator built from the deadline boundary. They do not change the extractor theorem. The [background note](deadline-spectrum.md) derives the capacity identity, normalization and essential bands. The [verification supplement](../scripts/deadline_spectrum/README.md) gives the error analysis and code.

## Result

At $C=C_{\rm opt}$ in the [published numerical enclosure](verified-constants.md), the **reflection-even** circle-normalized logarithmic layer has a simple lowest eigenvalue

$$
 0.99505904741461515<\lambda_0<0.99505904741461518 .
$$

All its remaining even spectrum is above 0.99825. This leaves open possible additional eigenvalues between 0.99825 and the band edge 1. The odd band overlaps $\lambda_0$, so isolation here always refers to the even restriction.

In the identity $\log r(\Omega_b,0)=F_0-\langle g,T^{-1}g\rangle_S$ the two terms on the right coincide at the threshold. The contribution of the lowest mode to the second term lies in

$$
 (0.0171699863048,\ 0.0171699863050),
 \qquad
 0.797098579245 < \frac{|\langle g,e_0\rangle_S|^2}{\lambda_0 F_0}
 < 0.797098579252 ,
$$

where $e_0$ has unit energy. Thus about 79.71% of the **correction to the uniform angular trial** comes from one mode. This percentage refers to the chosen polar reference, not to a fraction of the deadline or of the extraction cost.

The mode has a corner exponent $\nu$ in $(0.1364830561436252,0.1364830561436256)$. Write

$$
 \beta=\arctan\!\frac1{C\sqrt{2^{2/C}-1}}.
$$

Then the eigenvalue and the slope obey

$$
 \boxed{\quad 1-\lambda_0=\frac{\sin^2(\beta\nu)}{\cos^2(\pi\nu/2)} .\quad}
$$

The key point is that the associated power really occurs with nonzero coefficient. This is different from the ordinary conformal corner exponent $1/(1+2\beta/\pi)$. The argument is computer-assisted and has not been formally verified.

## 1. A primitive and its metric

Use $X=\log\tan(\theta/2)$ and $\theta(X)=2\arctan e^X$. Write the transferred upper-arc charge as $u'(X)dX/\sqrt 2$ and reflect it evenly. In this note P denotes the **primitive metric**, replacing the mean projection of the background note. Its Fourier symbol, with transform $\widehat u(k)=\int e^{-ikX}u(X)\,dX$, is

$$
 P(k)=\pi k\coth(\pi k/2)\ge2 .
$$

Indeed this is $k^2\widehat K_e(k)$ in the background calculation. Use the norm $\|u\|_P^2=\langle u,Pu\rangle$ on the form domain. Put

$$
 E(X,Y)=B(\theta(X),\theta(Y))+B(\theta(X),-\theta(Y)),\quad
 H=\partial_X\partial_Y E .
$$

Here and below a kernel also denotes its integral operator with respect to Lebesgue measure. Integrating by parts on test functions and using density gives the even realization

$$
 T=I-P^{-1/2}HP^{-1/2},\qquad Hu=\eta Pu,\qquad \eta=1-\lambda .
$$

The unit vector in ordinary $L^2$ is $P^{1/2}u$. The forcing pairing is $\sqrt2\int u'(X)f_0(\theta(X))\,dX$, with $f_0=B1-h/2$. Both factors of $\sqrt2$ follow from using both reflected arcs.

The translation-invariant left limit $H_c(X-Y)=-b_0''(X-Y)$ has symbol

$$
 \widehat H_c(k)=-P(k)\frac{\sinh^2(\beta k)}{\cosh^2(\pi k/2)}\le0 .
$$

Unlike the primitive metric, H is bounded on ordinary $L^2$. Exponential off-diagonal decay follows from the [kernel estimates](../scripts/deadline_spectrum/README.md).

## 2. Isolating a single eigenvalue

Set $q(X)=(1+\exp((5X+6)/3))^{-1}$. Let $l_0,l_1,l_2$ be the three linear combinations of $\operatorname{sech}(2(X-t))$ in [rank.tsv](../scripts/deadline_spectrum/rank.tsv), one row per center t, followed by the three coefficients. Define

$$
 N=-qH_cq+l_1\otimes l_1+l_2\otimes l_2\ge0,\qquad
 R=H+N-l_0\otimes l_0 .
$$

The certificate bounds $\|R\|_{\rm HS}<0.0035$. In the codimension-one space $\langle l_0,u\rangle=0$, the Rayleigh quotient of H relative to P is therefore at most $\|R\|_{\rm HS}/2<0.00175$. This controls the infinite-dimensional complement, including high frequencies and the entire corner.

The trial primitive is a finite sum with the centers and coefficients in [trial.tsv](../scripts/deadline_spectrum/trial.tsv),

$$
 U(X)=\sum_j a_j\Re\operatorname{sech}(X-t_j+i\pi/6).
$$

The Fourier transforms of sech and its square are $\pi/\cosh(\pi k/2)$ and $\pi k/\sinh(\pi k/2)$, obtained by substituting $e^{2X}$ in the beta integral. Hence

$$
 PU(X)=\pi\sum_j a_j\Re\operatorname{sech}^2(X-t_j+i\pi/6).
$$

No numerical differentiation or finite-section eigenvalue hypothesis is needed. Put $n=\langle U,PU\rangle$, $\rho=\langle U,HU\rangle/n$ and $\eta_t=0.0049409525853845$. The checks give

$$
 \rho>0.00494,\qquad
 \frac{\|HU-\eta_t PU\|_2}{\sqrt{2n}}<5.1\cdot10^{-15}.
$$

The first inequality and the codimension bound imply that the spectral space above 0.00175 for $P^{-1/2}HP^{-1/2}$ has dimension exactly one. Call the eigenvalue $\eta_0$. The second bounds the residual of the normalized test vector, since $\|P^{-1/2}\|\le1/\sqrt2$. Centering that residual at its Rayleigh quotient can only decrease it. Write $\varepsilon$ for the checked residual bound and $d=\rho-\|R\|_{\rm HS}/2$. Spectral integration gives

$$
 0\le\eta_0-\rho\le\varepsilon^2/d,\qquad
 \sin\angle(P^{1/2}U,P^{1/2}u)\le\varepsilon/d .
$$

For the first bound integrate $(\eta_0-x)(x-\|R\|_{\rm HS}/2)\le0$ over the test vector's spectral measure. For the second, the squared distance to $\rho$ is at least $d^2$ on the complement. Choose the sign of the unit primitive u toward U. Then $\|u-U/\sqrt n\|_P<1.58\cdot10^{-12}$ by the half-angle formula. Finally $\|g\|_S^2\le cF_0$ follows from $T\le cI$ and criticality, giving $\|g\|_S<0.158$. The error in the normalized trial overlap is bounded by this last norm times the vector error. Squaring and dividing by $\lambda_0 F_0$ gives the stated share.

## 3. An analytic representation

For $\eta>\|R\|_{\rm HS}/2$ put $D_\eta=\eta P+N$. With $V_\eta=(D_\eta-R)^{-1}l_0$, the eigenvalue equation becomes a scalar condition and a vector formula,

$$
 1=\langle l_0,V_{\eta_0}\rangle,\qquad
 u=\pm V_{\eta_0}/\|V_{\eta_0}\|_P .
$$

The scalar function decreases strictly with derivative $-\|V_\eta\|_P^2$. This follows from the resolvent identity in the form domain. The vector has a convergent representation

$$
 V_\eta=D_\eta^{-1/2}\sum_{j\ge0}
  (D_\eta^{-1/2}RD_\eta^{-1/2})^j D_\eta^{-1/2}l_0 .
$$

At the solution the norm ratio is below 0.355. Equivalently iterate $v\mapsto D_\eta^{-1}(l_0+Rv)$ in the D energy norm. Even the inner inverse can be written in explicit operations. For $A=P^{-1/2}NP^{-1/2}$ take $B_1>\eta+\|A\|$, for instance using $\|A\|\le(\|\widehat H_c\|_\infty+\|l_1\|^2+\|l_2\|^2)/2$. Expand $(\eta I+A)^{-1}$ as $B_1^{-1}\sum_{j\ge0}(I-(\eta I+A)/B_1)^j$ and sandwich it by $P^{-1/2}$. The outer ratio does not estimate this inner cost. This gives an analytic series, with no claim of a finite elementary evaluation.

## 4. Why the corner power occurs

Let $G=(H-H_c)u$. The supplement proves $\|e^{-3X/4}G\|_2<10^{11}$. On the real line

$$
 \widehat u(k)=D(k)\widehat G(k),\qquad
 D(k)=\frac{\tanh(\pi k/2)}{\pi k}
 \left(\eta_0+\frac{\sinh^2(\beta k)}{\cosh^2(\pi k/2)}\right)^{-1}.
$$

This formula also gives another representation by an explicit convolution against the localized source. In $-3/4\le\Im k\le0$ there is exactly one pole, at $-i\nu$. Indeed write $k=t-i\sigma$. For $t>0,\ 0<\sigma\le3/4$, $\sinh(\beta k)$ has positive real and negative imaginary parts. Neither sign of $i\sqrt{\eta_0}\cosh(\pi k/2)$ has that combination. Reflection handles negative t. At $t=0$ there is a unique simple root of $\sin(\beta\nu)=\sqrt{\eta_0}\cos(\pi\nu/2)$ by monotonicity. The singularity of the prefactor at zero is removable.

On the lower line $|D|<2000$. To see this, divide both factors $\sinh(\beta k)\pm i\sqrt{\eta_0}\cosh(\pi k/2)$ by $\cosh(\pi t/2)$. For $0\le t\le1/2$ the term from $\sin(3\beta/4)$ dominates and both imaginary parts have magnitude above 0.19. For $t\ge1/2$ the factor with adding real parts has real part above 0.041 and the other has imaginary magnitude above 0.026. Also $|\tanh(\pi k/2)|<3$. These estimates suffice because $|\cosh(\pi k/2)|\le\cosh(\pi t/2)$.

Shift the inverse transform down. Equivalently first approximate G by smooth compactly supported functions in both weighted and ordinary $L^2$. The pole evaluation is continuous in these two norms by Cauchy–Schwarz on the two half-lines. Plancherel on the shifted line and passage to the limit give

$$
 u(X)=A_0 e^{\nu X}+r(X),\qquad
 A_0=-i\,\operatorname{Res}_{k=-i\nu}D(k)\,\widehat G(-i\nu),\qquad
 \|e^{-3X/4}r\|_2<2\cdot10^{14}.
$$

In particular this expansion is useful on the left. Integrate on $[-81,-80]$. The remainder costs at most $2\cdot10^{14}e^{-60}$, and replacing u by the normalized trial costs at most the energy distance above. The trial integral uses the exact primitive $\arctan(2\sinh(X-t_j)/\sqrt3)$ for each translated term. The resulting bound is

$$
 \boxed{0.2953500<A_0<0.2953505.}
$$

For pointwise asymptotics, the same tail estimates for the kernel hold with any fixed number of X derivatives, with changed constants, by the analytic neighborhoods in the supplement. Thus the shifted remainder belongs to all finite Sobolev orders. In particular $u'(X)=\nu A_0 e^{\nu X}+O(e^{3X/4})$ as $X\to-\infty$. The unit eigencharge density relative to $d\theta/(2\pi)$ on the upper arc is therefore

$$
 \frac{\sqrt2\pi\,u'(X)}{\sin\theta}
 \sim \sqrt2\pi\,\nu A_0\,2^{-\nu}\theta^{\nu-1}\qquad(\theta\downarrow0).
$$

It is integrable but not square-integrable in the polar angle. A finite Fourier cutoff in that angle has to resolve a genuine singularity. The charge lies in the energy completion used throughout.

## 5. A cancellation in the remaining modes

Although it accounts for most of the correction, the lowest mode alone gives the wrong leading power for harmonic measure. There is an exact cancellation with the **aggregate** orthogonal complement.

Let $\omega$ denote harmonic measure at zero and $z_0$ the positive corner. The primitive corresponding to the charge $\omega-d\sigma$ is

$$
 w(X)=\sqrt2\left(\omega\{z_t:0<t<\theta(X)\}-\frac{\theta(X)}{2\pi}\right).
$$

The factor follows from our upper-arc convention. The endpoint limits vanish by symmetry and the absence of atoms. For any $0<s<\alpha=1/(1+2\beta/\pi)$,

$$
 \omega(B(z_0,r))=O(r^s).
$$

Indeed near the corner the domain lies strictly inside a sector of opening slightly larger than $\pi+2\beta$, with half-opening less than $\pi/(2s)$. In coordinates centered there and measured from the sector bisector, $r^s\cos(s\phi)$ is positive with a uniform angular margin. Compare the Green function with pole at zero to a sufficiently large multiple of this barrier on a small truncated sector intersected with the domain. Extend the Green function by zero outside. Its distributional Laplacian divided by $2\pi$ is $\omega-\delta_0$, by Green representation, so locally it is subharmonic. Jensen's formula on the disk of radius $2r$ bounds $(\log 2)\,\omega(B(z_0,r))$ by the circular mean of the extension. This proves the asserted estimate. Since $\alpha>3/4$ and arc distance from the tip is $O(\theta)$, it follows that $w(X)=O(e^{3X/4})$ on the left.

Decompose $w=c_0u+w_\perp$ in the primitive energy metric. From $Tw=g$ in the charge realization,

$$
 c_0=\frac{\langle g,e_0\rangle_S}{\lambda_0}>0,\qquad
 c_0^2=\frac{F_0}{\lambda_0}\,
 \frac{|\langle g,e_0\rangle_S|^2}{\lambda_0 F_0}.
$$

The sign follows from the positive trial overlap and the error bound. Using $0.0215406058320911<F_0<0.0215406058320916$ from the quadrature with allowances gives

$$
 \boxed{\lim_{X\to-\infty} e^{-\nu X}w_\perp(X)=-c_0 A_0,\qquad
 0.03879694<c_0 A_0<0.03879702.}
$$

This is a statement about the complement as a single vector. It requires no interchange of a pointwise boundary limit with a continuous spectral integral.
