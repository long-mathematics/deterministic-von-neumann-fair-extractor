# Verifying the isolated deadline mode

This supplements [the mode argument](../../notes/deadline-mode.md) and [the operator definition](../../notes/deadline-spectrum.md). It uses the [40-place slope interval](../../notes/verified-constants.md) checked by the existing [capacity verifier](../verified_constants/run_checks.py). Run that verifier separately to check the input.

## Replay

From the root, run

    WORKERS=8 scripts/deadline_spectrum/replay.sh

Requirements are Linux, SageMath with mpmath, a C++17 compiler with OpenMP, and development headers and libraries for FLINT 3, MPFR and GMP. Tested with SageMath 10.9 and FLINT 3.4. If needed set SAGE_PYTHON to a Sage-enabled Python executable and CXX to the compiler. The replay builds in a temporary directory, generates its own two grids, reads the two finite decimal witnesses, and checks the final strict inequalities. It takes a few minutes on a multicore workstation. The [reference quadrature](quadrature.txt) is for comparison only. Its last two lines **omit** all analytic error allowances. The final interval calculation uses the new run.

The short arithmetic step can be repeated alone by running `sage -python enclose.py quadrature.txt` in this directory. This assumes the archived quadrature enclosures. The numerical search for the witnesses used a logarithmic grid with Fourier filtering for the primitive, then fitted three eigenvectors of the localized remainder. All coefficients in [trial.tsv](trial.tsv) and [rank.tsv](rank.tsv) are treated as given decimals. Neither the fitting procedure nor the accuracy of a numerical eigensolver enters the proof.

## 1. Geometry and finite arithmetic

[nodes.py](nodes.py) takes $C=1.3775246297516415785858472570018700196221$ and uses 668-bit intervals. Newton steps and numerical Legendre nodes are predictions only. Each radial root is bracketed by opposite signs, as are all the disjoint Legendre roots. The Gauss weights use the derivative formula. The two centers for height differences are $h(0)=-2b\log(2)/C$ and $h(\pi)=\log((U^2-1)/4)$ where $(U-1)U^b=2$. The latter is bracketed by rational bisection. For $X<-104$ Taylor bounds from section 2 replace root finding. The output checks explicit rounding bounds on its decimal strings.

[check.cpp](check.cpp) reads each midpoint as an Arb ball at 122-bit working precision, enlarged by the stated radii. It uses the second center for pairs on the positive X half-line. This prevents loss of relative accuracy near the smooth endpoint. Each height difference uses the subtraction formula for sinh of half the difference. The first derivative $p=h'(\theta)$ is the angular derivative, not the X derivative.

To cover the whole slope interval of width $10^{-40}$, the C++ step enlarges the data. Along the real boundary write $k=1-b(y-x)/(y+x)$ as in the background. The radius lies between $2^{2/C}/4$ and $(U^2-1)/4$ since $S^{1-b}-S^{-2b}$ increases for $S=x+y$ and $2^{1/C}\le S\le U<2.5$. Thus $-.39<h<.28$ and $|p|<.552$. Implicit differentiation gives $|\partial_C h|\le 2\log(2.5)/C<1.4$. Since $|1/W|<.77$ and $4e^h/|W|^2<1.59$, the total derivative of $1/W$ has modulus below 1. The derivative of $k=1-b\tanh((\log y-\log x)/2)$ has modulus below 1.3. Differentiating the displayed slope in the background now gives $|\partial_C p|<4$. Consequently a height relative to either endpoint varies by at most four times the angular distance times $10^{-40}$. This also bounds changes of sinh and cosh of the half-height. The code uses $2e^X$ or $2e^{-X}$ as distance bounds on the appropriate side and 4 otherwise. [enclose.py](enclose.py) separately checks the corner slope interval.

For each sign $s=\pm1$ let $w=\sinh((h(t)-h(u))/2)$, $a=\sin((t-su)/2)$, $V=w^2+a^2$. Then $B(t,su)=\frac12\log(V/a^2)$ and

$$
 B_{tu}=\tfrac12(V_{tu}/V-V_tV_u/V^2)-s/(4a^2),\qquad
 V_{tu}=-[p(t)p(u)(1+2w^2)+s(1-2a^2)]/2 .
$$

The code sums over signs and multiplies by $\sin t\sin u$ for H. Different quadrature orders avoid the real diagonal. For $z=\operatorname{sech}^2((X-Y)/2)$ and $w_0=z\sin^2\beta$, the corner term is $H_c=w_0(2-3z+w_0z)/(4(1-w_0)^2)$. The functions of the trial are evaluated by taking real parts in the exact sech formulas of the note.

## 2. Complex neighborhoods

For any real angle on the closed upper arc, h continues to the complex disk of radius .05 with $|h'|<.68$. To check this vary h and angle independently in disks of radius .05. Use $W_\pm^2=1-4e^{h\pm it}$ with initially conjugate square roots, including one-sided values at the positive tip. Continue log x and log y by averaging the two corresponding analytic logs of $(1-W_\pm)/2$ and $(1+W_\pm)/2$. The relative change in each square-root argument is below $1.59(e^{.1}-1)<.168$. Its reciprocal root changes by less than $.77((1-.168)^{-1/2}-1)<.075$. The half-difference of the averaged logs varies by at most $.845\cdot.1/2$ by the derivatives $(1\pm1/W)/2$. Thus k varies by less than .017 using the bound $\sec^2(.043)$ for the derivative of tanh. The logs stay analytic, including the log of the sum by its cosh factorization.

For twice the implicit equation, the h derivative initially exceeds 1.377 and varies by less than $.075+.017\cdot.845<.090$. The angle derivative is below $1.017\cdot.845<.86$ in modulus. On the h-circle the initial linear term dominates the two errors, by $.090+.86<1.377$. Rouché gives a unique root, with slope below $.86/(1.377-.090)<.68$. The disks agree along the arc. Cauchy gives $|h''|<28$ at real angles. At $\pi$ the extension is even.

For real angles t,u the two B kernels are bounded by 1 on complex perturbations of total size at most $\min(.05,(t+u)/5)$. Here and below use the analytic diagonal. For a same-side distance at most 1.5, the divided difference is bounded by .68 before the hyperbolic and sine factors. The inequalities $|\sinh z/z|\le \sinh|z|/|z|$ and $|\sin z/z|\ge2-\sinh|z|/|z|$ bound the final ratio by .9. Reflect at $\pi$ to handle cross distances near $2\pi$. For a cross distance $a=t+u\le.5$, the h difference is at most $.688a$ and the perturbed distance between $.8a$ and $1.2a$ in modulus. For $.5\le a\le1.5$ use $.62a$ and lower distance $.90a$. For the remaining distances the denominator exceeds $\sin(.725)$ and numerator is at most $\sinh((.67+.034)/2)$. In each case the ratio has modulus below .9, giving $|B|\le-\frac12\log(.19)<1$.

For the integration we require one complex X or Y at a time. There are 468 panels covering $[-306,116]$. Outside $[-6,6]$ they have length 1. Inside they have length $w\le\min(1,.06201\cosh a)$ for a the smallest absolute coordinate on the panel. Use the Bernstein ellipse of parameter 2.7. Its imaginary height is below $.583w$ and the horizontal extension is below $.136w$. Allow additional complex perturbations of radius .001 in each variable. Relative to the **real parts** of the perturbed coordinates the angle displacements total less than .05. Indeed

$$
 |\theta(x+iy)-\theta(x)|\le\operatorname{sech}x\int_0^{|y|}\sec t\,dt
 \le1.07|y|\operatorname{sech}x
$$

for $|y|\le.584$. Inside use $\operatorname{sech}x\le e^{.137}/\cosh a$, outside use $|x|\ge5.863$. The small cross distance at zero deserves care since the relative displacement can exceed 1/5. Each angle has argument of magnitude at most $\arctan(.625)$ since $\sin\theta\le\theta$ on the real arc. Thus the complex difference has modulus at most the modulus of the sum. For real-part reference angles summing to at most 1.5, apply the .68 divided-difference bound along their complex segment and the same sinh and sin estimates at modulus at most 1.55. This proves $|B|<1$ on the needed neighborhoods. Cauchy on the extra two disks gives $|H|\le2\cdot10^6$.

## 3. Tails and the corner remainder

On the real plane the preceding angular bounds and Cauchy circles of radii $.01\min(1,t+u)$ give

$$
 |H(X,Y)|\le10^6e^{-|X-Y|}.
$$

Indeed for $t+u\ge1$ use $\sin t\sin u\le4e^{-|X|-|Y|}$. For $t+u<1$ bound the ratio by the smaller angle divided by the larger, at most $2e^{-|X-Y|}$.

For $X,Y\le-6$ one also has

$$
 |H(X,Y)-H_c(X-Y)|\le10^7 e^{\min(X,Y)}.
$$

For $Y\le X$ put $r=e^X,\ z=e^{Y-X}$. The angles are $2\arctan r,2\arctan(rz)$. On $|r|\le.006$ and distance of z from $[0,1]$ at most .05, the two B terms extend analytically with modulus below 1. For the same-side term cancel the divided difference. For the cross term the ratio of angle difference to sum has modulus below 1.11 by the arctan series and $|1+z|\ge.95$. The .68 slope bound thus suffices. The value of E at $r=0$ is the constant plus $b_0$. Apply $z\partial_z(r\partial_r-z\partial_z)$ to the difference. Cauchy with radii .003 and .04 bounds the first mixed derivative by $2/(.003\cdot.04)$ and the derivative with one r and two z derivatives by $4/(.003\cdot.04^2)$. Integrate the r derivative for the pure z terms. This gives the stated bound with room. Fixed higher X derivatives obey bounds of the same shape with changed constants, by the same argument and the angular Cauchy estimates.

Here are explicit consequences used for truncation.

* With $D=H-H_c$, for $X<-6$ the row $L^2$ norm of D is at most $10^9(1+|X|)^{1/2} e^X$. Split at $Y=X,-6$ and use the two bounds above and $|H_c|\le10e^{-|X-Y|}$. Elsewhere use $2\cdot10^6$. Squaring and integrating against $e^{-3X/2}$ gives $\|e^{-3X/4}Du\|_2<10^{11}$ for $\|u\|_P=1$.
* The remainder R in the mode note has the same left row bound with $2\cdot10^9$ since $1-q\le e^{(5X+6)/3}$ and the rank terms decay exponentially. For $X>6$ its row norm is below $10^{10} e^{-X}$ by the angular estimate with $t+u>1$, the q factor and the finite centers. Thus omitting the complement of the square costs below $10^{-60}$ in squared Hilbert–Schmidt norm by symmetry. The unseen rank terms satisfy $|\sum\pm l_j(X)l_j(Y)|\le4e^{36-2|X-Y|}$.
* For $U,U',PU$ use the real envelope $20e^{-\operatorname{dist}(X,[-234,43])}$ from the coefficient sums. On the omitted outer tails, convolution with $10^6 e^{-|X-Y|}$ bounds $|HU|$ by $2\cdot10^7(2+d)e^{-d}$ for distance d to that interval. The omitted residual norm is below $10^{-20}$. Omitting the inner tails costs less than $10^{-22}$ pointwise in HU, by the uniform real kernel bound. The other omitted one-dimensional integrals cost below $10^{-25}$ using the same estimates and the angular weight.

## 4. Error allowances

For a bound M on the ellipse, the n-point Gauss error per unit panel length is at most $8M(2.7)^{-2n}$ by summing the Chebyshev tail starting at degree $2n$ and using positivity and polynomial exactness. The inner order 36 gives a factor below $7.0\cdot10^{-31}$ and outer order 60 below $1.38\cdot10^{-51}$. Multiply by total length 422 in each variable. Each integrated function here is analytic on the indicated single-variable ellipses. In particular, squared real functions continue by squaring, without conjugation.

The coefficient sums are checked below one. On the ellipses $|U|<3, |U'|<10, |PU|<20$ by $|\operatorname{sech}(x+iy)|\le\sec y$ for $|y|<\pi/2$. Also $|q|\le 1$, $|l_j|<3$, and $|H_c|<100$ by its displayed rational form. Thus $|R|\le3\cdot10^6$. On an outer ellipse $|HU-\eta_t PU|<2\cdot10^9$ using real inner U bounded by 2 and the real envelope for the missing tails (or integrate the translated sech bounds).

For efficiency inner samples of H and the squared remainder are dropped at separation at least 76, and those for the uniform angular average are dropped at $|Y|\ge55$. The comparisons use midpoints checked to $10^{-10}$, so 75 and 54 are safe lower bounds. Use the exponential difference bounds above and $\operatorname{sech}Y\le2e^{-|Y|}$. Together with truncation these imply the following allowances.

| Quantity | Absolute allowance including quadrature |
|---|---|
| $n=\langle U,PU\rangle$ | $10^{-20}$ |
| $\langle U,HU\rangle$ | $10^{-17}$ |
| $\|R\|_{\rm HS}^2$ | $10^{-9}$ |
| $\int U'f_0\,dX$ and $F_0$ | $10^{-16}$ each |

For detail, the inner HU error at real outer nodes is below $3\cdot10^{-21}$ from $422\cdot7\cdot10^{-31}\cdot 6\cdot10^6$ plus the truncations. Multiplying by $2\cdot422$ covers its effect on the quadratic form. The inner error in the squared remainder contributes at most $422^2\cdot7\cdot10^{-31}\cdot(3\cdot10^6)^2$ plus the negligible tails. In $B1$ the omitted weighted samples cost at most $422\cdot 2e^{-54}/\pi$ per row. The analytic bounds on the other terms make the order-60 errors smaller than the displayed allowances.

Finally, add $5\cdot10^{-29}$ to the computed squared residual integral before taking its square root. This covers the outer error $422\cdot1.38\cdot10^{-51}(2\cdot10^9)^2$. Add $10^{-18}$ to the resulting norm for the omitted tails and inner errors by the weighted triangle inequality. Divide by $\sqrt{2n}$. These allowances are applied to the outward-rounded results by enclose.py before any spectral conclusions are drawn.
