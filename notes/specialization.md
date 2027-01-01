# Arithmetic specialization and a quadratic correction for the deadline radius

Let $C=1+b$, $R(b)=r(\Omega_b,0)$, and $R(b_*)=1$. The slope is
$C_{\rm opt}=1+b_*$. We give a finite separation theorem, then an
all-denominator criterion in terms of three points on the boundary.
The criterion does not prove irrationality.

**Finite separation.** For every reduced $p/q>1$ with
$q<1550485147719164629708176035971893907651$,
$$
 |\log R(p/q-1)|>10^{-79}.
$$
The offset $b$ has the same reduced denominator as $C$.
The new bounds for $C_{\rm opt}$ in units of $10^{-80}$ are in the
[exact output](../scripts/verified_constants/specialization.txt).
The proof below uses the [previous certificate](radius-rigidity.md)
for the boundary errors at two rational slopes, then integrates a
correction and bounds the remaining quadratic error.

## Three boundary values

For $1<C<2$ write $S=T_0=2^{1/C}$ and
$(T_d-d)T_d^b=2$ for $0\le d\le1$, as in
[boundary arithmetic](boundary-arithmetic.md). Each is the unique
solution above one by monotonicity. Using the
[four-exponentials theorem](https://math.mit.edu/~drew/schanuel/),
$$
 C\in\mathbb Q\quad\Longleftrightarrow\quad
 S,T_{1/2},T_1\text{ are all algebraic}.
$$

Rational $C$ gives algebraicity by clearing exponents. Suppose all three
are algebraic but $b$ is irrational. For either positive $d$, all four
exponentials of products of $(1,b)$ with $(\log S,\log T_d)$ are
algebraic by the boundary equations. Thus $T_d=S^{r_d}$ with $r_d$
rational. Moreover $1<r_d<2$, since
$(S^2-1)S^{2b}=4(1-S^{-2})>2$. Substitution gives
$$
 d=S^{r_d}(1-2^{1-r_d}).
$$
Take any extension of the 2-adic valuation with $v(2)=1$ to the
algebraic numbers. The two terms inside the parentheses have different
valuations, hence $v(d)=r_d v(S)+1-r_d$. For $d=1$ this requires
$v(S)>0$, and for $d=1/2$ it requires $v(S)<0$. This contradiction
proves the claim. In particular the critical irrationality question is
equivalent to transcendence of at least one of those three numbers at
$b_*$. The proof makes no use of the value of $R$ and therefore cannot
decide which alternative occurs there.

## The correction identity

Use the [harmonic witnesses](verified-constants.md) at the original
endpoints $L,U$ of width $10^{-40}$ in the slope variable. Write $H$
for the holomorphic witness (its real part is the previous harmonic
witness), $f=\log|s|-\Re H(s)$ on the boundary, and $u$ for the
harmonic extension of $f$. Use the normalized Dirichlet energy
$E(u)=\int|\nabla u|^2dA/(2\pi)$. Then
$$
 \log R=\Re H(0)+
 \frac1{2\pi}\oint f\,d(\arg s-\Im H)-E(u).
$$

Indeed the harmonic extension of $\log|s|$ is $\Re H+u$. Its cross
energy with $u$ equals that of $\log|s|$ with $u$, by removing the
zero-boundary Green function as in the [energy proof](radius-rigidity.md).
Radial integration gives the mean of $f$ in polar angle minus $u(0)$.
The cross energy with $\Re H$ is $\oint f\,d\Im H/(2\pi)$ by
Green's identity with counterclockwise orientation. The fractional powers
in $H$ have smallest exponent $\alpha>0.7$, so excising a small circle
at the corner gives a vanishing flux contribution and finite energy.
Rearrange and use $u(0)=\log R-\Re H(0)$. In particular the corrected
value before subtracting the energy is an upper bound.

## Validating the integral

Run these commands from the repository root with python-flint 0.9.0
and assertions enabled.

```sh
python scripts/verified_constants/radius.py
python scripts/verified_constants/specialization.py --audit
```

The [new verifier](../scripts/verified_constants/specialization.py)
uses symmetry, integrating over the upper arc with factor $1/\pi$.
Here $A=2^{1/C}$, $s_0=A^2/4$, $v=Vx$, $S=A(1+v)$,
$g=A(1+v-(1+v)^{-b})$, and $g(V)=1$ in the variable $v$.
We use $x\in[0,1]$ only as the arc parameter in this calculation.
Write
$$
 s=s_0+u_1+iw,\quad
 u_1=s_0v(2+v)-(2S^2-1)g^2/4,\quad
 w^2=S^2g^2(S^2-1)(1-g^2)/4.
$$
Thus $|s|=(S^2-g^2)/4$. The integrand is
$f\Im((1/s-H'(s))s')$. The audit also evaluates
$f\Im(s'/s)+\Im H\,\Re((1/s-H')s')$,
differing by the derivative of $f\Im H$, with a different quadrature
order. The two full integrals agree since $H$ is real at both ends.

### Analytic bounds on the panels

Discard for the moment $x<\tau$ and $1-x<\tau$ with $\tau=2^{-320}$.
Bisect dyadic panels as needed. In panel coordinates $[-1,1]$, the
Bernstein ellipse of parameter 5 lies in the rectangle with semiaxes
2.6 and 2.4. The tests on that box certify that $1+v$ has positive
real part, that $w^2$ and $u_1^2+w^2$ do not vanish, and that the
continued modulus $m=(S^2-g^2)/4$ has real part above 0.1 and modulus
below 5. Thus the two reflected values $s_\pm=s_0+u_1\pm iw$ and
$z_\pm=1-s_\pm/s_0$ are nonzero, using $s_+s_-=m^2$.
Choose branches by continuation from the real panel. Real and imaginary
parts in the integrands are continued using the half-sum and scaled
difference of the two reflected expressions.

There are two alternative nonvanishing checks. For $|x|<0.001$ and
$\Re x>0$, factor $x$ from $u_1,w$ using
$g/x=AV(1+b\int_0^1(1+tVx)^{-1-b}dt)$.
The correction to $1+b$ inside the parentheses is below 0.01 by the
derivative bound on $|Vx|<0.0006$. For $|1-x|<0.001$ with
$\Re(1-x)>0$, the quotient $(1-g)/(1-x)$ has positive real part
by integrating $AV(1+b(1+Vx)^{-1-b})$ on the segment to 1.
The remaining factors are checked directly.

The tests give $|s_\pm|<3$ and $|z_\pm|<6$. Hence $|H(s_\pm)|<10^{84}$
by summing the 76 polynomial and 78 fractional terms with coefficients
below $10^{44}$ (real powers have branch-independent modulus).
On the ellipse of parameter 4, $|dH/dt|<10^{86}$ in panel coordinates
$t$ by Cauchy's estimate: the distance to the outer ellipse exceeds 0.1
by comparing their semiaxes via homothetic inclusion. Also
$|s_\pm|>0.01/3$ and $|ds_\pm/dt|<30$.
Thus both integrands including the change of variable are bounded by
$10^{172}$ there. A 265-node Gauss rule integrates through degree 529.
By the geometric Chebyshev tail and positivity of weights the error
per panel is at most $8\cdot10^{172}4^{-529}/3$.
There are 765 panels per endpoint. The same bound holds for 279 nodes.

### Ends and variation

For the real arc, $1.6<S<2.5$, $0.4<V<0.6$, $0.64<dg/dx<2$,
$0.64<|s|<2$ (allow equality at the lower bound).
The formulas give $|s'|<100/\sqrt{1-x}$ and $|z|>0.1x$
for $z=1-s/s_0$: for $x\le1/2$ use the imaginary part and
$1-g\ge0.64(1-x)$, and for larger $x$ use
$|s|-s_0$ with $|s|=S^{1-b}-S^{-2b}$ and
$d|s|/dx>0.2$. In particular $|s-s_0|\le100\tau$ on the first tail
(using the same derivative estimate directly on $x\le1/2$ with
$|s'|<100$). The checker bounds the polynomial derivative there by
100. The $(j,k)=(1,0)$ term has coefficient below two and all other
exponents are at least 1.4. Since $|z|\le 200\tau$ there, summation
gives $|H'|<100 x^{-0.3}$: the leading fractional derivative is
below $10x^{-0.3}$ and the others together are below
$10^{50}(200\tau)^{0.4}<10^{14}<\tau^{-0.3}$.
On the last tail the checker bounds the whole derivative by 100.
Consequently the total variation of each of $f$ and $\Im H$ on
both omitted tails is below
$10^5(\tau^{0.7}+\sqrt\tau)<10^{-42}$.
Using $|f|<3\cdot10^{-45}$ from the previous certificate gives total
omitted integral below $10^{-80}$, also for the audit by the boundary
term and the same bounds on the variation of $\Im H$.

On every panel the Chebyshev truncation of $f$ at degree 270 differs
in value and first derivative in panel coordinates by less than
$10^{-65}$, using $2\cdot10^{85}\sum_{j>270}j^2 5^{-j}$.
The polynomial has at most 270 monotonic pieces unless constant.
Its variation is at most 540 times its supremum. Summing and reflecting
gives total variation $B<4\cdot10^{-39}$ on the full boundary.

### Energy of the error

As a function of polar angle, $f$ has a $1/2$-Hölder constant below
$10^{80}$. Indeed $|z|<5$, $|z|>0.1x$ and the coefficient bounds give
$|df/dx|<10^{70}/\sqrt{x(1-x)}$ by direct differentiation.
The inverse change from polar angle to $x$ is Lipschitz with constant
10 since $|d|s|/d\theta|\le2$ and $d|s|/dx>0.2$. Integrate and reflect.

Pull back the disk harmonic extension of $f$ by radial rescaling
$r e^{i\theta}\mapsto r\rho_b(\theta)e^{i\theta}$ as a trial extension
on the domain. Since $|(\log\rho_b)'|\le1$, the energy matrix has
norm at most 3. The Fourier identity for the normalized disk energy
(following by testing individual modes) gives
$$
 E(u)\le\frac{3}{4\pi^2}\int_{-\pi}^{\pi}
 \frac{\int_0^{2\pi}|f(t+v)-f(t)|^2dt}{4\sin^2(v/2)}\,dv .
$$
The numerator is at most $B|v|\min(6\cdot10^{-45},10^{80}\sqrt{|v|})$
by integrating absolute differences first. With $\delta=10^{-300}$
this yields
$$
 E(u)\le\tfrac38 B\left(2\cdot10^{80}\sqrt\delta+
 6\cdot10^{-45}\log(\pi/\delta)\right)<10^{-80}.
$$
This step is essential. The small boundary supremum alone does not
bound the energy for high-frequency data.

## Interpolating across the original bracket

Here we sharpen the curvature bound of the [previous note](radius-rigidity.md).
For $1/3\le b\le2/5$ use its symbols $h=\log\rho_b$,
$D=1/W$, $g=(y-x)/S$, $k=1-bg$, $Q=1+b+\Re(kD)$,
$N=\Im(kD)$, $L_0=\log S$. Dots mean total derivatives in $b$
at fixed angle, primes angular derivatives. We have
$$
 h'=N/Q,\qquad \dot h=-2L_0/Q,\qquad Q\ge4/3.
$$
Indeed $1.6<S<2.5$ by the two extreme difference values 0 and 1,
$|D|<0.81$, $g\le0.625$, and $|s|=S^{1-b}-S^{-2b}$ increases
from $2^{2/(1+b)}/4$ to at most $2.5^2/4$. Thus
$|h|<0.8$, $|h'|<0.61$, $|\dot h|<1.38$.
For radial partial derivatives,
$$
 D_h=(D^3-D)/2,\quad g_h=-(1-g^2)\Re D/2,\quad
 (L_0)_h=(1-g\Re D)/2.
$$
Hence $|D_h|<0.68$, $|D_{hh}|<1.02$, $|g_h|<0.41$,
$|g_{hh}|<0.68$, $|(L_0)_h|\le1/2$. The product rule gives
$|\dot k|<0.86$, $|\partial_b(kD)|<1.64$ and
$|\dot Q|<2.64$. Differentiating the two quotient identities yields
$|\ddot h|<3.8$ and $|\dot h'|<2.5$. Now
$|\ddot k|<2.3$, $|\partial_b^2(kD)|<8.1$ along the boundary, giving
$|\ddot h'|<(1.61\cdot8.1+2\cdot2.64\cdot2.5)3/4<20$.

Write $a$ for the energy form from that note on the fixed half-cylinder,
$U$ for the minimizer with trace $h$, $J=e^t h$ for its lift,
and use the energy norm at the base parameter. The matrix norm is
below 1.84 since $|h'|<0.61$. Thus
$\|U\|\le\|J\|<1$, $\|\dot J\|<3$, $\|\ddot J\|<21$
by integrating $e^{2t}$.
In this norm $\|\dot a\|\le2.5$ and $\|\ddot a\|\le20+2(2.5)^2<33$
by differentiating the shear $(u_t,u_\theta-h'u_t)$.
Differentiating stationarity against zero-trace tests gives
$\|Z\|\le 2.5+3$ for $Z=\dot U-\dot J$.
For $E=a(U,U)$ the second derivative is
$$
 \ddot E=\ddot a(U,U)+4\dot a(U,\dot J)+
 2a(\dot J,\dot J)+2a(U,\ddot J)-2a(Z,Z).
$$
This follows by expanding and using the differentiated stationarity
equation with test $Z$. Therefore
$|(\log R)''|<3.8+33+30+18+42+2(5.5)^2<200$
where the double prime here means two parameter derivatives.

The final rational calculation rounds the integral down in units of
$10^{-90}$ and adds the exact witness constant. Including the omitted
tails, quadrature error and energy, the two corrected values differ
from $\log R$ by less than $3\cdot10^{-80}$. Linear interpolation
adds at most $200(U-L)^2/8=25\cdot10^{-80}$, using $L,U$ again
for the original slope endpoints. The verifier allows $40\cdot10^{-80}$
overall. Solving the two affine inequalities gives the new bracket.
The two rational neighbors in the output have determinant one, lie
inside the original interval, and their mediant lies in the new bracket.
At both neighbors the affine value exceeds the error allowance in
absolute value by more than $10^{-79}$. Monotonicity and the Farey
denominator bound now prove the finite separation assertion.

## Adversarial checks and limitation

The two integral forms test the differentiation and orientation, while
the nonnegative energy term controls their common approximation error.
Both use the same boundary parametrization. The four-exponentials
criterion is independent of these numerical tests. Neither part eliminates
the mediant or all higher denominators. Even a strictly decreasing,
functionally transcendental radius can hit one at a rational parameter:
for any $b_0>0$, rescale every domain by the fixed factor $1/R(b_0)$.
This preserves functional transcendence but changes the normalization.
An argument excluding rationality must use the actual normalization.
