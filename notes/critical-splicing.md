# Splicing at the critical slope for deterministic fair extraction

Research note and verification guide · 10 December 2026

[Results](#results) · [Construction](#how-the-splice-works) · [Allowance one](#reduction-at-allowance-one) · [Reproduction](#reproduction) · [Certificate guide](../scripts/splicing/README.md)

## Results

A deterministic rule observes independent binary tosses with unknown probability $p\in(0,1)$ of zero. It must terminate on every nonconstant sequence and give each output probability $1/2$ for every $p$. The initial constant run has length $L$, and the first change occurs at $L+1$. The worst total number read for that $L$, including both initial orientations, is $T(L)$.

Write $C=1+b$ for the critical slope of the [capacity manuscript](../logarithmic_capacity_fair_extraction.tex). We use its characterization by conformal radius, its certified $`0.3773<b<0.3777`$, and its computability results. Everything below concerns deterministic trees. Our two upper bounds use different trees.

**Theorem 1.** There is a computable rule satisfying

$$
T(L)\le CL+\frac72 \qquad(L\ge1).
$$

Consequently $2-C\le D_{\ast}\le7/2$, where $D_{\ast}$ is the best real allowance at slope $C$.

**Theorem 2.** There is a computable rule satisfying

$$
T(L)\le \left\lfloor \frac{27L}{19}\right\rfloor+1
 \quad(L\ge1),\qquad T(L)\le CL+\frac92\quad(L\ge81).
$$

The same rule satisfies $T(L)\le\lceil cL\rceil$ for **every** $c>27/19$. Thus

$$
C\le C_{\rm zero}\le\frac{27}{19}\approx1.421052632<\frac32 .
$$

Here $C_{\rm zero}$ denotes the infimum for the uniform ceiling. In particular $c=10/7$ works with no additive term outside the ceiling. This disproves optimality of $3/2$. The exact $27/19$ ceiling already fails on the separately balanced finite prefix. Consequently $27/19$ is the sharp infimum in the subclass that balances $L<32$ separately. Whether an unrestricted rule can satisfy the exact ceiling at $27/19$ remains open. At $L=19$ the displayed bound allows 28 tosses, while $\lceil27L/19\rceil$ allows only 27.

**Theorem 3.** For the deadline $T(L)\le CL+1$, existence is equivalent to existence of a separately fair tail on $L\ge4$ with at most $\lfloor bL\rfloor$ reads after the change. Every nonempty finite set of lengths balanced separately under these deadlines has maximum at most 15, and 15 occurs. For a separately balanced prefix $`1\le L<N`$ with $N>1$, the only possible cuts are therefore $2,4,8,16$. The finite event $1\le L<32$ by itself has exact uniform ceiling condition $c>27/19$.

The finite impossibilities concern separate balance. None imply that $D_{\ast}>1$. The equality $C_{\rm zero}=C$ is equivalent to $D_{\ast}\le1$ by the compactness argument in the capacity manuscript. Both remain open here.

## How the splice works

Put $q=1-p$, $s=s(p)=pq$. Output signs $+1,-1$. Separate fairness on an event means its signed mass is identically zero, without dividing by its probability.

For the first theorem start the infinite tail at $N=4$. On $L=1,2,3$ use zero-initial signs $+,+,-$ and reverse on the complemented input. The first row cancels, and the next two have opposite signed masses $pq(p-q)$ and $-pq(p-q)$. For the second theorem start at $N=32$ and use the 31-row table `WITNESS` in [startup32.py](../scripts/splicing/startup32.py). At length $L$ its entry $j$ counts positive suffixes with $j$ additional zeros after a zero start. Take the first such suffixes in lexicographic order and reverse the output upon complementation. Padding to length 32 verifies the symmetry of the zero-initial polynomial by an integer vector equality. The largest $(T(L)-1)/L$ in the table is $27/19$.

For either tail put $i=L-N$ and let $k_L$ be the number of reads after the change. It suffices to have one analytic function $F$ and rows $Z_i$ of degree at most $k_L$ with

$$
G(p)=\frac{F(pq)}{p^Nq}=\sum_{i\ge0} p^i Z_i(p),\qquad
 Z_i(p)=\sum_{j=0}^{k_L}z_{ij}p^j q^{k_L-j},
$$

where $z_{ij}$ are integers of absolute value at most $B_{kj}=\binom{k}{j}$ and congruent to $B_{kj}$ modulo two, $k=k_L$. Among the $B_{kj}$ suffixes take the first $(B_{kj}+z_{ij})/2$ as positive. The other orientation uses complementation and sign reversal. The two tail masses are then $F(pq)$ and $-F(qp)$. This step absorbs the unequal factors $p^N$ and $q^N$ that would obstruct restarting an ordinary extractor after $N$ identical symbols.

### The schedules

Take $\epsilon=10^{-7}$ and fix computable rational approximations $bL-\epsilon\le v_L\le bL$. This avoids deciding equality of a real number and an integer.

| Tree | $N$ | $k_L$ | $M=k_N$ |
|---|---:|---|---:|
| Affine | 4 | $\lfloor v_L+5/2\rfloor$ | 4 |
| Uniform | 32 | $\lfloor 8L/19\rfloor$ through 80, then $\lfloor v_L+7/2\rfloor$ | 13 |

Every increment is 0 or 1. At $L=80$ both formulas for the uniform tree give 33. For $L\ge81$, $(8/19-b)L>7/2$. Since the total is $L+1+k_L$, these choices give the stated bounds. The estimates also allow the exact floors $v_L=bL$ for existence.

## The analytic targets and their parity

Use the notation

```math
S(p)=|p|+|1-p|,\quad H(p)=|p| S(p)^b,\quad
 D_0=\{H<1\},\quad \mathcal D=D_0\cup(1-D_0),\quad \Omega=s(\mathcal D).
```

For a parameter $\beta$ attach the subscript $\beta$ to these sets when replacing $b$ by $\beta$, and write $`K_\beta=\{0\}\cup\{1/s:s\notin\Omega_\beta\}`$. In this notation $b=b_{\ast}$ is the unique parameter for which $K_b$ has logarithmic capacity one. At the critical slope the normalized map $u:\Omega\to\mathbb D$ has $u(0)=0$, $u'(0)=1$ and real Taylor coefficients. Write $\psi=u^{-1}$. The two targets are

$$
F_4(s)=s^4+(1-2s/5)\sum_{n\ge8}e_n u(s)^n,\qquad
 F_{32}(s)=\sum_{n\ge32}e_n u(s)^n.
$$

For the first target put the term $q^3$ in row zero directly. The factor $1-2s/5$ suppresses large responses close to the positive real point of the boundary. For the second target prescribe

$$
F_{32}(s)=s^{32}\left(\sum_{h=0}^{7}\binom{7+h}{7}s^h+O(s^8)\right).
$$

In other words the initial coefficients come from $(1-s)^{-8}$. The corresponding eight conformal coefficients are fixed. Their Euclidean norm is below $1.403$ by Appendix B.

Let $p_0=s+p_0^2$ be the inverse germ with $p_0(0)=0$. We require $F\in\mathbb Z[[s]]$ with $F\equiv p_0(s)^N$ modulo two. Since $N$ is a power of two, the required parity is $s^N+s^{2N}+s^{4N}+\cdots$. Both prescriptions respect it. At each remaining index $n$ let $d_n$ be the coefficient of $s^n$ from previously chosen terms. The new term starts with $e_n s^n$. Choose the target integer $J$ of the specified parity with weights

$$
\Pr(J\mid\text{earlier choices})=(1-|J-d_n|/2)_+,\qquad e_n=J-d_n.
$$

These weights sum to one and center $e_n$ at zero. The support lies in an interval of length at most two and $|e_n|\le2$. These weights are a proof device for selecting a single deterministic sequence. The resulting $G$ is holomorphic on $\mathcal D$ after filling removable singularities, has $G(0)=1$, and belongs to $\mathbb Z[[p]]$ with $G\equiv1/q\bmod 2$ at zero.

## Passing from a function to rows

On $\partial\mathcal D$ set $Q=1-w$, $r=|w|$, $y=|Q|$, $S=r+y$, $a=r/S$. The active arc is $H(w)=1$, $r\le y$. Its reflection $1-w$ is the other arc. The map $s$ traverses $\partial\Omega$ once on each arc, and $v(w)=u(s(w))$ traverses the unit circle once per arc. These facts follow from the radial geometry in the capacity manuscript and the identification of the two roots of $s=w(1-w)$. The boundary is analytic except at the seams $r=y$.

Set

$$
\pi_{k,j}(a)=\binom{k}{j}a^j(1-a)^{k-j},\quad
 J_k^{\rm bin}(a)=\sum_j\pi_{k,j}(a)^2,\quad
 h_{k,j}(a)=\pi_{k,j}(a)^2/J_k^{\rm bin}(a).
$$

The normalized squares concentrate the response near $j/k=a$. Use

$$
P_k(w,p)=\sum_j h_{k,j}(a)(p/w)^j(q/Q)^{k-j},
 \qquad Y_0=1,\qquad
 Y_{i+1}=(p/w)^{i+1}P_{k_L}(w,p).
$$

First use finite sums of modes only. For the part of $G$ represented by modes, write $G_{\rm modes}$ and define real rows

```math
W_i(p)=\frac{1}{2\pi\mathrm i}\oint_{\partial\mathcal D}
 G_{\rm modes}(w)\frac{Y_i-Y_{i+1}}{p^i(w-p)}\,dw .
```

The polynomial quotient has degree at most $k_L$ since $P_k(w,w)=1$. Conjugation gives real coefficients. Cauchy's formula and telescoping give the desired germ, since after summing through row $i$ the remainder vanishes to order at least $i+1$ at zero. Cauchy's formula here can be obtained by taking interior limits since each finite sum is continuous up to the rectifiable boundary. The nonanalytic dependence of $h$ on $w$ occurs only in the telescoping kernels. Add the direct $q^3$ term to $W_0$ for $N=4$.

We normalize a coefficient of $p^j q^{k-j}$ by dividing it by $B_{kj}$. In each normalized coefficient write the answer as $b_{ij}+X_{ij}$, with $b_{ij}=0$ for $i>0$ except for the small projection residues described below, and $X_{ij}=\sum_n e_n a_{ijn}$. The row-zero constants use a Cauchy subtraction given in Appendices A and C. The entry $i=j=0$ is exactly 1. Each $V_{ij}$ below bounds $\sum_n a_{ijn}^2$, including any fixed conformal digits. The infinite sums have effective absolute convergence for each fixed row, as shown below.

### Positive rows

For $i\ge1$ put $k=k_L$, $m=k_{L-1}$, $d=k-m$ and suppress $a$. Multiply the **unnormalized** coefficient of the kernel $(Y_i-Y_{i+1})/(p^i(w-p))$ by $w^{i+1+j}Q^{k-j}$. The result is

```math
H_j=\begin{cases}
 h_{k,j},&d=0,\\
 Qh_{m,j}+(\alpha_j-w^2)h_{m,j-1}/Q,&d=1,
 \end{cases}
 \qquad
 \alpha_j h_{m,j-1}=\sum_{\ell < j}(h_{m,\ell}-h_{k,\ell}).
```

The last formula is used only for $d=1$. Out-of-range masses are zero. To check it multiply back by $w-p=wq-Qp$, elevate degrees by $p+q=1$ and take cumulative sums through $j$. For $d=1$ the first polynomial contributes the convolution of $h_m$ with $(Q^2,2wQ,w^2)$ and the second contributes $h_k$ shifted by one. Appendix D bounds $\alpha_j$.

On the upper half of the active arc use $w=r e^{ix}$, $x_0\le x\le\pi$. Put $\nu=|v'(w)|$, $A=|H_j|/\pi_{k,j}(a)$, and let $B$ be the same expression for $1-w$ and $1-a$. Put $U=1-2s/5$ for the affine case and $U=1$ for the uniform case. The squared mode norm is bounded by

```math
V_{ij}=\frac1\pi\int_{x_0}^{\pi}
 \frac{|w'|}{\nu(ry)^2}\,|U|^2 S^{2(bL-k)}
 \left(A+(r/y)^L B\right)^2\,dx . \tag{1}
```

Indeed, against a finite mode vector of unit Euclidean norm the polynomial in $v$ has squared integral one in the measure $\nu |dw|/(2\pi)$ on the active arc. Pair the two arcs at the same $v$, take the triangle inequality, and apply Cauchy–Schwarz. The two kernel magnitudes before the common factor $|U|$ are $S^{bL-k}A/(ry)$ and $S^{bL-k}(r/y)^L B/(ry)$ by $r S^b=1$. Conjugation halves the integration range. For the early uniform rows we use the complex difference before taking absolute values, as detailed below. Appendix A supplies a lower bound for $\nu$ by a tangent disk argument.

### A finite correction for the uniform rule

For $33\le L\le56$ use the actual complex kernel

$$
T(w)=\frac{H_j}{B_{kj} w^{L+j+1}Q^{k-j+1}}.
$$

The reflected arc contributes with the opposite differential since $d(1-w)=-dw$. On the active arc subtract from $T(w)-T(1-w)$ the expression

$$
(1-2w)\frac{P_{Lj}(s-.684)}{s^{40}}.
$$

Here $P_{Lj}$ has degree at most 12. Its coefficients in ascending powers are the 13 integers following $L,j$ in [projection.dat](../scripts/splicing/projection.dat), divided by $10^{12}$. The polynomials were chosen by numerical least squares and then verified as rational data. Changing variables to $s$ shows that the integral removed against the full target equals

$$
b_{ij}=[s^7]\left(\sum_{h=0}^7 \binom{7+h}7 s^h\right)P_{Lj}(s-.684).
$$

Thus $b_{ij}$ is known before choosing any free digit. The exact check gives $|b_{ij}|<1886\cdot10^{-12}<10^{-5}$. The new response coefficients $a_{ijn}$ use the difference after subtraction. We apply Bessel to that difference. This directly exploits cancellation between the orientations and the eight fixed Taylor coefficients.

For reproducibility the interval computation multiplies the difference by $ry(s/|s|)^{40}$ and uses the weight $|w'|/(\pi\nu(ry)^2)$. With $W=w/r$, $Y=Q/y$, the first term becomes

$$
S^{bL-k}\frac{H_j}{\pi_{k,j}(a)} W^{39-L-j}Y^{39-k+j}.
$$

For the reflected term swap $W,Y$ and use the reflected ratio with the additional factor $(r/y)^L$. The correction becomes $(1-2w)P_{Lj}(s-.684)/(ry)^{39}$. The interval check uses angular bins of width $1/2000$. For an interval box containing a unit complex number, normalize its midpoint to unit length, bound the distance to the original number by $e$, and use $|z^n-z_0^n|\le |n|e$ for unit arguments. This prevents accumulating excessive interval width when taking large powers. The scalar $S^{bL-k}=a^{(k-bL)/(1+b)}$ is enclosed at opposite extrema of the base and exponent. Appendix C describes the different subtraction at $L=32$, where no residue is needed.

## Turning the estimates into a single deterministic choice

Write $\rho=0.99999$. Except at $i=j=0$, choose a positive tolerance $t_{ij}$ for $X_{ij}$ as follows.

* In the first affine row use $\rho$ for the modal part. The normalized direct coefficients of $q^3$ in degree four are $(1,1/4,0,0,0)$.
* In the first uniform row use $\rho(1-|b_{0j}|)$ with the subtraction constants from Appendix C.
* At positive rows use $\rho$ at both edges. In the interior use $\rho(1-c_{kj}/B_{kj})$, where $c_{kj}=1$ if $d=0$. If $d=1$ take $c_{kj}=2$ at $j=1,k-1$ and $c_{kj}=3$ elsewhere.

For the uniform rows $33\le L\le56$, subtract $10^{-5}$ from the corresponding positive-row bound **before** multiplying by $\rho$. This pays for the deterministic residue.

For each scalar index use a positive computable upper bound $V$ on its squared mode norm. Call $2\exp(-t^2/(2V))$ its cost. The table gives upper bounds on sums of costs, **before** the adjustment for the eight prescribed digits.

| Range | Affine | Uniform |
|---|---:|---:|
| Row zero, $j>0$ | .015 | .004 |
| Projected positive rows $33\le L\le56$ in the uniform case | — | .150 |
| Other positive rows, $k<100$ | .290 | .010 |
| $100\le k<5000$ | .010 | .010 |
| All $k\ge5000$ | .002 | .002 |

For the first affine row Appendix A gives squared norm below $.035$ before multiplication by $U$. On the boundary $|s|=ry=r^{1-1/b}-r^2$ decreases with $r$, with maximum $x_-(1+x_-)<.72(1.72)<1.25$, where the negative endpoint is $-x_-$. Thus $|U|\le1.5$. Use $V=.035(1.5)^2$ in all four columns. Appendix C gives the projected first-row cost for the uniform rule. The estimates include the prescribed modes. The positive-row estimates are detailed below and in Appendix E.

For each scalar take $\lambda=t/V$. For a finite prefix of digits let $X=\sum e_n a_n$ and $W=\sum a_n^2$ over that prefix, including all prescribed digits. The potential is the sum over all scalar constraints of the nonnegative terms

$$
2\exp(-t^2/(2V))\exp(-\lambda^2 W/2)\cosh(\lambda X).
$$

Initially the affine potential is the sum of costs. In the uniform case the factor multiplying each cost is at most $1.5$. Indeed put $x=\lambda\sqrt W$ and $A=1.403$. By Cauchy–Schwarz it suffices to bound $e^{-x^2/2}\cosh(Ax)$. For $x\le.9$ use $\exp((A^2-1)(.9)^2/2)<1.5$. For $x\ge.9$ complete the square and use $\exp(A^2/2)(1+e^{-1.8A})/2<1.5$. Both initial potentials are therefore below $.7$.

For a centered random variable in an interval of length two, the log moment generating function has second derivative at most one. This is the variance under exponential tilting, bounded by the mean squared distance to the midpoint. Its value and first derivative are zero at the origin. Consequently the weighted mean of the two child potentials is at most the parent potential. At every step choose any positive-weight child with potential strictly below $.8$. Such a choice exists. Each term at $|X|\ge t$ is at least one because $W\le V$. This gives $|X_{ij}|\le t_{ij}$ also in the limit. The strict margin $\rho<1$ is retained relative to the rounding bounds.

### Computation of the choice

For the unprojected integrals each modal response has the form $`\oint K(w)v(w)^n\,dw/(2\pi\mathrm i)`$. Here $K$ is the **whole scalar integrand apart from the mode**, before folding the two arcs, and includes the common multiplier when present. It is continuous at both seams since $a=1/2$ on both sides. On each closed arc separately it has a holomorphic extension to a neighborhood. Indeed the polar curve is regular with nonzero radial derivative in its defining equation, and the real analytic parameter $a$ on it has such an extension by local inversion. On the reflected arc use the reflected parameter. All denominators are nonzero on the respective closed arcs. These neighborhoods and bounds for any fixed index are effective by implicit root isolation and finite covers as in the computability section of the capacity manuscript.

Subtract the polynomial of degree at most one interpolating the values of $K$ at the two seams. This does not change the integrals, by holomorphy of the polynomial times $v^n$. The boundary of $\Omega$ has

$$
|s|=(1-a)a^{-(1-b)/(1+b)}\ge s_+=2^{2/(1+b)}/4>1/4
$$

on the active parametrization. Its centered disk of radius $s_+$ is contained in $\Omega$. In the $s$-plane deform each arc to $(1-\delta)s$ for a sufficiently small fixed rational $\delta>0$, lifting the deformation along the original branch and leaving short radial connections at the endpoints. The collar avoids $1/4$, and the lift stays in the continuation neighborhood. This uses the radial interior property of $\Omega$ and $s^{-1}(\Omega)=\mathcal D$. The new compact inner pieces have $|u|\le r_0<1$ effectively. On each radial connection $s=(1-t)s_+$ Schwarz's lemma on the centered disk gives $|u(s)|\le1-t$. The subtracted kernel vanishes to at least first order in $t$, and the derivative of the lift is bounded. Hence the individual responses obey

```math
|a_n|\le C_0 r_0^n+C_1\int_0^1 t(1-t)^n\,dt
 =C_0 r_0^n+\frac{C_1}{(n+1)(n+2)}
```

with effective constants for that index. Endpoint integrals truncated at $t=\eta$ have errors $O(\eta^2)$. Interior values of $u$ and Taylor data are computable by the capacity manuscript. Thus each response and each selected infinite row coefficient is computable, and the finite germ identities pass to the limit.

The projections cause no difficulty here. The row-zero subtraction integrates to zero on every mode. The positive-row projection changes only the responses at $32\le n\le39$, by explicitly computable residues of Taylor series, and the total change is compensated by the deterministic term.

At a fixed prefix the factor multiplying a scalar cost is at most $\exp(\sum e_n^2/2)$ by Cauchy–Schwarz and completing the square. Appendix E supplies an effective summable majorant on the cost tail. For finite ranges the interval algorithms give rational upper bounds for individual entries or bins before summing the costs. Use those positive upper bounds as $V$ and the analytic majorant for large rows. This makes the potential computable. Dovetail strict tests of positive weight and potential below $.8$ over candidate integers, using a fixed order and precision schedule. Equality at a parity switch never needs to be decided. The construction is computable in principle, with no claim of practical efficiency.

## Integer realization

Put $k_i=k_{N+i}$ in this section and write $u_{ij}$ for the **unnormalized** real row entries, including any direct term. The basis at $(i,j)$ is $v_{ij}=p^{i+j}q^{k_i-j}$. Start with the integer array $B_{k_i j}$ representing $1/q$. Its difference from $G$ is even in $\mathbb Z[[p]]$. Correct the lower entries $(i,0)$ successively by even integers to represent $G$ formally, since $v_{i0}=p^i+O(p^{i+1})$. Call the resulting array $c$, so $c_{00}=1$.

For each $j>0$ let $K_{ij}$ denote the array relation with coefficient one at $(i,j)$ and the negatives of the indicated multiplicities at the children specified by the identity

$$
v_{ij}=\sum_{h=0}^{1+k_{i+1}-k_i}
 \binom{1+k_{i+1}-k_i}{h}v_{i+1,j-1+h}.
$$

Row elimination gives $c-u=\sum\gamma_{ij}K_{ij}$. Once all earlier rows have been cleared, the lower entry vanishes by comparison at $p^i$. Eliminate the entries $j>0$ with the displayed relations. At every coordinate only finitely many terms intervene.

Choose $\Delta_{ij}\in\gamma_{ij}+2\mathbb Z$ with $|\Delta_{ij}|<1+10^{-7}$ by the following rules.

* At $j=1$ make $u_{i+1,0}-\Delta_{i,1}$ a sign. This is possible by odd parity and $|u_{i+1,0}|\le\rho$.
* At $j=k_i$ make $u_{i,k_i}-\Delta_{i-1,k_{i-1}}+\Delta_{i,k_i}$ a sign. The predecessor is zero initially. The first two terms have sum of modulus at most $\rho+1+10^{-7}<2$, and the congruence gives both sign options.
* Elsewhere choose any member of the indicated coset satisfying the strict bound.

The signs in the first two steps can be selected using the explicit odd integers obtained from $c$ and earlier even shifts. Only the strict residual test uses real approximations. The two sites are distinct since both schedules start at degrees of at least four. Thus $z=u+\sum\Delta_{ij}K_{ij}$ is integral with the prescribed parities and sign-valued edges. Positive-row interior perturbations are bounded in modulus by $(1+10^{-7})(2+c_{kj})$, accounting for the shift itself and the incoming multiplicities. On the projected rows the residue bound $1886\cdot10^{-12}$ is smaller than the reserved $`\rho\,10^{-5}`$, so the same total real-entry bounds hold there. When a degree increases, the incoming multiplicities sum to three at the two near-edge sites and four elsewhere. Since $B_{kj}-c_{kj}\ge1$, the tolerances give $|z_{ij}|< B_{kj}+2$. Parity gives $|z_{ij}|\le B_{kj}$. In row zero only one shift is present. In the uniform case the pre-rounding normalized modulus is below one. In the affine case the only extra interior direct contribution is one unnormalized unit at $j=1$, where $B=4$ and $4\rho+1+1+10^{-7}<6$. This completes the rounding.

The resulting formal series converges normally in $D_0$ by the bound $\sum_i |p|^i S(p)^{k_i}$, since $k_i=bi+O(1)$. Equality of germs implies equality on $D_0$, hence at every real bias. This proves Theorems 1 and 2.

## Verification of positive-row bounds

The verification uses only inequalities on the bracket for $b$. The C++ programs use intervals with endpoints in multiples of $10^{-12}$, signed integer arithmetic and wider products. Integer square roots are adjusted by exact comparisons after an approximate seed. Keep assertions enabled. The exponential upper bound is $(1+\lfloor 10^{12}x/2^{18}\rfloor/10^{12})^{-2^{18}}$ for $e^{-x}$, with outward rounding. Capping $x$ from above is safe for this purpose.

**Arc geometry.** Cover $x_0\le x\le\pi$ starting at $0.921$, using alternating cosine bounds through degrees 26 and 28, and $-1$ for the lower endpoint in the last bin. The seam satisfies $\cos x_0=2^{-1/(1+b)}$. Bracket $r$ by bisection in $r(r+\sqrt{1+r^2-2r\cos x})^b=1$. The solution increases with cosine and decreases with $b$. Fractional powers are enclosed by 26 successive square roots, with the remaining exponent enclosed by one last factor between unity and the current root. An enclosure of $a$ is clipped at $1/2$ on this arc. The derivative formula is

$$
\frac{|r'|}{r}=\frac{br\sin x}{yS(1+br(1+(r-\cos x)/y)/S)}.
$$

Use $|w'|=r\sqrt{1+(r'/r)^2}$ and the lower bound for $\nu$ in Appendix A.

**Degrees below 100.** For ordinary positive rows use angular bins of width $1/500$. With $h=(r/y)^L$, replace $(A+hB)^2$ in (1) by $(1+h)(A^2+hB^2)$. The maximum of a binomial mass in $a$ occurs at $j/k$ or the nearer endpoint if the mode lies outside the interval. Its collision sum $J_m^{\rm bin}$ is decreasing up to $1/2$ by the integral in Appendix E, and invariant under reflection. Binomial probabilities are enclosed by Pascal recursion. At an increment the squared magnitude in Appendix D uses the real and imaginary parts of

$$
Q^2\left(\frac{1-j/k}{1-a}\right)^2
 +(\alpha_j-w^2)\left(\frac{j/k}{a}\right)^2
$$

divided in squared norm by $y^2$. For a profile $\lfloor v_L+\delta\rfloor$ use

```math
k-bL\ge\max\{k-.3777L,\ \delta-\epsilon-(1\text{ if }d=0\text{ else }.3777)\}.
```

The increment case follows by using $k=k_{L-1}+1$. Enumerate every $L,k,d$ consistent with the separate interval constraints, allowing overcounts. For the uniform rows through 80 use the actual $k_L$. The projected rows were handled separately. When the binomial denominator becomes very large in the tolerance calculation the code can stop at a smaller partial binomial coefficient, making the tolerance more restrictive.

**Degrees from 100 through 4999.** The affine estimates also bound the uniform profile here. For the uniform profile the upper bound for $bL-k$ is one lower. On writing $X=\Re w$,

$$
|1-2s/5|\ge1-\tfrac25(r^2+X-2X^2)
 \ge1-\tfrac25(.83^2+1/8)>1/S.
$$

For both profiles use $L\ge(k-3.5)/.3777$ for the reflected factor. Group $K\le k<\min(2K,5000)$ starting at 100, and $t=j/k$ in 1000 equal bins. With $\Delta$ the distance between the intervals for $t$ and $a$, use the binomial estimates in Appendix E to obtain

$$
(\pi_{k,j}/J_m^{\rm bin})^2
 \le \frac{2(1+1/K)a(1-a)}{t(1-t)}e^{-4K\Delta^2}
$$

on bins within $[.1,.9]$. Outside, use $13(K+1)a(1-a)e^{-4K\Delta^2}$, since $4K\Delta^2\ge1$ and $(k+1)e^{-4k\Delta^2}$ decreases. The same applies to the reflected parameter. For the transition use Appendix D with the upper endpoint $\theta(\max(0,t-1/K))$. At each $k$ there is at most one increasing row and at most two other rows. Indeed each increment in the unfloored profile is between $.3773-\epsilon$ and $.3777+\epsilon$, so each degree occurs at most three times. In the interior $c_{kj}/B_{kj}\le(1+d)/K$. Sum over bins with the exact count of indices $j$ in each, assigning $t=1$ to the last bin.

**The remaining infinite sum.** Use the filtered estimate of Appendix E for both trees by the same domination. The rational approximation to $bL$ increases that variance bound by a factor of at most $S^{2\epsilon}<1.000001$ in the derivation. The intermediate upper constant $.0201+.00025+2\cdot10^{-12}$ still gives less than $.0204$ after this adjustment. Also $L\ge2.6k$ and the actual tolerance is at least $.999$ here. The complete sum from 5000 onward is therefore below $.002$. In the selection algorithm take the explicit bound $.0204(5000/k)^{1/4}$ at each such entry. In each finite range use the particular upper enclosure used for that entry in the checks. A vanishing response can simply be omitted.

## Reduction at allowance one

At $D=1$ the first two rows have no extra reads. At $p=1/2$ each has probability equal to the whole remaining tail. The first row must have opposite signs, since agreeing signs would force a constant opposite tail, impossible as the bias approaches one. The first row then cancels identically. The same reasoning forces opposite signs on row two. Normalize its zero-initial sign to $+1$. Divide signed mass by $2pq$ and put $x=2p-1$. Row two now contributes $x/2$.

For an initial zero and $j$ matching symbols among $r$ extra reads the basic polynomial after removing $pq$ is

$$
2^{1-L-r}(1+x)^{L-1+j}(1-x)^{r-j}.
$$

Call its coefficient vector through degree 15 $v$. A pair of classes of size $c=\binom rj$ with positive counts $i,h$ has multipliers $i+h-c$ on the even and $i-h$ on the odd coefficients after division by $2pq$. Their absolute values sum to at most $c$. Thus a linear test vector $d$ can receive at most $c\max(|d_{\rm even}\cdot v_{\rm even}|,|d_{\rm odd}\cdot v_{\rm odd}|)$ in absolute value. This estimate permits completely independent signs on the two orientations.

The exact checker [startup4.py](../scripts/splicing/startup4.py) enumerates 180 distinct signed polynomials through $L=4$ and applies nine integer tests. It sums the remaining packet bounds through 120 using the permissive depth $\lfloor.3777 L\rfloor$. For coefficient $j\le15$ the bound after that point is the sum of $2^{1-L}(2L)^j/j!$, which is at most three times its first term by the ratio test. The coefficient constraints are necessary by local normal convergence about $p=1/2$. Only 12 prefix polynomials survive, and all are realizable by row 4 alone. These are full polynomial identities because the degrees through row 4 are at most four.

In any putative tree, replace the first three lengths by the balanced signing used in Theorem 1 and replace row 4 by a signing giving the entire old prefix polynomial. The rest of the tree can be kept. This proves necessity of the separately fair tail, and adjoining the same three rows proves sufficiency. The replacement is finite, so the equivalence also holds for computable rules.

Appendix F proves the upper cutoff 15 for every finite balanced set. For a whole prefix, equality of the two orientation expressions modulo two requires $p-p^N=q-q^N$ over $\mathbb F_2$, or $(1+p)^N=1+p^N$. This holds exactly for powers of two by binary expansion. The startup through 15 in the capacity manuscript achieves the cutoff, and the sharp result for the 31-row event is proved in Appendix G. These restrictions do not preclude cancellation in a genuinely infinite tail. Appendix H gives a complementary obstruction to starting an independently balanced tail arbitrarily late at any fixed allowance. At the key cutoff $N=4$ the $D=1$ deadline permits only one extra toss in each of the first two tail rows. Then the two rounding sites used in our construction coincide. This is an obstruction to using the rounding proof unchanged, and leaves room for a different finite initialization.

## Reproduction

Run the [certificate suite](../scripts/splicing/README.md) from the repository root using Python 3.10 or later and GNU C++17 with 128-bit integers. Leave assertions enabled.

```sh
python3 scripts/splicing/verify.py
```

The [recorded output](../scripts/splicing/verification.txt) includes the auxiliary $19/20$ modulus bound used in Appendices B and H. The [degree-64 bracket](capacity-threshold-pass.md) and the conformal characterization of $b$ are inputs from the [capacity manuscript](../logarithmic_capacity_fair_extraction.pdf). The new allowance and uniform ceiling results appear here as a follow-up to that manuscript.

The programs verify finite inequalities and certificate data. The analytic estimates, deterministic selection and integer realization above give the infinite rules.

### Guide to the appendices

- Appendices [A](#appendix-a-the-tangent-disk-and-the-basic-first-row-estimate), [B](#appendix-b-conformal-digits-for-the-uniform-tree) and [C](#appendix-c-first-row-of-the-uniform-tail) cover the tangent disk, the prescribed digits and the first row of each tail.
- Appendices [D](#appendix-d-exact-bound-for-the-cumulative-difference-of-consecutive-rows) and [E](#appendix-e-a-uniform-variance-bound-from-degree-5000-onwards) control changes in degree and the infinite sum of costs.
- Appendices [F](#appendix-f-sharp-cutoff-for-separately-balanced-finite-sets-at-allowance-one) and [G](#appendix-g-the-exact-uniform-ceiling-for-the-first-31-lengths) prove the two finite obstructions.
- [Appendix H](#appendix-h-a-separately-fair-tail-cannot-begin-arbitrarily-late-at-the-critical-slope) bounds how late a separately fair tail can begin using the tail alone.

## Appendix A. The tangent disk and the basic first-row estimate

Work at $b=b_{\ast}$ and $N=4$. We first estimate the individual modes $u(s)^n$, $n\ge8$, before applying the multiplier. The calculation is valid in degrees $3\le M\le4$. In Theorem 1 we use $M=4$, place $s^4/(p^4 q)=q^3$ in the first row by degree elevation, and bound the extra multiplier in (1) by $1.5$ in modulus. The same Cauchy subtractions remain valid with this multiplier because it is holomorphic and does not decrease the two orders of vanishing. The estimates in this appendix are for finite combinations, so the reference contour can be the actual $\partial\mathcal D$, with positive orientation.

### The boundary measure

Write $w=r e^{ix}$, $y=|1-w|$, $S=r+y$, $a=r/S$ on the active arc $H(w)=r S^b=1$, $r\le y$. Put $v(w)=u(w(1-w))$, $\nu=|v'(w)|$ on the open arc. We have

```math
.71 < r < .83,\quad 1.65 < S < 2.44,\quad .29 < a\le.5,\quad \cos x\le .61.
```

The first two follow from the negative endpoint and $S_{\min}=2^{1/(1+b)}$. Also $a\ge.71/2.44>.29$, and $\cos x\le1/(2\cdot2^{-b/(1+b)})$ at the seam and decreases along the upper half-arc. Implicit differentiation gives $|dw/dx|\le r\sqrt{1+(br/S)^2}<.85$.

A tangent open disk in $D_0$ is given by

$$
|p|^2/r^2+b(|p|^2/r+|1-p|^2/y)/S<1+b
$$

by Cauchy--Schwarz and weighted arithmetic-geometric means. Its center is $c=br^2/[S(y+br)]$ and radius $R=|w-c|$. Set $\sigma=c/r=b a/[S(1-a+ba)]<.17$, $h=1-2\sigma\cos x>.792$, $d=(R^2-c^2)/R=rh/\sqrt{h+\sigma^2}>.87r$. In particular the disk contains zero.

Let $m$ map this disk to the unit disk fixing zero. Then $|m'(0)|=1/d$ and $|m'(w)|=d/r^2$. Write $v\circ m^{-1}(z)=zg(z)$ where $|g|\le1$ and $|g(0)|=d$ since $v'(0)=1$. Schwarz–Pick gives $|g(t m(w))|\le(d+t)/(1+dt)$ for $`0<t<1`$. The value at $t=1$ has modulus one. Taking radial derivatives, using reflection at regular points, gives

$$
\nu\ge\frac{2d}{r^2(1+d)}\ge\frac{2(.87)}{.83(1+.83\cdot.87)}>1.2.
$$

Hence $|dw/dx|/\nu\le3/4$. At the two ends pointwise derivatives are unnecessary. The active arc maps bijectively to the circle apart from the common endpoint, so integration of $|\sum f_n v^n|^2\nu |dw|/(2\pi)$ on the active arc gives $\sum |f_n|^2$.

### Exact first-row identity

Let $P_M(w,p)=\sum_{k=0}^M h_k(a)(p/w)^k((1-p)/(1-w))^{M-k}$ with $h_k=\pi_k^2/\sum\pi_\ell^2$ and $\pi_k=\binom Mk a^k(1-a)^{M-k}$. Set $`C_j(a)=\sum_{k<j}h_k(a)`$. On the reflected arc use $a=|w|/S$ again. Write $D_j$ for the **unnormalized** coefficient at degree $M$ of the first kernel $(1-(p/w)P_M)/(w-p)$. Multiplying by $w-p=w(1-p)-(1-w)p$ and summing the first $j+1$ coefficient equations after multiplication by $w^k(1-w)^{M+1-k}$ gives

$$
D_j w^{j+1}(1-w)^{M+1-j}
 =\sum_{k=0}^j \binom{M+1}k w^k(1-w)^{M+1-k}-C_j(a).
$$

In the integral against $G_n(w)=v(w)^n/(w^4(1-w))$, $n\ge8$, the partial binomial sum can be replaced by a real constant $\alpha_j$ if $j<4$, or by $1$ for $j\ge4$. Indeed at $w=1$ the zero of $G_n$ has order at least 7, larger than $M$. At zero its order is at least four, and for $j\ge4$ the partial binomial sum minus one is divisible by $w^{j+1}$. Thus the discarded integral is zero by Cauchy's theorem and continuity up to the rectifiable boundary. At $j=0$ use $\alpha_0=0$.

Define

$$
B_j(r,y)=\frac{|C_j(a)-\alpha_j|}{\binom Mj r^{5+j}y^{M+2-j}}.
$$

Combining reflected and active arcs by the triangle inequality, then using Cauchy--Schwarz with the preceding boundary measure, the squared mode norm of the normalized first-row response at $j$ is at most

```math
\frac{3}{4\pi}\int_{x_0}^{\pi}\big(B_j(r,y)+B_j(y,r)\big)^2\,dx,
```

where $x_0=\arccos(1/(2\cdot2^{-b/(1+b)}))>28/32$. The checker proves this is less than $7/200$ for every $j$ and $3\le M\le4$.

### Integer and rational verification

The columns of the table in [w04.py](../scripts/splicing/w04.py) contain $100\alpha_j$. On the active arc $S=a^{-1/(1+b)}$ and $29/40<1/(1+b)<8/11$. Integer root bracketing at denominator $10^6$ encloses $S$ for grid values $a=i/1000$ with $290\le i\le500$. The smaller radius $r=aS$ increases with $a$, and $y=(1-a)S$ decreases. The function $\cos x=(1+(2a-1)S^2)/(2aS)$ increases with $a$ along the physical arc and decreases with $S$ at fixed $a\le1/2$. For grid points beyond the physical endpoint the same monotonicity holds directly by substituting $S=a^{-1/(1+b)}$ and differentiating. Thus endpoint comparisons against cosine enclosures discard only impossible boxes. The cumulative probability $C_j(a)$ decreases in $a$ by monotone likelihood ratio, so endpoint values bound the error on each box.

The intervals $[i/32,(i+1)/32]$ for $28\le i<100$ and $[100/32,\pi]$ cover the integration range. The last interval has width less than $1/32$ since $\pi<22/7$. The cosine bounds are the alternating Taylor sums through degrees 22 and 24. Taking a maximum over intersecting boxes for each angular interval and using $\pi>3$ proves the estimate. All certification operations are exact integer or rational comparisons.


The upper bounds on the squared norm in increasing order of $j>0$, including $j=M$, are

$$
M=3:\quad(0.008637,0.034934,0.013033), \qquad
 M=4:\quad(0.000575,0.022745,0.011693,0.002286).
$$

The normalized base row $q^3$ has coefficients $(1,0,0,0)$ for $M=3$ and $(1,1/4,0,0,0)$ for $M=4$. On the event that each random correction has modulus less than one, every first-row interior coefficient before rounding has unnormalized modulus less than $\binom Mj+1$, with the upper boundary of modulus less than one.

## Appendix B. Conformal digits for the uniform tree

Only the first eight conformal coefficients are needed for Theorem 2. The two additional Taylor coefficients at orders 40 and 41 below are optional even integers chosen separately from the first eight.

Take $\psi=u^{-1}$, with $u'(0)=1$, and let $F$ have the germ

$$
F(s)=s^{32}\big(1+8s+36s^2+120s^3+330s^4+792s^5+1716s^6+
 3432s^7+6434s^8+11430s^9+O(s^{10})\big).
$$

Then $e_n=[z^n]F(\psi(z))$ satisfies

```math
\|(e_{32},\ldots,e_{39})\|_2<1.403,\qquad
 \|(e_{32},\ldots,e_{41})\|_2<1.818 .
```

The first inequality only requires the coefficients through degree 39.

Let $P$ be the degree-64 monic polynomial specified by the rational root data in UPPER in [capacity_threshold_pass.py](../scripts/capacity_threshold_pass.py) (here only monicity and the root data are needed). Its roots are strictly in $K_{.3773}$ and $|P|>19/20$ on $\partial K_{.3773}$ by the exact certificate in [check_late_tail.py](../scripts/splicing/check_late_tail.py). Since $b_{\ast} > .3773$, the points $1/\psi(z)$ for $0<|z|<1$ are in the exterior of that compact set. The maximum principle and Schwarz's lemma for a zero of order 64 at the origin show that

$$
h(z)=\frac{19/20}{z^{64}P(1/\psi(z))}
$$

is analytic, zero-free, bounded by one in modulus, and $h(0)=19/20$. Define $E=(\log h-\log(19/20))/64$ with $E(0)=0$. Then $\Re E\le\log(20/19)/64$, so

$$
|[z^j]E|\le\frac{2\log(20/19)}{64}<\frac{.103}{64}
 \quad (j\ge1).
$$

Indeed each nonconstant Fourier coefficient of the nonnegative function $\log(20/19)/64-\Re E(\rho e^{it})$ has modulus at most its mean. Let $\rho\uparrow1$.

Write $A(s)=s^{64}P(1/s)$ and $w=sA(s)^{-1/64}$ using the branch with $w'(0)=1$. Thus $w(\psi(z))=z\exp E(z)$. In the germ $F(s)=\sum_{n\ge32}B_n w^n$ the coefficients are obtained exactly by Lagrange inversion,

$$
B_n=\frac1n[s^{n-1}]F'(s)A(s)^{n/64}.
$$

If $x_n=.103n/64$, each coefficient of $\exp(nE(z))$ is bounded in modulus by the corresponding coefficient of $\exp(x_nz/(1-z))$. Consequently

$$
|e_m|\le |B_m|+\sum_{n=32}^{m-1}|B_n|
 \sum_{j=1}^{m-n}\binom{m-n-1}{j-1}\frac{x_n^j}{j!}.
$$

The rational evaluations in [check_digits.py](../scripts/splicing/check_digits.py) give the individual ceilings in units of $10^{-4}$

$$
(10000,983,1158,4447,5492,5144,3752,1986,10436,4990).
$$

Summing the squares of the unrounded bounds yields the claimed norms.

## Appendix C. First row of the uniform tail

Use $w$ on the active arc, $Q=1-w$, $s=wQ$, $a=|w|/(|w|+|Q|)$, $v=u(s)$. Write $`C_j(a)=\sum_{k<j}h_{13,k}(a)`$ and set

$$
1000(\alpha_0,\ldots,\alpha_{13})
 =(0,0,0,3,34,400,750,930,1000,1000,1000,1000,1000,1000).
$$

For $F(s)=\sum_{n\ge32} e_nu(s)^n=s^{32}\sum_{h\ge0}J_h s^h$, the required fixed coefficients are $(J_0,\ldots,J_7)=(1,8,36,120,330,792,1716,3432)$. The normalized first-row coefficient at $j$ is

$$
b_j+\sum_{n\ge32}e_n A_{jn},\qquad
 b_j=\frac{1-\alpha_j}{\binom{13}j}
 \sum_{h=0}^j J_h(-1)^{j-h}\binom{17+j+h}{j-h},
$$

where $b_j=0$ for $j\ge8$. Indeed the unnormalized first kernel coefficient, multiplied by $w^{j+1}Q^{14-j}$, is
$\sum_{k\le j}\binom{14}k w^kQ^{14-k}-C_j(a)$ by telescoping. In the integral against $G=F(s)/(w^{32}Q)$, replace the partial binomial sum by one. The difference vanishes to order $j+1$ at zero and $G$ vanishes to order at least 31 at one. The constant $1-\alpha_j$ contributes $(1-\alpha_j)[w^j]G/Q^{14-j}$ before normalization, giving $b_j$.

For the residual term set

$$
T_j(w)=\frac{\alpha_j-C_j(a)}{\binom{13}j w^{33+j}Q^{15-j}}.
$$

On the active arc the response integral uses $T_j(w)-T_j(1-w)$, with $a$ replaced by $1-a$ in the latter term. The minus sign comes from $d(1-w)=-dw$. For any polynomial $P_j$ we can replace this difference by

$$
R_j(w)=T_j(w)-T_j(1-w)
          -(1-2w)\frac{P_j(s-.684)}{s^{32}}.
$$

Indeed the change in $2\pi i A_{jn}$ is an integral of $P_j(s-.684)u(s)^n/s^{32}$ around $\partial\Omega$. This is zero by analyticity, including at the origin since $n\ge32$. Consequently Bessel's inequality gives

```math
\sum_{n\ge32}|A_{jn}|^2\le
 V_j=\frac1\pi\int_{x_0}^{\pi}\frac{|dw/dx|}{|v'(w)|}|R_j(w)|^2\,dx.
```

The coefficient at $j=0$ is exactly one with no residual.

In [w13.cpp](../scripts/splicing/w13.cpp), the integers in row $j$ of `data0` divided by $10^{12}$ specify $P_j$ in ascending powers through degree seven. These choices were found by numerical least squares and then verified independently. For an angular mesh of width $1/2000$ starting at $.921$, the same fixed-point enclosures as in [positive.cpp](../scripts/splicing/positive.cpp) bound $|dw/dx|/(\pi|v'(w)|)$ using the tangent disk estimate. Each cumulative mass is evaluated at both endpoints of its parameter interval and is decreasing by monotone likelihood ratio. For a nonzero complex $z$, the script evaluates $z^{-m}$ by $(\bar z/|z|)^m/|z|^m$, with amplitudes and phases enclosed separately. Horner evaluation and rectangular complex interval arithmetic give a bound on $|R_j|^2$ in each box.

The sum of the checked two-sided costs, before the fixed-prefix factor, satisfies

```math
\sum_{j=1}^{13}2\exp\!\left(-\frac{(.99999(1-|b_j|))^2}{2V_j}\right)
 \le \frac{3601021466}{10^{12}} < .004.
```

The [runner](../scripts/splicing/verify.py) compiles and executes this check with assertions and overflow checks enabled.

## Appendix D. Exact bound for the cumulative difference of consecutive rows

For $k\ge 2$, $a\in[.29,.71]$, put $h_{k,j}=\pi_{k,j}^2/J_k$ with $\pi_{k,j}=\binom{k}{j}a^j(1-a)^{k-j}$, $J_k=\sum_j\pi_{k,j}^2$. Extend by zero. Set $t_j=j/k$ and

```math
z_j=\frac{\sum_{\ell < j}(h_{k-1,\ell}-h_{k,\ell})}{h_{k-1,j-1}}
 \quad(1\le j\le k),\qquad
 d(t)=a+(1-2a)t,\qquad \theta(t)=\frac{a^2(2-a-t)}{d(t)} .
```

Then

$$
\theta(t_j)\le z_j\le\theta(t_{j-1}).
$$

Indeed, let $\rho=(1-a)/a$, $\lambda=(1-a)^2J_{k-1}/J_k$.
For any trial values $f_j$ the residuals

$$
R_j=(1-t_j)^2(1-f_{j+1})+\rho^2t_j^2 f_j-\lambda
$$

satisfy

```math
\sum_{\ell < j}h_{k,\ell}R_\ell
 =\lambda h_{k-1,j-1}(z_j-f_j).
```

This follows by telescoping, since $(1-t_j)^2 h_{k,j}=\lambda h_{k-1,j}$ and $\rho^2t_j^2 h_{k,j}=\lambda h_{k-1,j-1}$. The sum over all $0\le \ell\le k$ vanishes. Thus decreasing residuals prove a lower bound, increasing residuals an upper bound.

Writing $\theta_j=\theta(t_j)$, we have

```math
(1-t_j)^2(1-\theta_j)+\rho^2t_j^2\theta_j=(1-a)^2,\qquad
 \theta_j-\theta_{j+1}=\frac{2a^2(1-a)^2}{k\,d(t_j)d(t_{j+1})}.
```

For $f_j=\theta_j$, the residuals are $(1-a)^2-\lambda+(1-t_j)^2(\theta_j-\theta_{j+1})$, decreasing because $(1-t)/d(t)$ and $(1-t)/d(t+1/k)$ decrease. For $f_j=\theta_{j-1}$ they are $(1-a)^2-\lambda+\rho^2t_j^2(\theta_{j-1}-\theta_j)$, increasing because $t/d(t)$ and $t/d(t-1/k)$ increase. Denominators are positive even on $[-1/k,1+1/k]$ in the stated parameter range.

Finally $\theta(t)-a=a(1-a)(a-t)/d(t)$ and hence $|z_j-a|\le .71(|t_j-a|+1/k)$. For $Q=1-w$, $a=|w|/S$, the normalized transition factor divided by $\pi_{k,j}/J_{k-1}$ is

$$
A=Q\left(\frac{1-t_j}{1-a}\right)^2
    +\frac{z_j-w^2}Q\left(\frac{t_j}{a}\right)^2.
$$

Its modulus is bounded by the larger endpoint value under the preceding interval. At $j=0$ the term with $z_j$ vanishes. At $t_j=a$ and $z_j=a$ the factor is $(1+a-2w)/Q$, of squared modulus $(2-(1+a)/S^2)/(1-a)$.

## Appendix E. A uniform variance bound from degree 5000 onwards

We first give an auxiliary estimate at $D=15/4$ without the multiplier. The last part of this appendix treats $D=7/2$ with the multiplier. The comparison in [Verification of positive-row bounds](#verification-of-positive-row-bounds) shows how this latter estimate covers both schedules, including the rational approximation error.

Let $b_{\ast}\in[.3773,.3777]$, write $b=b_{\ast}$, take $D=15/4$, and set $k=\lfloor bL+D-1\rfloor\ge5000$, $m=\lfloor b(L-1)+D-1\rfloor$, $`d=k-m\in\{0,1\}`$. The following estimate applies to the squared-binomial rows with all weights retained. It also holds at larger $D$ whenever $L\ge2.6k$.

**Claim.** In every column $0\le j\le k$, the squared mode norm is at most

```math
.013\,(5000/k)^{1/4}.
```

For coefficient thresholds of at least $.999$, the sum of the two-sided subgaussian bounds over the whole range $k\ge5000$ is below $10^{-9}$.

### Reduction to the active arc

On the upper half of the active arc put $r=|w|$, $y=|1-w|$, $S=r+y$, $a=r/S\le1/2$, $x=\Re w$, $I=\Im w$. With $\eta=b/(1+b)$ we have

$$
r=a^\eta,\quad S=r/a,\quad y=(1-a)S,\quad x=(1+r^2-y^2)/2.
$$

Here $a$ increases from $a_0$ at $y-r=1$ to $1/2$. In particular $`.294<a_0<.295`$, as checked below. Write

$$
c=\frac{br^2}{S(y+br)},\quad
 D_0=\frac{r^2-2cx}{\sqrt{r^2-2cx+c^2}},\quad
 \nu_0=\frac{2D_0}{(1+D_0)r^2}.
$$

Use the tangent disk estimate $|(u(w(1-w)))'|\ge\nu_0$. Set

$$
f_0(a)=\frac{|dw/da|}{\pi\nu_0(ry)^2 S^{7/2}},
 \qquad f_1(a)=\frac{f_0(a)}{(Sr)^2}.
$$

Indeed $bL-k\le -7/4$ for $d=0$ and $bL-k\le b-11/4$ for $d=1$. In the latter case use $S^b=1/r$.

Write $z=j/k$, $\pi_{k,j}=\binom{k}j a^j(1-a)^{k-j}$, $J_k=\sum_j\pi_{k,j}^2$. The normalized active-arc factor is

$$
A=\frac{\pi_{k,j}}{J_m}|G_d|,\quad
 G_0=1,\qquad G_1=(1-w)E+\frac{\alpha_j-w^2}{1-w}T,
 \quad E=\frac{(1-z)^2}{(1-a)^2},\quad T=\frac{z^2}{a^2}.
$$

By the cumulative-difference lemma, $0\le\alpha_j\le1$,

$$
\theta(z)\le\alpha_j\le\theta(z-1/k),
 \qquad \theta(t)=\frac{a^2(2-a-t)}{a+(1-2a)t}.
$$

At $j=0$ we can take $\alpha_j=\theta(0)$ since $T=0$. Let $B$ denote the analogous factor after replacing $(w,a)$ by $(1-w,1-a)$ with the same $j$. If $h=(r/y)^L$, then by the two-arc estimate and $(A+hB)^2\le(1+h)(A^2+hB^2)$ it suffices to bound

```math
V=\int_{a_0}^{1/2}f_d(a)\,[A^2+(A^2+B^2)h+B^2 h^2]\, da.
```

### Bounds used in the integral

The script [check_gaussian.py](../scripts/splicing/check_gaussian.py) certifies the following table of upper bounds.

| Range | $f_0$ | $f_1$ |
|---|---:|---:|
| $`a_0<a<.30`$ | $.0135/\sqrt{a-a_0}$ | $.0045/\sqrt{a-a_0}$ |
| $.30\le a<.35$ | $.175$ | $.059$ |
| $.35\le a\le.50$ | $.30$ | $.16$ |

For the geometric calculation, use

$$
|dw/da|=\frac{ry}{I}\sqrt{(r')^2+(y')^2-(r^2+y^2-1)r'y'/(ry)},\quad
 r'=\eta r/a,\quad y'=-y((1-\eta)/a+1/(1-a)).
$$

This follows on differentiating the two radii. Use $4I^2=(S^2-1)(1-(y-r)^2)$. For the first table row replace $I$ in the denominator by the following lower bound on $I/\sqrt{a-a_0}$ to estimate $f_d\sqrt{a-a_0}$, obtaining

$$
\frac12\sqrt{(S^2-1)(1+y-r)S\big(2+(1-\eta)(1-2a)/a\big)}.
$$

Indeed $-(y-r)'=S(2+(1-\eta)(1-2a)/a)$ is positive decreasing. The table implies $\int f_d<.1$.

For $v=a(1-a)$, Parseval gives

```math
J_m=\frac{1}{\pi}\int_0^\pi(1-4v\sin^2(t/2))^m\,dt
 \ge\frac{1}{\pi\sqrt v}\int_0^1(1-u^2)^m\,du
 \ge\frac{1}{2\sqrt{\pi(m+1)v}}.
```

Here $1/\sqrt v<\pi$ and the last step uses the beta integral and $\Gamma(m+3/2)^2\le\Gamma(m+1)\Gamma(m+2)$. For $`0<z<1`$, Stirling's inequality at the binomial mode and exponential tilting give

$$
\pi_{k,j}\le (2\pi k z(1-z))^{-1/2}e^{-2k(z-a)^2}.
$$

For clarity, the logarithmic correction $\ell_n=\log(n!)-(n+1/2)\log n+n-\frac12\log(2\pi)$ tends to zero by Stirling's formula and decreases because $(n+1/2)\log(1+1/n)>1$ by the midpoint inequality for $1/x$. Thus $\ell_k-\ell_j-\ell_{k-j}<0$. The relative entropy as a function of $z$ has second derivative $1/(z(1-z))\ge4$ and minimum zero at $a$.

For $|z-a|\le.05$ the second part of the script proves

$$
\frac{2(5001/5000)v}{z(1-z)}|G_d|^2
 \le C_d (1+u+u^2/2),\qquad u=1000(z-a)^2,\qquad C_0=2.1,\ C_1=6.1.
$$

Thus $A^2\le C_d e^{-3.8k(z-a)^2}$ there. For $|z-a|>.05$, including the two endpoints, use $\pi_{k,j}\le e^{-2k(z-a)^2}$ from tilting and $|G_d|<90$ since $E,T\le.294^{-2}$ and $`.70<r,y<1.73`$. Therefore throughout the arc, with $R=(5000/k)^{1/4}$,

$$
A^2\le C_d e^{-3.8k(z-a)^2}+3\cdot10^{-14}R.
$$

Indeed $8100\pi(k+1)e^{-.01k}<3\cdot10^{-14}R$. The same crude prefactor $8100\pi(k+1)$ bounds $B^2$ globally and gives the same negligible bound for $|z-(1-a)|>.05$.

The script uses intervals with endpoints rounded outwards to multiples of $10^{-10}$. The powers $a^\eta$ are enclosed by the powers with exponents $17/62$ and $23/84$, by integer comparisons. The geometry calculation uses intervals of width $1/20000$ for $a$. The other calculation uses width $1/1000$ in both $a$ and $z-a$. For $\alpha_j$ evaluate $\theta$ on $z-[0,1/5000]$. For $|G_1|^2$, the real and imaginary parts of $(1-w)G_1$ are

$$
(1-2x)E+\alpha_j T+(2x^2-r^2)(E-T),\qquad
 I(2x(E-T)-2E).
$$

Only the portion of each box lying on the physical arc is relevant.

### Completing the integration

On $a\ge.49$, one has $.82\le r\le y\le.87$ and $B\le6$. To see the latter when $|z-(1-a)|\le.05$, the reflected binomial ratio $\pi_{k,j}(1-a)/J_m(1-a)$ equals the active ratio in column $k-j$, hence it is at most $\sqrt{2.1}$ by the $G_0$ estimate above, which used $m+1\le k+1$. The remaining factor has modulus at most $(1+.05/.49)^2(.83+(1+.87^2)/.82)$ by the triangle inequality. Use $h\le e^{-4L(.5-a)}$, from the derivative of the log odds, and $L\ge2.6k$. Thus on this region the two terms involving $h$ contribute at most

$$
\frac{.30(6.11+36+18)}{4(2.6)k}<.00035 R.
$$

On $a<.49$ their contribution is less than $10^{-12}R$ by $h\le e^{-.104k}$ and the crude prefactor.

Write $(l_d,m_d,n_d)$ for the three numerical entries in the column of $f_d$ in the table, omitting the singular factor. Put $T_0=19000$. For $z\ge.324$, the principal Gaussian term contributes at most

```math
C_d\left(2l_d\sqrt{.006}\,e^{-T_0(.024)^2}+n_d\sqrt{\pi/T_0}\right)R
 <.01256 R.
```

Indeed on the first interval the distance is at least $.024$, and the remaining integral is bounded by the whole-line Gaussian integral. Each term at $3.8k$ is bounded by $R$ times its value at $T_0$.

For $z<.324$ the corresponding bound is

```math
C_d\left(2\sqrt2\,l_d T_0^{-1/4}+m_d\sqrt{\pi/T_0}
            +.15n_d e^{-T_0(.026)^2}\right)R
 <.01156 R.
```

For the first interval use layer integration. On $|a-z|\le t$ the integral of $(a-a_0)^{-1/2}$ is at most $2\sqrt{2t}$. This yields the displayed first term with an extra factor $\Gamma(5/4)\le1$ by log convexity. These estimates prove $V<.013R$.

Finally at most three $L$ have a given $k$. Since $.999^2/(2\cdot.013)>38.38$, the total two-sided cost is bounded by

$$
12\sum_{k\ge5000} k\exp(-38.38(k/5000)^{1/4})
 \le 12\left(5000+\frac{4\cdot5000^2}{38.38-7}\right)e^{-38.38}<10^{-9}.
$$

For this inequality use the decreasing-integrand test and then $t=(k/5000)^{1/4}$ with $t^7\le e^{7(t-1)}$.

### The *D* = 7/2 variant with multiplier 1 − 2*s*/5

The same floor schedule with $D=7/2$ and a common multiplier $1-2s/5$ on the modes has the bound

$$
V<.0204(5000/k)^{1/4}\quad(k\ge5000).
$$

The sum of the two-sided costs at thresholds at least $.999$ is below $.002$.

In the integral replace $f_d$ by $\tilde f_d=f_d S^{1/2}|1-2s/5|^2$, where $s=w(1-w)$. Indeed decreasing $D$ by $1/4$ increases the upper bound for $bL-k$ by that amount. The local estimates for $A,B$ are unchanged. Use

$$
|1-2s/5|^2=1-\tfrac45(x+r^2-2x^2)+\tfrac4{25}(ry)^2.
$$

The same script verifies the following bounds, with overlapping ranges.

| Range | $\tilde f_0$ | $\tilde f_1$ |
|---|---:|---:|
| $`a_0<a\le.35`$ | $.042/\sqrt{a-a_0}$ | $.014/\sqrt{a-a_0}$ |
| $.30\le a\le.50$ | $.54$ | $.182$ |
| $.35\le a\le.50$ | $.21$ | $.11$ |

Write $l_d,m_d,n_d$ for the three numerical entries of the relevant column as before. These satisfy $\int\tilde f_d<.1$. The terms containing $h$ on $a\ge.49$ now contribute at most $.21(6.11+36+18)/(4\cdot2.6k)<.00025R$, and on the remaining portion at most $10^{-12}R$ as before.

For $z\ge.325$, use the first and second rows of the new table on the two sides of $.30$. The Gaussian contribution is at most

```math
C_d\left(2l_d\sqrt{.006}\,e^{-T_0(.025)^2}+m_d\sqrt{\pi/T_0}\right)R<.0146R.
```

For $z<.325$, split at $.35$. By log convexity $`2\sqrt2\,\Gamma(5/4)\le2\pi^{1/4}<2.67`$. Thus the corresponding bound is

```math
C_d\left(2.67\,l_d T_0^{-1/4}+.15 n_d\,e^{-T_0(.025)^2}\right)R<.0201R.
```

Adding the bounds gives the stated variance estimate. In the final cost argument replace $38.38$ by $24.46<.999^2/(2\cdot.0204)$ to get the bound $.002$.

## Appendix F. Sharp cutoff for separately balanced finite sets at allowance one

Let $q=1-p$ and $s=pq$. Let $S$ be a nonempty finite set of initial run lengths. Suppose the deadlines on these lengths are at most

$$
L+1+r_L,\qquad r_L=\lfloor3777L/10000\rfloor,
$$

and the two outputs have equal masses on $L\in S$ for every bias. Then **$\max S\le15$**. Moreover the signed mass of either initial orientation on this event is symmetric in $p,q$. This conclusion about masses requires no symmetry of decisions.

The bound applies at $C_{\rm opt}L+1$ by the certified bracket on the slope. It is sharp even there, by the separate startup on $1\le L<16$ with allowance $12-8C_{\rm opt}<1$. In particular no separately fair startup reaching length 16 can be spliced to a separately fair tail at this allowance. This obstruction says nothing by itself against a globally fair tree allowing cancellation across the cut.

### Two representations and parity

Pad each row to its deadline and call the signed mass of the zero-initial orientation $J(p)$. Then

$$
J(p)=\sum_{L\in S}\sum_{j=0}^{r_L} z_{L,j}p^{L+j}q^{1+r_L-j},
\qquad |z_{L,j}|\le {r_L\choose j},
\qquad z_{L,j}\equiv {r_L\choose j}\pmod2.
$$

The negated one-initial signed mass gives the same representation of $J(q)$ with possibly different counts. Thus

$$
J(p)\equiv J(q)\equiv q\sum_{L\in S}p^L\pmod2.
$$

The last polynomial has degree $N=1+\max S$. In particular $d=\deg J\ge N$.

In the next two estimates let $P$ be any polynomial for which both $P(p)$ and $P(q)$ have the displayed representation with just the absolute bounds, permitting real counts. They apply to $J$ and to $A=(J(p)-J(q))/2$.

### Large degrees

Define

$$
h(z)=\tfrac12+10^{-5}\sum_{j=0}^8 a_j z^{1-2j},
\qquad
a=(102000,22730,-5855,3142,-2048,1408,-948,570,-253).
$$

For $|z|=1$, putting $x=\min(|h|,|1-h|)$ and $y=\max(|h|,|1-h|)$, we have

$$
y<2,\qquad x(x+y)^{19/50}<0.995.
$$

The function `contour` in [finite_balance.py](../scripts/splicing/finite_balance.py) verifies these inequalities by integer arithmetic. Symmetries reduce the circle to $z=(1+it)/(1-it)$ for $0\le t\le1$. At the midpoint of each of 4096 equal intervals, rational powers of $z$ and an integer square root round the distances upward. Since $|dz/dt|\le2$, add $\sum_j |a_j(1-2j)|/(4096\cdot10^5)$ to cover the whole interval, rounding up again.

Use the orientation with smaller initial modulus, observing that $x+y\ge1$. This yields

$$
|P(h(z))|\le y\sum_{L\ge1} \left[x(x+y)^{19/50}\right]^L <398.
$$

For $e=\deg P$, the coefficient of $z^e$ in this Laurent polynomial is $(51/50)^e[p^e]P$. Its modulus is at most the supremum on the unit circle by Fourier integration. As $(51/50)^{304}>398$, no integer polynomial $P$ of degree at least 304 can occur.

### Smaller degrees

Take any palindrome $(w_0,\ldots,w_{e-1})$ of positive total $W$. On the space of polynomials divisible by $pq$ define a linear functional by

```math
F(p^kq^{e-k})=(-1)^k\sum_{j=k}^{e-1}w_j\quad(1\le k < e),
\qquad F(p^kq)=0\quad(k\ge e).
```

The first list is a basis through degree $e$, and each successive element of the second adds a new degree. Palindromicity gives, by checking the first basis,

$$
F(P(p))+(-1)^eF(P(q))=(-1)^eW[p^e]P \quad (\deg P\le e).
$$

Write $F_{t,k}=F(p^kq^{t-k})$. The rule $F_{t,k}=F_{t+1,k}+F_{t+1,k+1}$ evaluates all entries, working down from degree $e$ and also up using the specified zero right edges. In particular $F_{t,k}=0$ for $k\ge e$. The two representations now give

```math
|[p^e]P|\le\sum_{L\in S,\ L < e} B_{e,L},\qquad
B_{e,L}=\frac2W\sum_{j=0}^{r_L}{r_L\choose j}|F_{L+1+r_L,L+j}|.
```

The function `leading` computes these numbers exactly. With $w$ the coefficients of

$$
(1+12z+4z^2+12z^3+z^4)(1+z)^{e-5}
$$

for $7\le e\le303$, and with $(1,2,1)$ and $(1,6,6,6,1)$ for degrees 3 and 5, their sum over *all* $`L<e`$ is below 2 throughout these ranges. It is below 1 for $54\le e\le303$.

Now $A$ is integral by parity and antisymmetric. If nonzero it has odd degree at least 3 since it vanishes at 0 and 1. Its leading coefficient is even. Indeed write an integer polynomial uniquely as $U(s)+pV(s)$ over $\mathbb Z$ by $p^2=p-s$ and the distinct leading degrees. Antisymmetry gives $2U+V=0$. The estimates contradict this even nonzero leading coefficient, so $A=0$. Thus $J=X(s)$ for $X\in\mathbb Z[s]$.

### Final finite tests

Suppose $\max S\ge16$. The estimates imply $18\le d\le52$, with $d$ even, and integer leading coefficient of modulus one. Therefore $N=d$ by reduction modulo 2. Reversing both signs if necessary, take $X_{d/2}=1$, where $X_i=[s^i]X$.

For each such degree, `EXTRA` supplies the left half of another palindromic sequence with leading zeros suppressed. The corresponding sum over all $`L<d`$ is below 1 except at $18,20,24,26,28$. For these degrees, parity determines the set $S$ from the binary coefficients of $X$ by

$$
\sum_{L\in S}p^L\equiv\sum_{i=1}^{d/2}X_i p^i(1+p)^{i-1}\pmod2.
$$

At degrees 18 and 20 we further force the top coefficients of $X$, in decreasing order, to be $(1,2)$ and $(1,2,3,3)$ respectively. Here is how to check the additional inequalities. Each listed functional in `FUNCTIONALS` gives values on $p^kq^{H-k}$ for $`1\le k<H`$, where $H=d+r_{d-1}$, with trailing zeros suppressed. Write $b_j=F(s^j)$ by padding to degree $H$. For the coefficient $X_i$ being bounded, all $b_j$ with $`1\le j<i`$ vanish. The row bounds give

$$
b_i X_i+\sum_{j>i}b_j X_j
\le \sum_{L=1}^{d-1}\sum_{j=0}^{r_L}{r_L\choose j}|F_{L+1+r_L,L+j}|.
$$

The two signs of $b_i$ give upper and lower bounds. The function `force_top` verifies that changing the asserted value by one integer step in either direction violates the respective inequality. All certificate arrays can be checked directly, regardless of how they were found.

The final sums of $B_{d,L}$ over the possible sets $S$ are as follows.

| $d$ | Number of parity patterns | Maximum |
|---|---:|---:|
| 18 | 128 | $941695/1048577$ |
| 20 | 64 | $1431113/2097152$ |
| 24 | 2048 | $13792033/16777216$ |
| 26 | 4096 | $87534745/134217728$ |
| 28 | 8192 | $444995651/536870911$ |

Each maximum is below 1, contradicting the leading coefficient. This completes the proof.

## Appendix G. The exact uniform ceiling for the first 31 lengths

For the finite event $1\le L<32$, a separately balanced assignment with deadlines $T(L)\le\lceil cL\rceil$ exists **if and only if $c>27/19$**. In particular, the infimum $27/19$ for this event is not attained at its exact ceiling. Only the upper witness can be used to bound the global problem by attaching a separately fair tail. The lower proof requires separate balance on the event.

The standalone certificate [startup32.py](../scripts/splicing/startup32.py) uses integer and rational arithmetic. Its arrays were found by numerical linear and integer optimization. Verification requires only the Python standard library.

### Upper witness

The row for $L$ in `WITNESS` gives the positive counts after the initial $0^L1$, indexed by the number of additional zeros. A row of size $r+1$ reads $r$ further tosses. Choose that many words of each weight in lexicographic order. For the other orientation, complement the input and reverse the sign.

The checker verifies the count bounds, pads all rows to horizon 32 and checks that the signed coefficients for the first orientation are invariant under reversal. This makes the signed masses of the two orientations cancel identically. The largest $(T(L)-1)/L$ in this witness is $27/19$, so every $c>27/19$ suffices.

### Lower certificate

By monotonicity it suffices to take $c=27/19$. Put $q=1-p$, $s=pq$ and $r_L=\lfloor(8L-1)/19\rfloor$. The deadlines are $L+1+r_L$ and their maximum is 45. If separate balance holds, padding every early decision gives a zero-initial signed mass

$$
J(p)=\sum_{L=1}^{31}\sum_{j=0}^{r_L} z_{L,j}p^{L+j}q^{1+r_L-j},
\quad |z_{L,j}|\le {r_L\choose j},
\quad z_{L,j}\equiv{r_L\choose j}\pmod2.
$$

The negated other orientation supplies the same representation for $J(q)$ with possibly different counts. Thus

$$
J(p)\equiv J(q)\equiv p-p^{32}\equiv s+s^2+s^4+s^8+s^{16}\pmod2.
$$

The last equality follows by telescoping $s^{2^j}=p^{2^j}+p^{2^{j+1}}$ in characteristic two.

Both

$$
X(s)=\tfrac12(J(p)+J(q)),\qquad A(p)=\tfrac12(J(p)-J(q))
$$

are integral. Indeed every integer polynomial is uniquely $U(s)+pV(s)$ with integral $U,V$, by $p^2=p-s$ and the distinct leading degrees. Symmetry forces $V=0$, and antisymmetry forces $2U+V=0$. In particular nonzero $A$ has odd degree and even leading coefficient. Each of $J,X,A$ and its reflection admits the displayed packet representation with the same absolute bounds, by averaging.

#### Bounds on the degree

For

```math
d\in\{25,27,29,31\}\cup\{32,33,\ldots,45\},
```

we verify that any of these polynomials $P$ having degree at most $d$ satisfies $|[p^d]P|<2$. Here is the test implemented in `leading`.

Take a palindromic integer sequence $w_0,\ldots,w_{d-1}$ of positive sum $W$. The table `SPLITS` supplies the left half, including the central entry for odd $d$, with initial zeros suppressed. Define a linear functional on polynomials divisible by $pq$ by

```math
F(p^k q^{d-k})=(-1)^k\sum_{j=k}^{d-1}w_j\quad(1\le k < d),
\qquad F(p^k q)=0\quad(k\ge d).
```

The first list is a basis through degree $d$, and the remaining list adds one element in each higher degree. Write $F_{t,k}=F(p^kq^{t-k})$. Then $F_{t,k}=F_{t+1,k}+F_{t+1,k+1}$ fills all lower rows and also the upper rows by working backward from the zero right edges. In particular $F_{t,k}=0$ for $k\ge d$.

On the first basis, palindromicity gives

$$
F(P(p))+(-1)^dF(P(q))=(-1)^d W[p^d]P.
$$

The absolute packet bounds give

$$
|[p^d]P|\le \frac{2}{W}\sum_{1\le L<\min(32,d)}
\sum_{j=0}^{r_L}{r_L\choose j}|F_{L+1+r_L,L+j}|<2.
$$

The final strict comparison is checked for every listed degree.

Since $J$ has degree 32 modulo two, a higher degree would have even nonzero leading coefficient. Consequently $\deg J=32$ with leading coefficient $\pm1$. Likewise $A$ has degree at most 23 if nonzero. The displayed parity now shows that $X_{16}=\pm1$ and $X_{15},X_{14},X_{13},X_{12}$ are all even, where $X_i=[s^i]X$. Reverse all signs to take $X_{16}=1$.

#### Four forced coefficients

For each $i=15,14,13,12$ the table `FUNCTIONALS` gives two functionals at horizon 45, listing $F_{45,k}$ for $1\le k<45$ with trailing zeros suppressed. Put

$$
b_j=F(s^j)=\sum_{k=0}^{45-2j}{45-2j\choose k}F_{45,j+k}.
$$

For both functionals $b_j=0$ when $`1\le j<i`$. The two signs of $b_i$ give opposite bounds from

$$
b_i X_i+\sum_{j>i}b_j X_j\le
\sum_{L=1}^{31}\sum_{k=0}^{r_L}{r_L\choose k}|F_{L+1+r_L,L+k}|.
$$

The verifier computes the exact rational endpoints. Rounded outward for display, they give the following successive intervals.

| Coefficient | Lower bound | Upper bound | Forced even value |
|---|---:|---:|---:|
| $X_{15}$ | 2.332 | 4.260 | 4 |
| $X_{14}$ | 7.228 | 8.608 | 8 |
| $X_{13}$ | 10.771 | 12.187 | 12 |
| $X_{12}$ | 14.174 | 14.767 | none |

The last interval contains no integer, a contradiction. This proves the claim even for independently chosen actions in the two orientations, with the full deadline available at each length.

## Appendix H. A separately fair tail cannot begin arbitrarily late at the critical slope

Write $b=b_{\ast}$ and $C=1+b$ for the critical parameter and slope of the capacity theorem. As there, $s=p(1-p)$, $q=1-p$, $S=|p|+|q|$ and $H(p)=|p|S^b$. Let $\Omega$ denote the image under $s$ of the region $\min(H(p),H(q))<1$. Write $u:\Omega\to\mathbb D$ for the conformal bijection with $u(0)=0$ and $u'(0)=1$, and put $\psi=u^{-1}$.

**Theorem.** Suppose the two signs have equal unconditional mass on the event $L\ge N$ at every real bias, and assume the deadline $T(L)\le CL+D$ for all $L\ge N$. For $N\ge100$ we have

$$
\frac N{25000}\le\log(1536 N^2)+(D-1)_+\log 3 .
$$

In particular, a globally fair rule with $D\le1$ cannot balance $`L<N`$ separately at any cutoff $N\ge900000$. At a power-of-two cutoff this excludes every $N\ge 2^{20}$. No symmetry or common horizon is assumed. This argument uses only the tail. Appendix F gives a much stronger cutoff when the finite part must balance too.

### A certified point with *H*(*p*) < |*u*(*s*)|

Take $p_0=-2/5$, $s_0=-14/25$ and $z_0=u(s_0)$. We first show

$$
H(p_0)<999/2000,\qquad 1/2<|z_0|<51/100 .
$$

Let $P$ be the monic degree-64 polynomial given by the UPPER list in the repository's [capacity_threshold_pass.py](../scripts/capacity_threshold_pass.py). The new test in [check_late_tail.py](../scripts/splicing/check_late_tail.py) applies this polynomial at the *lower* parameter $a=3773/10000$. Its 64 roots are strictly inside $K_a$, and

$$
|P(t)|>19/20\quad(t\in\partial K_a).
$$

The test uses the same outward-rounded rational arc boxes, exact monotone endpoint comparisons and strict interior root test as the degree-64 certificates. The 9824 intervals have maximum depth 22 and the certified lower bound on squared modulus is $1091055797836929739836498/2^{80}$. The maximum principle gives $|1/P|\le20/19$ throughout the exterior of $K_a$. Since $`a<b`$, $\Omega\subset\Omega_a$. Thus $(19/20)/P(1/\psi(z))$ is analytic in the disk, bounded by one, and has a zero of order 64 at zero. By Schwarz's lemma

$$
h(z)=\frac{19/20}{z^{64}P(1/\psi(z))},\qquad |h|\le1,\qquad h(0)=19/20 .
$$

The disk of radius $0.68$ lies in $\Omega$ by the radial estimate in Appendix B of the capacity manuscript. Hence $|z_0|\le 14/17$ by Schwarz's lemma on that disk. Schwarz–Pick gives $|h(z_0)|\ge (19/20-14/17)/(1-(19/20)(14/17))>1/2$. The exact tests

$$
\frac{19/20}{(1/2)(51/100)^{64}}< |P(-25/14)| <
 \frac{19/20}{(1/2)^{64}},\qquad
 (2/5)^{10000}(9/5)^{3777}<(999/2000)^{10000}
$$

now prove the two claimed point estimates since $b<3777/10000$.

Set $\delta=10^{-5}$. For $|z-z_0|\le\delta$ one has $|\psi(z)-s_0|\le5\delta$ by Cauchy's derivative estimate, using $|\psi|<2$ and $|z|<0.52$. Choose the root $p$ with $\Re p\le1/2$. Since $\Re\sqrt{1-4\psi(z)}>1.79$ for the principal square root, $|1-p-p_0|>1.7$, hence $|p-p_0|\le 5\delta/1.7 < 3\delta$. On this patch $S<2$ and

$$
H(p)\le H(p_0)+3|p-p_0|<999/2000+9\delta .
$$

Indeed $S^b\le2$, the derivative of $S^b$ with respect to $S$ is at most one, and $|S-S(p_0)|\le2|p-p_0|$. Consequently

$$
\frac{H(p)}{|z|}\le \frac{999/2000+9\delta}{1/2-\delta}<1249/1250.
$$

### Applying the tail bound to a normalized analytic function

A deterministic rule cannot stop on a constant prefix occurring before the change on some input with $L\ge N$. Otherwise the rule would be constant on the tail in the limit of a bias tending to the corresponding deterministic source, violating the balance assumption. After padding to the prescribed horizons, write $Z_L(p)$ and $Y_L(q)$ for the two signed orientation masses on length $L$. On $H(p)<1$ we have

$$
|Z_L(p)|,\ |Y_L(p)|\le |q|H(p)^L S^{D-1}.
$$

Let $f(p)$ be the analytic continuation formed by gluing $\sum_{L\ge N}Z_L(p)$ and $-\sum_{L\ge N}Y_L(q)$. The proof in Section 3 of the capacity manuscript applies without change because the tail itself is balanced. In the germ at $p=0$ each of $f(p)$ and $f(q)$ vanishes to order $N$ with leading coefficient $+1$ or $-1$. Indeed only the first row and the unique suffix containing no more symbols like the initial one contribute to that coefficient. Choose one of the symmetric functions

$$
F(s)=f(p)+f(q),\qquad F(s)=(2p-1)(f(p)-f(q))
$$

whose leading coefficient at $s^N$ has modulus two. Both are holomorphic on $\Omega$ by symmetry. Thus $g(z)=F(\psi(z))/z^N$ is holomorphic in the disk with $|g(0)|=2$. Choosing $|p|\le |q|$ gives $|p|<1$, $|q|<2$, $S<3$ and $|2p-1|<3$. Write $B=3^{(D-1)_+}$. Then

$$
|g(z)|\le \frac{12B}{1-H(p)}\left(\frac{H(p)}{|z|}\right)^N.
$$

In particular on the above patch $|g(z)|\le24B\exp(-N/1250)$.

On $|z|=R=1-1/N$, Koebe's one-quarter and distortion theorems for the normalized univalent map $\psi$ give

$$
\mathrm{dist}(\psi(z),\partial\Omega)
 \ \ge\ \frac{1-R^2}{4}|\psi'(z)|
 \ \ge\ \frac{(1-R)^2}{4(1+R)^2}
 \ \ge\ \frac1{16N^2}.
$$

Write $r_{\partial}\le2$ for the boundary radius of $\Omega$ on the ray through $s=\psi(z)$. By the radial logarithmic growth estimate in Section 2 of the manuscript, $H(p)\le (|s|/r_{\partial})^{1/2}$. Therefore $1-H(p)\ge(r_{\partial}-|s|)/(2r_{\partial})\ge1/(64N^2)$. Since $R^{-N}\le4$ for $N\ge2$, we have $|g(z)|\le M=3072N^2 B$ on the outer circle.

### The two-constants estimate

On $`|z|<R`$ outside the patch, the harmonic function

$$
w(z)=\frac{\log\left|(z-z_0)/(R-z\overline{z_0}/R)\right|}{\log(\delta/2)}
$$

is zero on the outer circle and between zero and one on the patch boundary. The upper bound there follows from $|R-z\overline{z_0}/R|\le2$. Also $w(0)\ge1/20$ since $(51/99)^{20}<\delta/2$. Apply the subharmonic maximum principle to $\log|g|-\log M+(N/1250)w$. On both boundary circles this is nonpositive, so $\log2\le\log M-N/25000$ as claimed. Finally $e^{36}>1536\cdot900000^2$ by a finite Taylor sum, and $N/25000-2\log N$ increases for $N>50000$, giving the numerical cutoff.

The corresponding conclusion for two competing continuations is also useful. Two globally fair rules with $D\le1$ that agree for all lengths below $N$ must have the same signs at the all-unlike suffix in each orientation at length $N$ whenever $N\ge900000$. Subtract their signed masses and divide by two. Any differing such sign gives leading coefficient of modulus at least one in at least one symmetric function. The proof now uses $\log1$ instead of $\log2$ and the inequality $e^{36}>3072\cdot900000^2$ still holds.
