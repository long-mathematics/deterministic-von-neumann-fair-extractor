# Affine optimality over all deterministic rules and a gap for finite groups

Companion research note · Christopher D. Long · December 10, 2026

Model-assisted draft for independent review

Let the input be iid binary with unknown probability $p\in(0,1)$ of zero and $q=1-p$. A deterministic stopping rule is independent of $p$, uses no auxiliary randomness, produces an exactly fair bit for every bias and terminates on every nonconstant sequence. Let $L$ be the initial run length. Write $T(L)$ for the worst total number of symbols read over both initial symbols and all continuations with this run length.

The [unrestricted affine manuscript](global-affine-constant.tex) and [threshold geometry](capacity-threshold-pass.md) determine the infimum $C_{\rm opt}$ of the coefficients for which $T(L)\le CL+D$ for every $L$, with a finite constant $D$ independent of $L$, the bias and the input. This note studies two further questions.

* **Can one rule attain the optimal limsup?** Section 3 constructs one with $T(L)\le C_{\rm opt}L+O(\log(L+1))$. The [capacity manuscript](../logarithmic_capacity_fair_extraction.pdf) strengthens this to a logarithmic saving.
* **Can finite groups attain the same efficiency if each must balance separately?** Section 2 proves a uniform gap, even for groups of unbounded finite size and nonconsecutive lengths. The obstruction uses the capacity of the closure of the domain in the $s$-plane. The unrestricted problem uses capacity after inversion.

Section 1 gives a convergent sequence of scalar equations for the optimum. The [guide to classical potential theory](potential-theory.md) explains the ingredients and gives references.

## 1. Baseline and scope of the lower bound

Set $S(p)=|p|+|1-p|$, $s=p(1-p)$ and

```math
D_{0,b}=\{p: |p|S(p)^b<1\},\qquad D_b=D_{0,b}\cup(1-D_{0,b}),\qquad
\Omega_b=\{p(1-p):p\in D_b\}.
```

Thus $K_b$ is the complement in the Riemann sphere of the image of $\Omega_b$ under inversion, with $0$ included in $K_b$. Write $b_{\ast}$ for the unique root of $`\mathrm{cap}\,K_b=1`$, equivalently $r(\Omega_b,0)=1$ for the conformal radius. Put $C_{\rm opt}=1+b_{\ast}$. The rigorous bracket is $`1.3773<C_{\rm opt}<1.3777`$, and the [floating-point estimate](numerical-capacity.md) is approximately $1.37752463$.

The lower test uses no hypothesis on the form of the algorithm. A constant prefix cannot be terminal, because its probability can be arbitrarily close to one. For any fixed finite $L$, compactness of the family of sequences of that run length gives a finite worst-case stopping time. Pad shorter decisions to this time. The zero-initial signed probability on that level is a sum of signed cylinder monomials with a common factor $p^Lq$. Its tail polynomial is bounded in modulus by $S(p)^{T(L)-L-1}$. This is true even for adaptive decisions that depend on every observed bit. The analytic continuation and integer-series argument of the affine manuscript therefore applies to every such rule.

In particular, every rule has $\limsup T(L)/L\ge C_{\rm opt}$. A smaller limsup gives an affine bound with a smaller coefficient by absorbing the finite prefix in $D$. Every larger coefficient is achievable. These two statements alone would not justify existence of one rule attaining the lowest limsup.

### A convergent equation and decreasing approximations to the root

For ordinary planar area measure on $\Omega_b$, let $P_{j,b}$ be the orthonormal polynomials of degree $j$ with positive leading coefficients. Put

```math
H_n(b)=\pi\sum_{j=0}^n |P_{j,b}(0)|^2
=\pi\max_{\deg Q\le n,\ Q\ne0}\frac{|Q(0)|^2}{\int_{\Omega_b}|Q|^2\,dA}.
```

The equality is finite-dimensional Cauchy–Schwarz with equality for the reproducing kernel. The limit is $\mathrm{cap}(K_b)^2$ by the [Bergman kernel formula, §2.4.1, (2.4.7)](https://www.mas.ucy.ac.cy/nickp/lectncm.pdf#page=54). On mapping to the disk by the inverse Riemann map, the area-norm isometry multiplies by its derivative, and the squared norm of evaluation at zero in the disk is $1/\pi$. Polynomials are dense since one can first dilate toward zero (continuous in area norm, by extending by zero and using continuity of dilations in $L^2$), then approximate uniformly on the compact closure by Runge's theorem. The domains are star-shaped Jordan domains with positive continuous radial functions.

For each $n$, $H_n$ is continuous by continuity of its finite moment matrix and strict positive definiteness. It increases strictly with $b$. Use the maximizing polynomial for the larger domain on the strictly smaller domain. At $b=0$ the limit is below one. As $b\to\infty$ already $H_0(b)=\pi/|\Omega_b|\to\infty$. Indeed the domains shrink to a subset of $[0,1/4]$ since $S>1$ off the preimage of that segment. Thus $H_n(b_n)=1$ defines a unique $b_n$. The $b_n$ decrease weakly to $b_{\ast}$. They are bounded below by $b_{\ast}$, and for each $b>b_{\ast}$ one eventually has $H_n(b)>1$. In particular, an exact convergent representation is

$$
C_{\rm opt}=1+\lim_{n\to\infty}b_n
=1+b_0-\sum_{n=0}^{\infty}(b_n-b_{n+1}).
$$

This representation still requires finite-dimensional root finding and does not give a convergence rate. The first truncation is the area equation. It also provides a lower bound for separately balanced finite groups in Section 2.

## 2. A uniform gap for every separately balanced finite grouping

**Proposition.** Let $\beta$ be the unique root of $\mathrm{cap}(\overline{\Omega_\beta})=1$, and let $b_0$ be the zeroth truncation root from Section 1, so $|\Omega_{b_0}|=\pi$. Suppose a single rule is separately fair on nonempty finite sets $A$ of run lengths with arbitrarily large $\min A$. Then

$$
\limsup_{L\to\infty}\frac{T(L)}{L}\ \ge\ 1+\beta\ \ge\ 1+b_0\ >\ \frac{13}{9}.
$$

Separate fairness means equality of the two output masses on $`\{L\in A\}`$ for every bias. The hypothesis holds for every partition into separately balanced finite groups of dyadic blocks, regardless of cardinality, adjacency or growth. A partition used only to organize the algorithm allows global cancellation and need not satisfy the hypothesis. We make no claim that $1+\beta$ is sharp.

**Proof.** For a finite group let $J_A(p)$ denote the signed zero-initial probability. It is an integer polynomial and

$$
J_A(p)\equiv (1-p)\sum_{L\in A}p^L\pmod 2.
$$

Its lowest indicated coefficient is odd. Thus $P_A(s)=J_A(p)J_A(1-p)$ is a nonzero element of $\mathbb Z[s]$, by symmetry in the two roots of $X^2-X+s=0$.

Suppose $T(L)\le (1+b)L+D$. For a compact $E\subset\Omega_b$, put $\rho=\max_{pq\in E}\min(|p|,|q|)S(p)^b<1$. Separate fairness is a polynomial identity, so $J_A(p)$ also equals the negative of the one-initial signed mass. Use whichever orientation has smaller modulus, and use the same argument at $1-p$. Uniformly in the finite set $A$,

```math
\|P_A\|_E\le \left(B_E\sum_{L\ge\min A}\rho^L\right)^2\longrightarrow 0
```

along a sequence with $\min A\to\infty$. Here $B_E$ absorbs the change symbol and bounded additive allowance on the compact preimage. This is impossible if $\mathrm{cap}(E)\ge1$. Every nonzero integer polynomial $P$ of degree $d$ satisfies $`\|P\|_E\ge|\mathrm{lc}\,P|\mathrm{cap}(E)^d\ge1`$. For the filled Jordan compacta used below this follows by taking the leading Laurent coefficient after composing with the exterior map from the exterior disk.

To identify the strongest bound from these compact subsets, set $c_s(b)=\mathrm{cap}(\overline{\Omega_b})$. The [radial description](capacity-threshold-pass.md#1-a-radial-description) gives positive continuous radii that decrease strictly in $b$. Comparing their ratios uniformly in angle and using monotonicity and homogeneity of capacity shows that $c_s$ is continuous and strictly decreasing. As $b\to\infty$ the nested closures intersect in $[0,1/4]$, so eventually the entire closure lies in $|s|<1/2$ by compactness. In the other direction, [Pólya's area inequality](https://kjpearce100.github.io/mathwebsite/papers/bps.pdf) gives

$$
c_s(b)^2\ge |\Omega_b|/\pi.
$$

In particular $c_s(b_0)\ge1$, proving existence and uniqueness of $\beta$ and the bound $\beta\ge b_0$. For every $0\le b<\beta$ a small contraction $E=(1-\delta)\overline{\Omega_b}$ lies inside $\Omega_b$ and still has capacity greater than one. Thus no affine deadline at that $b$ is possible. A limsup below $1+\beta$ would give just such a deadline by absorbing finitely many exceptions into $D$.

It remains to certify $b_0>4/9$. Since $|\Omega_b|$ decreases strictly, it suffices to exhibit a subset of $\Omega_{4/9}$ of area greater than $\pi$.

### Exact sector certificate

Write $s=r e^{i\theta}$, $x=\min(|p|,|q|)$ and $y=\max(|p|,|q|)$. Then

$$
xy=r,\quad A=x^2+y^2=(1+|1-4s|)/2,\qquad
x=(\sqrt{A+2r}-\sqrt{A-2r})/2.
$$

At fixed radius in the upper half-plane $A$ increases with $\theta$, so $x$ decreases. The condition $xS^{4/9}<1$ is exactly

$$
x^5(x^2+r)^4<1.
$$

It is easiest to violate at the left endpoint of an angular sector. Along each fixed ray the original function $xS^b$ is increasing in $r$ by the radial lemma in the threshold note. Hence checking the outer left corner of each sector suffices.

The [integer checker](../scripts/check_finite_group_gap.py) divides the upper half-plane into $N=1024$ sectors of angle $\pi/N$ and reflects them across the real axis. It selects rational radii $R_j/M$ with $M=10^{10}$ and proves the strict inequality at every outer left corner. The squared radii give the exact area of the sector union $E$.

$$
\frac{|E|}{\pi}=\frac{\sum_j R_j^2}{NM^2}
=\frac{102441874513137475219785}{102400000000000000000000}>1.
$$

All rounding directions are explicit. Half angles with integer square roots enclose the scaled cosine. Its upper bound gives a lower bound for $A$, also bounded below by $2r$. The displayed difference of square roots decreases with $A$, so rounding the first radical up and the second down gives an upper bound for $x$. Integer powers finish the test. The search need not find the largest radii. Each chosen radius is verified directly. Run `python3 scripts/check_finite_group_gap.py` from the repository root. This proves the proposition.

There is also a qualitative proof without computation. If $\psi:\mathbb D\to\Omega_{b_{\ast}}$ is normalized at zero, then $\psi'(0)=1$, and $\psi$ is not the identity because the positive radial endpoint is $2^{-2b_{\ast}/(1+b_{\ast})}<1$. The area of $`\psi(\{|z|\le r\})`$ is $\pi\sum_{n\ge1}n|\psi_n|^2r^{2n}>\pi$ for $r<1$ sufficiently close to one. This produces a strict gap above $C_{\rm opt}$ even without the explicit sector certificate.

## 3. A single rule attaining the optimal limiting ratio

**Theorem (one fair bit).** There is one deterministic fair rule with

$$
T(L)\le C_{\rm opt}L+O(\log(L+1)).
$$

In particular the minimum, over algorithms, of the limsup ratio is $C_{\rm opt}$. The [capacity manuscript](../logarithmic_capacity_fair_extraction.pdf) proves bounded excess by a different choice of contour factors and Taylor digits.

Here and below put $b=b_{\ast}$, $D_0=D_{0,b}$, $D=D_b$, $\Omega=\Omega_b$. The proof adapts the real Bernstein decomposition and integer kernel rounding of the [affine manuscript](global-affine-constant.tex). The crucial difference is that the new target need not extend through the critical boundary. A fixed interior contour defines the identity. We deform only an analytically continued part of its integrand to estimate individual rows.

### 3.1. Triangular interpolation at conformal radius one

Let $u:\Omega\to\mathbb D$ be the normalized conformal bijection satisfying $u(0)=0$, $u'(0)=1$. It has real Taylor coefficients by symmetry. Fix $N=16$ and let $p_0(s)$ denote the inverse germ of $s=p(1-p)$ at $p=0$, with integral coefficients by $p_0=s+p_0^2$. Construct

$$
F_0(s)=\sum_{n\ge N}e_n u(s)^n,\qquad e_N=1,\qquad |e_n|\le 2,
$$

with **integral Taylor coefficients in $s$** and $F_0\equiv p_0^N\bmod 2$ at zero. The digits $e_n$ themselves need not be integral. At step $n>N$, calculate the contribution of the earlier terms to degree $n$ within $1/10$. Take the integer of required parity nearest the rational approximation, and subtract the true earlier contribution to define $e_n$. This works because $u(s)^n=s^n+O(s^{n+1})$. The resulting series is holomorphic in $\Omega$ with $|F_0|\le 2/(1-|u|)$.

Set

$$
F(s)=(1-2s)^A F_0(s),\qquad
G(p)=\frac{F(pq)}{p^Nq}=q^{N-1}\frac{F(pq)}{(pq)^N}.
$$

Then $G$ is holomorphic on $D$, $G(0)=1$, $G(1)=0$, with integral Taylor coefficients at zero and $G\equiv1/q\bmod2$. Choose an integer $A$ so that $G'(0)<-16$ and $|G(p)|<1$ for real $`0<p\le1`$. Increasing $A$ subtracts two from the derivative each time. Once the claim holds near the endpoints, further damping preserves it there and gives it on the remaining compact interval. No positivity of the digits is required.

### 3.2. An interior contour and its analytic collar

Write $H(w)=|w|S(w)^b$. The polar curve $H(w)=1$ has strictly positive radial derivative away from the foci because $S$ is nondecreasing on rays from zero by convexity. It is real analytic off $w=1$. Near the positive real ray it lies strictly in $|1-w|<|w|$. Replace a short arc there by the polar graph $H(w)=1+\eta(\arg w)$ with a small, even, nonnegative, piecewise smooth bump positive at zero and supported on that arc. By continuity the replacement lies compactly in $1-D_0$. The resulting reference curve encloses $[0,1]$. On it $S\ge\sigma_0>1$.

The rest of the curve is a compact real-analytic arc $w=w(x)$, parametrized by increasing polar angle on an interval $I$ of length less than $2\pi$. It extends holomorphically to a strip around $I$ with nonzero derivative. The active part, where $|w|\le|1-w|$, lies strictly away from the ends. Choose a symmetric piecewise smooth cutoff $\chi$ equal to one on a neighborhood of the active part, vanishing near the ends, with transitions compactly inside $1-D_0$. For small $t>0$ replace the analytic arc by

$$
w(x+\mathrm{i} t\chi(x)),\qquad x\in I.
$$

The displacement is inward since the arc is positively oriented. Call the resulting loop $\Gamma_t$. It encloses $[0,1]$ and is compactly inside $D$. Its interior also lies in $D$. The inward part is inside $D_0$, and the small outward addition is in $1-D_0$. Equivalently, $D$ is simply connected since the two star-shaped orientation domains have a star-shaped nonempty overlap. The loops are Jordan for sufficiently small $t$ by the local analytic collar and compactness.

On the reference curve use

```math
\lambda(w)=\frac{(1-w)\overline w}{|1-w|\,|w|},\quad
h_w(p)=1-p+\lambda(w)p,\quad \ell_w(p)=h_w(p)/h_w(w).
```

On the analytic arc **continue $\lambda(w(x))$ holomorphically in $x$** into the strip. This is possible by real analyticity away from the foci, with compatible germs on overlaps. Use that continuation on the displaced arc. Reapplying complex conjugation at the displaced point would destroy holomorphic dependence on the parameter. Keep the original formula on the fixed bump. On the reference arc $|h_w(w)|=S(w)$ and $|\lambda|=1$. Hence uniformly on the displaced arc

```math
|w(x+\mathrm{i} t\chi)|^{-1}\le |w(x)|^{-1} e^{O(t)},\qquad
\|\ell_{w(x+\mathrm{i} t\chi)}\|_1\le S(w(x))^{-1} e^{O(t)}.
```

For a polynomial $W$ of degree at most $r$, we use the normalized Bernstein coefficient norm

```math
W(p)=\sum_{j=0}^r u_j p^j q^{r-j},\qquad
\|W\|_r=\max_{0\le j\le r}\frac{|u_j|}{\binom rj}.
```

On the fixed bump the second bound is exactly $1/S$. In particular the denominator stays separated from zero, the lengths of the loops are bounded, and $`\|\ell_w\|_1`$ is uniformly less than one for all sufficiently small $t$.

On the whole loop $|G(w)|=O(1/t)$. To see this on the active arc, apply Schwarz–Pick to the bounded map $w\mapsto u(w(1-w))$ on interior tangent disks of $D_0$ with a common small radius. Such disks exist uniformly on this compact smooth arc by the analytic collar (or the bounded second derivatives of local defining graphs). Their centers form a compact subset of $D_0$, where the map has modulus at most some $a<1$. Where $\chi=1$, the inward shift is along the inward normal to first order, of length $t|w'(x)|+O(t^2)$, with $|w'|$ bounded below. In the normalized tangent disk its modulus relative to the center is at most $1-ct$. Schwarz–Pick gives an image modulus at most $(a+1-ct)/(1+a(1-ct))\le1-c't$. The other pieces stay compactly in $D$. All prefactors in $G$ are bounded on this collar.

### 3.3. The logarithmic row budget

Choose $1<\sigma<\sigma_0$, an integer $\kappa$ with $\kappa\log\sigma>3$, and an integer $I_0>10\kappa$. Put $k_0=0$. For $i\ge1$ take the floor of a rational approximation within $1/20$ to

$$
b i+\kappa\log(1+i/I_0).
$$

Call this $k_i$. Successive differences are zero or one. Before approximation each increment lies between $0.37$ and $0.48$. Put $r_i=M+k_i$. Fix a sufficiently small $t_0>0$, and on the **same** loop $\Gamma_{t_0}$ for all rows put

```math
B_0=1,\quad B_{i+1}=(p/w)^{i+1}\ell_w(p)^{r_i},\qquad
W_i(p)=\frac1{2\pi\mathrm{i}}\int_{\Gamma_{t_0}}G(w)\frac{B_i-B_{i+1}}{p^i(w-p)}\,dw .
```

Each divided difference is a polynomial of degree at most $r_i$ by cancellation at $p=w$. The symmetry gives real coefficients. Telescoping on this fixed loop gives $G=\sum_{i\ge0}p^iW_i$ as germs at zero, since the remainder is geometrically small for $|p|$ sufficiently small. Only a germ is needed here.

For $i\ge1$ the kernel factors as

```math
w^{-i}\ell_w(p)^{r_{i-1}}\,
\frac{1-(p/w)\ell_w(p)^{k_i-k_{i-1}}}{w-p}.
```

The last polynomial has uniformly bounded norm at degree zero or one. We may now estimate each integral on $\Gamma_{t_i}$ for $t_i=c/(M+i)$, $`0<c<t_0`$, without changing its value. Indeed, after cancellation every coefficient on the moving arc is holomorphic in the collar parameter between the two paths, including the factor $w'$ in the differential. Both displaced paths agree near their ends. The fixed bump is unchanged. The intervening strip over the active arc stays on the interior side of the boundary. This is why the analytic continuation of the phase in Section 3.2 was essential.

Multiplication of polynomials is submultiplicative for the normalized Bernstein norm at the sum of their degrees, by Vandermonde's identity. The growth bound on $G$ and the phase estimates yield

```math
\begin{aligned}
\|W_i\|_{r_i}
&\le C(M+i)\max_{\rm reference}
        |w|^{-i} S(w)^{-r_{i-1}}\exp(C'(i+r_{i-1})t_i)\\
&\le C''(M+i)\sigma^{-M}(1+i/I_0)^{-\kappa\log\sigma}.
\end{aligned}
```

Here $|w|S(w)^b\ge1$ on the reference curve, $r_{i-1}-bi=M+\kappa\log(1+i/I_0)+O(1)$, and the exponential loss is bounded since $k_i\le i$. All constants are independent of $i,M$. Thus for large $M$ every positive row has norm below $1/8$.

For the first row use the original fixed loop. We have $W_0(0)=1$, and $G-W_0$ is the Cauchy integral with the extra factor $(p/w)\ell_w(p)^M$. Since $`\|\ell_w\|_1<1`$ uniformly there, this tends to zero geometrically on a small complex neighborhood of the real interval $[0,1]$ by the bound $`|\ell_w(p)|\le S(p)\|\ell_w\|_1`$. This also gives derivative convergence. Hence for large $M$, $W_0'(0)<-12$, $|W_0(1)|<1/8$, and $|W_0(p)|<1$ on $`0<p\le1`$ by derivative control near zero and a compactness margin elsewhere.

### 3.4. Integral realization

Elevate all rows to degrees $R_i=R+k_i$ with $R\ge M$ large. Degree elevation cannot increase normalized norm. For row zero write $W_0(p)=\sum a_h p^h$. Its normalized coefficient at weight $j$ and degree $R$ is $\sum_h a_h (j)_h/(R)_h$ with falling factorials. These converge uniformly to $W_0(j/R)$, and near zero equal $1+W_0'(0)j/R+O((j/R)^2)$. Since $\binom Rj\ge R$ for interior weights, the resulting unnormalized coefficients lie more than eight below their absolute capacities for all sufficiently large $R$. The positive rows have the same reserve. All upper boundaries have modulus below $1/8$. All lower boundaries except the first do also.

For clarity, here is the integer step. Columns are $v_{i,j}=p^{i+j}q^{R_i-j}$. The all-positive binomial array represents $1/q$. Its discrepancy from $G$ is even coefficientwise. Adjusting the columns $v_{i,0}=p^i+O(p^{i+1})$ successively by even integers gives a formally correct integral array $c$ with the desired parities. If $u_{i,j}$ are the real coefficients, then $c-u=\sum\gamma_{i,j}K_{i,j}$, where $i\ge0$, $1\le j\le R_i$ and $K_{i,j}$ is the parent minus its children in

```math
v_{i,j}=\sum_{h=0}^{d_i}\binom{d_i}h v_{i+1,j-1+h},\qquad
d_i=1+R_{i+1}-R_i\in\{1,2\}.
```

Eliminate the nonlower columns in row order. The lower entry vanishes at each step by the first unaccounted formal coefficient. The elimination is locally finite both by row and by power of $p$.

In the following choices, “nearest” and “smallest” refer to rounding certified rational approximations as described below. Replace each $\gamma$ by a residual $\Delta\in\gamma+2\mathbb Z$. For $j=1$ choose it so $u_{i+1,0}-\Delta_{i,1}$ is the nearest sign to $u_{i+1,0}$. At $j=R_i$ choose it so $u_{i,R_i}+\Delta_{i,R_i}-\Delta_{i-1,R_{i-1}}$ is the nearest sign to $u_{i,R_i}-\Delta_{i-1,R_{i-1}}$, with predecessor zero initially. The boundary equations for $c-u$ and odd boundary parity ensure the correct cosets. The two choices are distinct because $R_i\ge2$. At other sites use the smallest absolute residual. All decisions can be made using rational approximations within $1/100$ of the number being rounded, so residuals have magnitude at most $1.1$ by induction. Thus $u+\sum\Delta K$ has correct integer parity and the same formal target, with changes at interior coordinates at most $1.1(1+2^2)=5.5$. Its entries are computed as $c+\sum(\Delta-\gamma)K$ using exact integer shifts. No real equality decision is needed.

For $L=N+i$, after the change read $R_i$ symbols, and assign signs within each Hamming class to realize these integer coefficients. Complement the sign for the opposite initial orientation. The packet bounds imply compact convergence on $D_0$. The extra factor from the logarithmic overhead is polynomial in $i$ on compact sets and is dominated by geometric decay. Thus the germ identity yields zero-initial signed mass $p^NqG(p)=F(pq)$ on the real bias interval. The opposite mass is $-F(qp)$. For $`L<N`$, split the nonconstant words at horizon $N$ equally within each Hamming class. Each such class has even size since $(1+X)^{16}\equiv1+X^{16}\pmod2$. The entire rule is fair and its tail has

$$
T(N+i)=N+i+1+R+k_i=C_{\rm opt}(N+i)+O(\log(i+2)).
$$

This proves the claimed limiting ratio, subject to the algorithmic details below.

### 3.5. Why the rule can be taken algorithmic

The proof gives an algorithm without a running-time estimate. Sufficiently large fixed integer bounds and sufficiently small rational collar widths can be fixed once for the rule. Only finitely many such choices are needed.

* The parameter $b_{\ast}$ is computable. Dovetail strict rational monic polynomial tests from the affine manuscript on rational parameters below and above the crossing until the bracket is arbitrarily narrow. For rational exponents the membership and strict inequalities are real algebraic decisions. Continuity, strict monotonicity, the polynomial approximation arguments on both sides, and rational approximation with strict slack ensure termination. The rounded degree profile above requires only approximations.
* Write $\psi=u^{-1}$. For rational $\epsilon>0$ enumerate rational real-coefficient polynomials $V$ with $V(0)=0$, $V'(0)>1-\epsilon$ and $V(\overline{\mathbb D})\subset\Omega_{b'}$ for some rational $b'>b_{\ast}$ certified as above. Such $V$ exist by approximating $\psi(rz)$ for $r<1$ near one and using compact inclusion. The map $g=u\circ V$ fixes zero and has derivative between $1-\epsilon$ and one. Parseval gives $\sum_{n\ge2}|g_n|^2\le2\epsilon$ for $\epsilon<1$. For $|z|\le r<1$, Cauchy–Schwarz therefore gives $`|g(z)-z|\le\epsilon r+\sqrt{2\epsilon}\,r^2/\sqrt{1-r^2}`$. As $|\psi|<2$ (the smaller root has modulus below one and the larger below two), Cauchy estimates applied to $V=\psi\circ g$ give effective approximations of $\psi$ there. Coefficients of $u$ follow by formal inversion. Its values at interior points are computable by inverting $\psi$. Search rational disks compactly inside the unit disk, of arbitrarily small diameter, on whose boundary $\psi(z)-s$ is certified nonzero with winding number one. Univalence and continuity guarantee success. On any fixed computable compact subset of $\Omega$ we have a uniform strict bound $|u|<1$, found by finite coverings, giving geometric remainders for $F_0$.
* The polar arc is computable by monotone radial solution. Its local analytic continuation can be computed by the implicit function theorem. In polar angle $x$ and radius $r$ use $r(r+\sqrt{1-2r\cos x+r^2})^b=1$ with branches continued from positive real values. The radial derivative is positive on the real arc. On a sufficiently narrow fixed strip the branch is isolated by overlapping disks, and ordinary power series or certified root isolation compute it there. Likewise use $\lambda=(1-r e^{ix})e^{-ix}/\sqrt{1-2r\cos x+r^2}$ on that arc. The fixed bump and cutoff may be piecewise linear in angle with computable endpoints and rational heights. Take symmetric choices. Consequently the one fixed interior loop used for the coefficients consists of finitely many computable smooth pieces, with integrands computable uniformly on them. Quadrature with refining enclosures gives any required accuracy. The varying contours are only a proof device for estimates.
* At any finite row, the triangular digits determining the Taylor data and the finitely many required integrals can therefore be evaluated to the stated precisions. For boundary choices the shift $\Delta-\gamma$ can be calculated from the chosen sign, the integral preimage and any predecessor shift. Interior shifts are chosen by rounding a rational approximation. All operations determining an output terminate for fixed finite $L$.

### Interpretation

The universal lower bound, combined with this single-rule construction, identifies the optimum of the limsup objective. The [capacity manuscript](../logarithmic_capacity_fair_extraction.pdf) proves the bounded-additive-constant endpoint and a negative logarithmic correction. The [splicing note](critical-splicing.md#results) proves that one rule meets every uniform ceiling with coefficient $c>27/19$. The gap in Section 2 concerns separate fairness on finite groups and does not restrict an algorithm merely for using dyadic data internally.
