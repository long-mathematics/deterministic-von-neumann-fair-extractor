# The same affine capacity threshold for every fixed finite output alphabet

Let the input be an i.i.d. binary sequence with unknown zero probability `p in (0,1)`. A deterministic extractor uses no external randomness and stops on every nonconstant sequence. Write `L` for the initial constant run length. Let `C_m` be the infimum of coefficients admitting a uniform output in `{1,...,m}` and a deadline `T(L) <= C L + D` with a finite allowance independent of the bias and input sequence. The integer `m>=2` is fixed; the allowance may depend on it.

This note uses the analytic polynomial tests of [the unrestricted affine manuscript](global-affine-constant.tex). It extends the upper test to arbitrary fixed `m`. The [extensions note](extensions-grouped-pass.md) supplies the matching lower test.

## Main theorem

**Theorem.** For every fixed integer `m>=2`,

```math
 \boxed{C_m=C_{\mathrm{opt}}
 =1+\inf\{b>0:\mathrm{cap}(K_b)\ge1\}.}
```

More precisely, whenever the strict monic-polynomial upper test in the affine manuscript holds for `0<b<1`, there is a deterministic uniform `m`-output extractor with deadline `(1+b)L+D_m`. Thus every strict polynomial certificate used there, including the certificate at `b=3777/10000` in the [capacity-threshold note](capacity-threshold-pass.md), works for every fixed finite output cardinality with an `m`-dependent allowance.

This is an affine existence statement. It does not give a common allowance as `m` grows, a zero-additional-constant deadline, or attainment at the critical capacity parameter.

## 1. Analytic data from the strict upper test

Put `q=1-p`, `s=pq`, and

```math
 D_0=\{p\in\mathbb C:|p|(|p|+|1-p|)^b<1\}.
```

The upper test supplies a monic integer polynomial `P` of degree `d` such that, with

$$
 H(s)=s^dP(1/s),
$$

one has `H(0)=1`, `H(s) != 0`, and `|s|^d < |H(s)|` on a neighborhood of the image of the closed orientation domain under `p -> pq`. This follows from the root location and strict boundary-modulus conditions exactly as in the affine manuscript. Also `H(s)>0` on `[0,1/4]` by continuity and `H(0)=1`.

Let `p_0(s)` be the inverse germ of `s=p(1-p)` with `p_0(0)=0`. Its Taylor coefficients are integers. So are those of

$$
 Z(s)=\frac{p_0(s)}{1-2p_0(s)}.
$$

Choose digits `e_n in {0,...,m-1}` successively so that

$$
 F_0(s)=\sum_{n\ge0} e_n\frac{s^n}{H(s)^{\lfloor n/d\rfloor}}
 \equiv Z(s)\pmod m. \tag{1}
$$

Each basis element has integral Taylor coefficients and initial term `s^n`, so this triangular construction is valid for composite `m` as well as prime `m`. It gives `e_0=0`, `e_1=1`, and `F_0(s)=s+O(s^2)`. Grouping the series by `n mod d` proves locally uniform absolute convergence wherever `H != 0` and `|s|^d<|H|`. On `[0,1/4]` all its summands are nonnegative.

## 2. An antisymmetric target for all colors

Fix an integer `k>m` and put

$$
 D(s)=1-ms(1-s)^k.
$$

For `0<s<=1/4`, one has `0<D(s)<1`. Indeed, on `[0,1]`,

$$
 s(1-s)^k\le\frac{k^k}{(k+1)^{k+1}}<\frac1{k+1}<\frac1m.
$$

The polynomial satisfies `D(s) congruent 1 modulo m`, `D(0)=1`, and `D'(0)=-m`.

For an integer `A` to be chosen, define

$$
 F(s)=D(s)^A F_0(s),\qquad
 f(p)=(2p-1)F(pq),\qquad
 G(p)=\frac{f(p)}{pq}. \tag{2}
$$

Since `F(s)/s` is holomorphic at zero, the quotient has removable singularities at zero and one. It is holomorphic near the closed orientation domain, has integral Taylor coefficients at zero, and satisfies

$$
 f(1-p)=-f(p),\quad G(0)=-1,\quad G(1)=1.
$$

Using (1) and `p_0(pq)=p` as a germ at zero gives

$$
 f(p)\equiv-p\pmod m,\qquad
 G(p)\equiv-\frac1{1-p}\pmod m. \tag{3}
$$

The signed targets for the `m` colors are

```math
 f_j=f\ (1\le j < m),\qquad f_m=-(m-1)f. \tag{4}
```

Their sum is zero, and each is congruent to `-p` modulo `m`. The same color allocation will be used on complementary input words. Antisymmetry, rather than an exchange of two output labels, will prove fairness.

## 3. Spreading the endpoint contribution across finitely many rows

Directly copying the one-bit first row would fail: `G(1)=1` is too large for the last color in (4). The following finite spreading polynomial fixes that boundary issue.

Set

$$
 B_0=m(m-1),\quad Q=5B_0,\quad \eta=\frac1{64m}.
$$

Choose an integer `K` so large that `1/(1+K/2)<eta/2`, and define

$$
 J(p)=1+\frac12(p+p^2+\cdots+p^K),\qquad h(p)=G(p)/J(p). \tag{5}
$$

The polynomial `J` has no zeros in the closed unit disk. To see this, use

$$
 (1-p)J(p)=1-\frac p2-\frac{p^{K+1}}2.
$$

For `|p|<1` the two subtracted terms have total modulus less than one. Equality on the unit circle at a zero would force both `p` and `p^(K+1)` to equal one, hence `p=1`; but `J(1)=1+K/2>0`. Since the closed orientation domain is contained in the closed unit disk, `h` is holomorphic on a neighborhood of it.

Increase `A` in (2) until

```math
 h(0)=-1,\qquad h'(0)>100(Q+1),\qquad
 -1 < h(p) < \eta\quad(0 < p\le1). \tag{6}
```

Here is why these choices are possible. Increasing `A` increases `h'(0)` by `m` at each step. Once the derivative is positive, the lower inequality holds near zero. On `(0,1/2)` the target is negative, and increasing `A` moves it towards zero; on `(1/2,1)` it is positive and decreases. Near one the bound holds because `h(1)=1/(1+K/2)<eta/2`. On the remaining compact subintervals the damping factor is uniformly less than one, so a sufficiently large `A` supplies both inequalities. All subsequent increases preserve them.

## 4. Real packet decomposition with uniform reserve

We recall the contour decomposition from the affine manuscript, now applied to `h`. Choose a symmetric contour

$$
 \Gamma:\ |w|(|w|+|1-w|)^b=1+\delta
$$

inside its domain of holomorphy. Put

```math
 \lambda_w=\frac{(1-w)\overline w}{|1-w|\,|w|},\quad
 \ell_w(p)=\frac{1-p+\lambda_wp}{1-w+\lambda_ww}.
```

The numerator has normalized Bernstein coefficient norm one; the denominator has modulus `S(w)=|w|+|1-w|`. For an integer `M`, let `r_i=M+floor(bi)`, set `E_0(w,p)=1` and `E_(i+1)(w,p)=(p/w)^(i+1) ell_w(p)^r_i`, and define

```math
 W_i(p)=\frac1{2\pi i}\int_\Gamma h(w)
 \frac{E_i(w,p)-E_{i+1}(w,p)}{p^i(w-p)}\,dw. \tag{7}
```

The apparent singularities cancel. Each `W_i` is a real polynomial of degree at most `r_i`, and

$$
 h(p)=\sum_{i\ge0}p^iW_i(p).
$$

The estimates in the affine manuscript give

```math
 \|W_i\|_{r_i}\le C S_{\ast}^{-M}(1+\delta)^{-i}\quad(i\ge1),
 \qquad S_{\ast}=\min_\Gamma S(w)>1, \tag{8}
```

where the norm is the normalized Bernstein coefficient norm. Also `W_0` and its derivatives converge uniformly to `h` on `[0,1]` as `M` increases, with `W_0(0)=-1` exactly. Consequently choose `M` so that

```math
 W_0'(0)>50(Q+1),\quad -1 < W_0(p) < 2\eta\ (0 < p\le1),
```

and the sum of the norms in (8), multiplied by `J(1)`, is less than `eta/4`. In particular, `h(1)=sum_i W_i(1)` gives `|W_0(1)|<eta`, which will ensure small upper boundary vectors.

Write `c_0=1`, `c_k=1/2` for `1<=k<=K`. Multiplying the decomposition by `J` gives

$$
 G(p)=\sum_{n\ge0}p^nV_n(p),\qquad
 V_n(p)=\sum_{k=0}^{\min(K,n)}c_kW_{n-k}(p). \tag{9}
$$

Choose one fixed `R>=M,2` and use actual row degrees

$$
 R_n=R+\lfloor bn\rfloor.
$$

Every polynomial contributing to row `n` has degree at most `R_n`. Degree elevation preserves normalized Bernstein bounds.

For row zero, enlarge `R` until its normalized Bernstein coefficients `v_(0,j)` satisfy `v_(0,j)<=3eta`, and every interior coefficient has

$$
 {R\choose j}(1+v_{0,j})>Q+1. \tag{10}
$$

For completeness, this is the same endpoint-reserve argument used in the affine manuscript, with signs reversed. For the fixed polynomial `W_0`, its normalized coefficient at degree `R` is

$$
 v_{0,j}=\sum_t a_t\frac{(j)_t}{(R)_t},\qquad W_0(p)=\sum_ta_tp^t.
$$

It converges uniformly to `W_0(j/R)`. Near zero,

$$
 v_{0,j}=-1+W_0'(0)j/R+O((j/R)^2).
$$

Since every interior binomial coefficient is at least `R`, the large derivative supplies (10) near zero, and a compact positive margin supplies it away from zero. Increasing `R` also makes all other required reserves larger than `Q+1`.

For rows `1<=n<=K`, the term `W_0/2` is present; all remaining terms together have norm below `eta/4`. Thus their normalized scalar coefficients lie between `-1/2-eta/4` and `2eta`. For `n>K`, every normalized scalar coefficient has absolute value below `eta/4`.

Turn each scalar packet `u` into the color vector

$$
 (u,\ldots,u,-(m-1)u). \tag{11}
$$

At a site of binomial capacity `B`, the valid signed-color simplex is

$$
 \sum_{j=1}^m u_j=0,\qquad -B\le u_j\le(m-1)B.
$$

All boundary vectors lie in this simplex. The first lower boundary is exactly the vertex `(-1,...,-1,m-1)`. Every upper boundary component has modulus less than `1/8`, by the choices of `eta` and (8). Every interior color packet has reserve greater than `Q+1` from every simplex face once `R` is sufficiently large. Indeed (10) handles the only vanishing normalized margin, while `3(m-1)eta<1/16` and the bounds after (10) provide fixed margins at all the other faces.

## 5. Integer vector rounding

For row `n` and weight `r`, let `B_(n,r)=binom(R_n,r)`. A vector of signed color counts is realizable exactly when

$$
 e_j\equiv-B_{n,r}\pmod m,\qquad \sum_j e_j=0,\qquad
 -B_{n,r}\le e_j\le(m-1)B_{n,r}. \tag{12}
$$

The corresponding actual counts are `(B_(n,r)+e_j)/m` and sum to `B_(n,r)`.

Let `u` be the real vector array from (9)--(11). An integer preimage `c` of the same formal generating series exists with the congruences and sum in (12). Start by placing every tail in the last color: its signed vector is `(-B,...,-B,(m-1)B)`. Its generating series is `(-1,...,-1,m-1)/(1-p)`. Congruence (3) makes the discrepancy divisible by `m` coefficientwise. The lower columns

$$
 p^nq^{R_n}
$$

form a unitriangular formal basis. Correct them successively by vectors in `m Z^m` with coordinate sum zero. This constructs `c`; capacity bounds are not required at this preliminary step.

For `r>=1`, the scalar column `v_(n,r)=p^(n+r)q^(R_n-r)` satisfies

```math
 v_{n,r}=\sum_{t=0}^{d_n}{d_n\choose t}v_{n+1,r-1+t},
 \qquad d_n=1+R_{n+1}-R_n\in\{1,2\}.
```

Write `K_(n,r)` for parent minus children. Successive row elimination gives a locally finite representation

$$
 c-u=\sum_{n\ge0}\sum_{r=1}^{R_n}\gamma_{n,r}K_{n,r},
$$

where every `gamma` is a real vector with coordinate sum zero. Local finiteness and uniqueness follow exactly as in the scalar proof: eliminate nonlower columns row by row; the remaining lower entry is forced by the first outstanding formal coefficient.

Replace each `gamma` by a residual

```math
 \Delta\in\gamma+m\mathbb Z^m_0,
 \qquad\mathbb Z^m_0=\{z\in\mathbb Z^m:\sum_jz_j=0\},
```

with every coordinate bounded in absolute value by `B_0=m(m-1)`, as follows.

**Interior kernel coordinates.** Round the first `m-1` coordinates modulo `m` to absolute residual at most `m/2`, then choose the last coordinate to make the sum zero. Its absolute value is at most `m(m-1)/2`, within the claimed bound.

**Lower packet boundary.** The final lower packet in row `n+1` is `u_(n+1,0)-Delta_(n,1)`. Choose any simplex vertex `v=m e_k-1` and set `Delta_(n,1)=u_(n+1,0)-v`. This is in the required coset by the integer preimage equation and has coordinate bound at most `m`.

**Upper packet boundary.** Its final vector is

$$
 e_n=u_{n,R_n}+\Delta_{n,R_n}-\Delta_{n-1,R_{n-1}},
$$

with the predecessor omitted at row zero. Write `a_n=(1+u_(n,R_n))/m`, a probability vector, and `delta=Delta/m`. Choose

$$
 \delta_n=\delta_{n-1}+e_k-a_n,
$$

where `k` minimizes the coordinates of `delta_(n-1)-a_n`. This forces the final packet to the vertex `m e_k-1`, and the preimage equation again gives the required coset. Initially `delta_(-1)=0`. Inductively every coordinate of `delta_n` is less than one: the unchosen coordinates decrease, and the chosen pre-update coordinate is at most `-1/m` because their sum is `-1`. Since the new coordinates sum to zero, each is greater than `-(m-1)`. Thus every coordinate of `Delta` is bounded by `m(m-1)`.

The lower and upper boundary choices use distinct coordinates because `R_n>=2`. The first lower packet is already the required vertex. At any interior packet, the sum of the absolute kernel coefficients affecting it is at most `1+2^2=5`. Therefore the change in any color component is at most `5B_0=Q`. The reserve established in Section 4 implies the capacity inequalities in (12). Congruences, integrality, zero coordinate sum, and the formal target identity are preserved.

The choices need not rely on deciding an exact real tie. At upper boundaries, choose an approximately minimizing coordinate within `1/(4m)` of the true minimum; it is still negative, so the same invariant holds. Interior rounding using sufficiently accurate approximations leaves the coarser bound `B_0` intact. Lower boundaries may use a fixed vertex. For rational `b`, the analytic coefficients can be approximated using the same contour quadrature and locally uniform convergence used in the affine manuscript. The present theorem does not quantify the fixed setup constants.

## 6. Realization, fairness, and stopping time

Here tail weight counts symbols equal to the initial run symbol. Partition the weight-`r` tails lexicographically into the integer counts `(B_(n,r)+e_j)/m`. Use the identical relative-tail coloring for the two initial symbols. At run length `L=n+1`, read `R_n` bits after the first change and output the assigned color.

For zero-initial inputs, the signed probability in color `j`, where the signed weight is `m` times that color's indicator minus one, is `f_j(p)`. The integral packet bounds give analytic convergence in `D_0`; the formal identity at zero therefore agrees with the target throughout the real bias interval. For one-initial inputs the same relative coloring gives signed mass `f_j(q)`. By antisymmetry,

$$
 m\Pr_p(\text{output }j)-1=f_j(p)+f_j(q)=0.
$$

The rule is exactly uniform. It reads

$$
 T(L)=L+1+R+\lfloor b(L-1)\rfloor
 \le(1+b)L+R+1,
$$

so every nonconstant sequence stops, including an eventually constant one.

The strict upper test therefore works for every fixed `m`. Combined with the universal multi-output lower obstruction in the extensions note and the capacity-infimum theorem, this proves `C_m=C_opt`.

## 7. Fixed rational target laws

**Corollary.** Every fixed nontrivial finite rational target distribution has the same optimal affine infimum `C_opt`.

For the upper bound, realize a uniform label on a common denominator and combine labels into the desired rational masses. For the lower bound, take any nontrivial target event of probability `a/m` in lowest terms. If `A(p)` is its zero-initial probability and `B(q)` its one-initial probability, use

$$
 f(p)=mA(p)-ap
$$

near zero, which glues near one to `a(1-p)-mB(1-p)`. Modulo any prime divisor of `m`, the two local reductions are `-ap` and `a(1-p)`; their difference is the nonzero constant `a`. The same integral-series, nonrationality, and Hankel argument gives the capacity lower obstruction. No assertion is made for irrational target probabilities.

## Exact finite algebra checks

The standard-library checker
[check_multi_output_capacity.py](../scripts/check_multi_output_capacity.py)
verifies the formal congruences for moduli 2 through 12, polynomial
antisymmetry, packet-column identities, and finite rational examples of
the vector rounding. Its toy formal polynomial is not asserted to satisfy
the capacity upper test. These finite checks validate the algebraic
ingredients; the analytic and infinite-row claims are proved above.
