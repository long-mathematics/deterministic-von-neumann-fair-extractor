# Entropy, capacity and the unrestricted slope

This experiment starts with the 40-place enclosure of the unrestricted slope offset $b=b_{\ast}$, where $C_{\mathrm{opt}}=1+b_{\ast}$. The starting enclosures for $b_{\ast}$, the finite-group threshold and the area threshold come from the [published certificate](verified-constants.md). Logs are natural except in quantities explicitly measured in bits.

Across 365 specified relation vectors, the 28-decimal PSLQ pass returned 237 approximate hits. Every one was ruled out by the certified intervals, and the full-interval pass returned no candidate. Exact lattice bounds independently exclude all nonzero relations up to each search cutoff. The two control cases recovered their known formulas. The arithmetic nature of the unrestricted slope remains open.

The [search code](../scripts/verified_constants/entropy_pslq.py) and [machine-readable results](../scripts/verified_constants/entropy_pslq_results.json) give the basis and coefficient bounds for each model.

## A global log-loss formula

For $s=p(1-p)$, set $x=\min(|p|,|1-p|)$, $y=\max(|p|,|1-p|)$, $S=x+y$ and $\eta=x/S$. These are independent of the choice of inverse branch. The domain $\Omega_b$ consists of the points $s$ for which $xS^b<1$. Here $\eta$ is a probability obtained by normalizing the two complex branch moduli. Let $\omega_b$ be harmonic measure on this boundary as viewed from the origin. Define

$$
A_b=\int -\log \eta\,d\omega_b,\quad B_b=\int -\log(1-\eta)\,d\omega_b,\quad J_b=\int\log S\,d\omega_b.
$$

The boundary equation $xS^b=1$ gives $A_b=(1+b)J_b$. Also $\eta(1-\eta)=|s|/S^2$. The harmonic extension of $\log|s|$ takes the value $\log r(\Omega_b,0)$ at the origin, so
$A_b+B_b=2J_b-\log r(\Omega_b,0)$. Combining these gives the exact identity

$$
A_b-B_b-b(A_b+B_b)=(1+b)\log r(\Omega_b,0).
$$

Inversion gives $r(\Omega_b,0)\operatorname{cap}(K_b)=1$, so the right-hand side vanishes at the capacity-one threshold. Hence **the unique critical value obeys $b_{\ast}=(A_{b_{\ast}}-B_{b_{\ast}})/(A_{b_{\ast}}+B_{b_{\ast}})$.** The denominator divided by two is the harmonic-measure average of the binary cross-entropy for fair labels predicted with probabilities $(\eta,1-\eta)$. Both averages depend on the domain, so this is an implicit characterization. At criticality $A_{b_{\ast}}\approx1.020532698074$ and $B_{b_{\ast}}\approx0.461157975229$ nats. The sign of the displayed identity detects which side of the threshold a trial value occupies.

The harmonic-measure average $J_{b_{\ast}}$ is strictly between **0.7408453366511568082867933262201881097060** and **0.7408453366511568082867933262201881097062**. To transfer endpoint computations to the entire $b_{\ast}$ interval, observe that $\log S$ is continuous subharmonic as a function of $s$. In the $p$-plane, at any point choose unit phases so that the absolute value of their linear combination of $p$ and $1-p$ equals $S$. This holomorphic linear combination has magnitude at most $S$ everywhere, proving the submean inequality. The symmetric function descends along the two inverse branches. Local boundedness and continuity remove the singularity at $s=1/4$. The harmonic extension of $\log S$ is its least harmonic majorant on each domain. Hence its value $J_b$ decreases weakly as $\Omega_b$ shrinks with increasing $b$. The provided checker encloses $J_b$ at both certified endpoints of $b_{\ast}$.

The checker follows the [whole-boundary Chebyshev proof](verified-constants.md#checking-the-whole-boundary) with boundary data $\log S$. On each complex rectangle the argument $S=2^{1/(1+b)}(1+v)$ has positive real part. It bounds the residual at every boundary point and then applies the maximum principle to the two supplied harmonic witnesses.

## A local coding equation

At $|s|=1$ on the boundary, $xy=1$ and $x=S^{-b}$, $y=S^b$. The sum $V=x+y$ therefore satisfies

$$
V^{-(1+b)}+V^{-(1-b)}=1.
$$

This is the characteristic equation for a freely concatenated binary alphabet of costs $1+b$ and $1-b$, with capacity $\log V$ nats per unit cost. The capacity-achieving probabilities are the two terms on the left. For $b=b_{\ast}$, $V\approx2.07658636457025367735$ and the first probability is about $0.36546228185102117118$. For $0<b<1$, the function $V-2\cosh(b\log V)$ increases strictly on $V\ge1$ because $b(V^b-V^{-b})/V<1$. It singles out the unit-circle crossing for the parameters searched here. The global harmonic-measure condition singles out $b_{\ast}$. [Shannon, *A Mathematical Theory of Communication*, part I](https://marco-dalai.unibs.it/teach/IT/shannon_1948.pdf)

Write $s=e^{2\pi i t}$ at the upper crossing. The identity $x^2+y^2=(1+|1-4s|)/2$ gives $\cos(2\pi t)=[17-(2V^2-5)^2]/8$. The certified input yields $t\approx0.16978340965728221183$. If this point is a root of unity, its order is at least **169,475,478,147,859,592,762**. Thus direct analogues of the order-two and order-three point witnesses for the two explicit block formulas are excluded up to this large order. Other mechanisms using roots of unity are possible.

## A solvable reference geometry

At parameter zero, the preimage domain in the $p$-plane is the union of the unit disks centered at 0 and 1. Put $a=(1+i\sqrt3)/2$ and $M(p)=-(p-a)/(p-\bar a)$. The two boundary circles go to lines through zero. The union goes to $|\arg M|<2\pi/3$, as seen from the intersection angles and $M(1/2)=1$. Thus $w=M^{3/4}$ maps the domain to the right half-plane. The points $0,1$ map to $w_0=e^{-i\pi/4}$ and $w_1=e^{i\pi/4}$.

The half-plane Blaschke product with these two zeros is $(w^2-\sqrt2 w+1)/(w^2+\sqrt2 w+1)$. It is invariant under $w\mapsto1/w$, induced by $p\mapsto1-p$. This proper degree-two map factors through the degree-two map $p\mapsto s$ to give a conformal map $\Omega_0\to\mathbb D$ vanishing at zero. At $p=0$ we have $|w'|=3\sqrt3/4$, the Blaschke product has derivative magnitude $1/2$, and $ds/dp=1$. Therefore

$$
\operatorname{cap}(K_0)=3\sqrt3/8.
$$

In particular $\log\operatorname{cap}(K_0)=\tfrac32\log3-3\log2$. This gives intrinsic fixed logarithms against which to test the unknown critical parameter.

## Models and arithmetic checks

Each [result row](../scripts/verified_constants/entropy_pslq_results.json) records the complete basis, the PSLQ coefficient cutoff, the certified height exclusion and the approximate hits. A model is a particular integer relation vector. Some models contain smaller models. PSLQ first uses inputs rounded to 28 decimal places with enclosing rounding cells. The second pass uses the entire certified input intervals. Known constants are evaluated with 448-bit Arb arithmetic, and mpmath operates at 105 decimal working digits. Extra arithmetic precision supplies guard digits. The formula candidates from both passes are evaluated on the certified boxes. The separately balanced dyadic and grouped positive controls use their own rounded numerical targets and extra logarithms. [PSLQ algorithm](https://www.davidhbailey.com/dhbpapers/pslq-comp-alg.pdf)

- **Block logarithms and algebraic channel capacities.** Tests include ratios of linear combinations of $\log 2,\log3,\log5,\log\varphi,\log S_4,\log u_4$, where $S_4=(\sqrt7+\sqrt3)/2$ and $u_4+u_4^{-1}=S_4$, $u_4>1$. Other models use the logs of the plastic, tribonacci and tetranacci numbers and Lehmer's Salem number. They include the familiar golden-mean and run-length constrained channel growth rates.
- **Bernoulli sources.** We test rational combinations of the binary entropies at $1/3,1/5,1/8$, and polynomial models for the bias giving entropy $b$, $1-b$, $1/(1+b)$ or $1-1/(1+b)$. The last two alternatives also examine a reciprocal slope and binary symmetric channel capacities. For example, if $H_2(p)=1/C_{\mathrm{opt}}$ and $p$ is rational, its reduced denominator is at least **587,166,068,823,108,178,414**. Both symmetric choices of $p$ have the same denominator.
- **Entropy and potential theory.** The logarithmic Mahler measures $m(1+x+y)=\mathrm{Cl}_2(\pi/3)/\pi$ and $m(1+x+y+z)=7\zeta(3)/(2\pi^2)$ occur alongside the square-grid spanning-tree entropy $4G/\pi$. One vector is $(b\log2,\log2,m(1+x+y),m(1+x+y+z),4G/\pi)$. Its exact-arithmetic exclusion covers every nonzero integer coefficient vector of maximum magnitude at most **30,428,358**. The certified averages $J$, $(1+b)J$, and $(1-b)J$ are tested separately, avoiding their defining relation. [Lind, Schmidt and Ward on entropy and Mahler measure](https://sites.math.washington.edu/~lind/Papers/MahlerMeasure.pdf) · [Smyth evaluations](https://numberdb.org/T283) · [Square-grid entropy](https://cpb-ap-se2.wpmucdn.com/blogs.unimelb.edu.au/dist/0/310/files/2019/12/Guttmann_2012_J._Phys._A__Math._Theor._45_494001.pdf)
- **Corners and elliptic periods.** The positive and negative real tips of the $s$-domain are $A^2/4$ and $-(U^2-1)/4$, where $A=2^{1/(1+b)}$ and $(U-1)U^b=2$. The ordered points consisting of the negative tip, $0$, $1/4$, and the positive tip give the cross-ratio $m=(1-U^{-2})(1-A^{-2})$. This equals $2/3$ at parameter zero and approximately $0.52703774581659800944$ at criticality. We test the period ratio $K(1-m)/K(m)$, its square and nome, comparison periods at $m=2/3$ and $1/2$, and the critical opening angle. Here $K$ takes the elliptic parameter, evaluated by the arithmetic-geometric mean. The cross-ratio suggests these tests without requiring the critical domain to be an elliptic quadrilateral.

### Why the exclusions are rigorous

For an interval vector $X$ of length $n$, choose $m_i$ as the rounded value of $N$ times the midpoint of $X_i$ and use the row lattice $(e_i,m_i)$. If $a\cdot X=0$ for some point in the interval box and $|a_i|\le H$, its nonzero integer lattice vector has squared norm at most $H^2(n+\Delta^2)$, where $\Delta=\sum_i\max_{x_i\in X_i}|m_i-Nx_i|$. The code verifies the unimodular change of basis returned by LLL and computes exact rational Gram-Schmidt vectors. The smallest of their squared lengths bounds the squared norm of every nonzero lattice vector from below. A strict comparison yields the logged height cutoff. Thus a missed PSLQ candidate cannot invalidate these bounded exclusions.

For a finite-state entropy hypothesis, put $\rho=2^b$ or $2^{1/C_{\mathrm{opt}}}$. If $\rho$ is the spectral radius of a nonnegative integer adjacency matrix of size $n$, it is a real eigenvalue, and every eigenvalue has modulus at most $\rho$. For the monic characteristic polynomial $\sum_j a_j x^j$ this gives $|a_j|\le\binom{n}{j}\rho^{n-j}$. The code uses outward-rounded integer bounds $h_j$ and checks a weighted version of the same lattice with rows $(e_j/h_j,m_j/D)$, clearing common denominators. Here $D$ is an integer at least $\sum_jh_j\max_{x\in X_j}|m_j-Nx|$ for $X_j=\rho^j$. Any qualifying polynomial gives squared norm at most $n+2$ before clearing denominators. When a Gram-Schmidt bound alone is insufficient, the code enumerates this ball with exact rational bounds, checks monicity and tests each surviving polynomial against the certified interval. A budget overrun yields no exclusion. Smaller matrices embed by padding with zeros.

The result excludes $b$ as the base-two topological entropy of a directed edge shift presented by at most **12 vertices**, and $1/C_{\mathrm{opt}}$ for presentations with at most **11 vertices**. These bounds concern presentations in which one edge is one time step. A general hidden probabilistic source or an unrelated variable-cost model has different entropy constraints.

For each angular or inverse-entropy denominator test, two rational endpoints are enclosed between Farey neighbors of determinant one. Their mediant lies inside the enclosure. No smaller denominator lies between the neighbors. The bounds apply whether or not any of the parameters is actually rational.

## Reproduction

Run these commands from the repository root with SageMath 10.9, mpmath and Python assertions enabled.

```sh
sage -python scripts/verified_constants/check_entropy_mean.py
sage -python scripts/verified_constants/entropy_pslq.py --output /tmp/entropy_pslq_results.json
```

The [mean checker](../scripts/verified_constants/check_entropy_mean.py) encloses the harmonic-measure average at both endpoints using the [lower](../scripts/verified_constants/witnesses/mean-lower.json) and [upper](../scripts/verified_constants/witnesses/mean-upper.json) witnesses. Each coefficient is a finite decimal enclosed with outward rounding. The second command runs the discovery and validation passes, the controls, the integer-lattice exclusions and the denominator tests. The [verification guide](../scripts/verified_constants/README.md#entropy-and-pslq) links the recorded output and the checks of the starting thresholds.
