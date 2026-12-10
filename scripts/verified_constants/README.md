# Verifying the capacity constants

Run from this directory with SageMath 10.9 and Python assertions enabled.

```sh
sage -python run_checks.py
```

The runner checks strict bounds for the unrestricted threshold, the separate finite-group obstruction and its area relaxation. It also verifies the rational-denominator and polynomial-height exclusions. The reference run is in `verified-output.txt`. The two RIES transcripts document the default level-5 search on the unrestricted threshold and a level-2 control search on the known dyadic constant. RIES is optional for verifying the results.

`capacity.py` reads four explicit harmonic functions from `witnesses/`. Coefficients and pole offsets are finite decimal strings. It evaluates them with Sage's real and complex interval fields and covers both complete boundary arcs using reflection. Polynomial and fractional-power terms were fitted by high-precision least squares on graded boundary samples. The verifier checks the functions directly. Its only floating-point choice of interpolation order is followed by an interval test of the resulting error.

`area.py` uses Sage's Arb complex-ball integral with a checked analytic continuation. `algebraic.py` checks the exact unimodular lattice transformations in `witnesses/lattice.json` and computes the shortest-denominator candidate by rational arithmetic. All input data are included.

## Entropy and PSLQ

From this directory, run the two endpoint checks and reproduce the 365-model search with SageMath 10.9 and mpmath.

```sh
sage -python check_entropy_mean.py
sage -python entropy_pslq.py --output /tmp/entropy_pslq_results.json
cmp entropy_pslq_results.json /tmp/entropy_pslq_results.json
```

The [endpoint checker](check_entropy_mean.py) reads the [lower](witnesses/mean-lower.json) and [upper](witnesses/mean-upper.json) witnesses for the harmonic extension of $\log S$. It uses the same whole-boundary error bound as the conformal-radius checks above. Monotonicity transfers the endpoint enclosures to the critical parameter. The [derivation](../../notes/entropy-and-capacity.md#a-global-log-loss-formula) proves this step.

The [search code](entropy_pslq.py) uses the certified input intervals to test each proposed relation and verify finite coefficient exclusions. The [recorded report](entropy_pslq_results.json) contains the inputs, both positive controls, every relation vector and cutoff, candidate coefficients and residuals, Farey neighbors, and finite-state entropy exclusions.
