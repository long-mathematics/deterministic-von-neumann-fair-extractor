# Verification and manuscript builds

[Results and deadline conventions](../README.md) · [GitHub Actions workflow](../.github/workflows/verification.yml)

## Reproducible exact checks

Run these commands from the repository root with Python 3.10+ and assertions enabled (do not use `-O`). The original exact Python checks use the standard library. The new capacity-threshold verifier uses SageMath 10.9. The splicing suite also requires GNU C++17 with 128-bit integers. The optional numerical solver has separate dependencies.

### Unrestricted affine bounds

```sh
python3 scripts/check_capacity_bracket.py
python3 scripts/check_global_domain.py
python3 scripts/capacity_threshold_pass.py
```

The original checkers certify 1.375 to 1.380 and a simpler upper bound of 1.4. The degree-64 checker certifies 1.3773 to 1.3777. All use exact integer arithmetic with outward-rounded intervals. See the [degree-64 transcript](capacity_threshold_pass_verification.json) and [proof](../notes/capacity-threshold-pass.md).

The [validated harmonic witnesses](verified_constants/README.md) enclose the unrestricted slope to width $10^{-40}$, the finite-group capacity parameter to width $10^{-35}$ and the area parameter to width $10^{-40}$. Run the independent checks with SageMath 10.9.

```sh
sage -python scripts/verified_constants/run_checks.py
```

The [entropy verification guide](verified_constants/README.md#entropy-and-pslq) gives the commands for the harmonic-measure witnesses and the two-pass PSLQ search. The [recorded search](verified_constants/entropy_pslq_results.json) contains all 365 model results.

### Critical splicing and uniform ceilings

```sh
python3 scripts/splicing/verify.py > /tmp/splicing.txt
diff -u scripts/splicing/verification.txt /tmp/splicing.txt
```

The [certificate guide](splicing/README.md) links the checks to the proof. They cover the finite cutoffs, the 31-row witness and obstruction, the interval bounds through degree 4999, and the constants for the analytic estimate from degree 5000 onward. The runner compiles into temporary directories and reproduces the [recorded output](splicing/verification.txt).

### Expected flips at the critical slope

A [guide to the fast rule](fast/README.md) explains the two completions, the exact bounds, and how to regenerate the figures and use the calculator.

```sh
python3 scripts/fast/verify_fast.py > /tmp/fast-verification.txt
diff -u scripts/fast/verification.txt /tmp/fast-verification.txt
```

### Capacity manuscript allowance and exact finite reductions

```sh
python3 scripts/critical_startup_eight.py
python3 scripts/d16_proof.py
python3 scripts/check_allowance.py
```

The prefix test leaves 2, 4, 4, 23 and 24 distinct polynomials through lengths 4 to 8. The strict cutoff-16 search reaches 762 simultaneous states and becomes empty at step 52. The first-row check verifies all 47 positive weights with maximum rational bound $81/94$. These finite tests complement the analytic estimates in the appendices.

### Separately fair finite groups

```sh
python3 scripts/check_finite_group_gap.py
```

The checker verifies an outer corner for each of 1,024 sectors in the upper half-plane using integer bounds, then counts the reflected sectors as well. The [sector proof](../notes/affine-optimality-and-finite-groups.md#exact-sector-certificate) explains why those inequalities imply containment in $\Omega_{4/9}$. The exact area of the union exceeds $\pi$.

### Finite startup certificates and extensions

```sh
python3 scripts/check_uniform_ceiling_pass.py
python3 scripts/check_extensions_pass.py
python3 scripts/check_multi_output_capacity.py
```

These check the two complete finite startup signings, finite instances of the extension constructions and obstructions, and the formal congruences and bounded vector rounding used by the multi-output proof. The all-parameter analytic statements rely on the proofs in the accompanying notes.

### Optional numerical capacity estimate

```sh
python3 scripts/capacity_threshold.py
```

This separate solver requires NumPy and SciPy. It uses floating-point quadrature and reports a non-rigorous estimate, reference-shape errors, and mesh convergence. It is not part of the exact certificate checks.

### Individually balanced dyadic blocks

```sh
python3 scripts/verify_glazer_critical.py
python3 scripts/verify_glazer_critical.py \
  --check-certificate scripts/certificates/finite_blocks.json
python3 scripts/verify_glazer_critical.py --extra 128 256 512 1024 \
  --export /tmp/finite_blocks.json
python3 scripts/supplementary_checks.py
```

The [canonical verifier](verify_glazer_critical.py) has the SHA-256 digest

```text
07801d62aedf91b87e122bd96f53a9bd450d64dd4e265caaff364f3da0dced61
```

This is the digest recorded in the [dyadic manuscript](../deterministic_von_neumann_fair_extractor.pdf). The [extended run](verification_output.txt) checks 471,442 packet sites for `N=1024`. See the [finite packet certificates](certificates/finite_blocks.json), [independent verification](finite_certificate_check.txt) and [supplementary checks](supplementary_verification_output.txt).

### Paired dyadic blocks with a uniform ceiling

```sh
python3 scripts/check_grouped_extractor.py scripts/verify_glazer_critical.py 4 16 64 256
python3 scripts/check_grouped_extractor.py scripts/verify_glazer_critical.py 1024 --reserve-only
```

### Building the manuscripts

Build from the repository root. The companion note uses the tracked figure in `figures/`.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error logarithmic_capacity_fair_extraction.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error deterministic_von_neumann_fair_extractor.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build notes/fast-fair-extraction.tex
```
