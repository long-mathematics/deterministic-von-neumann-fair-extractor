# Exact checks for the critical splicing constructions

[Proofs and appendices](../../notes/critical-splicing.md) · [Recorded output](verification.txt) · [Deadline conventions](../../README.md)

The two trees use different cutoffs. The affine tree starts its infinite tail at $L=4$ and achieves $D=7/2$. The uniform tree starts its tail at $L=32$ and works for every ceiling coefficient $c>27/19$. The impossibility at $c=27/19$ requires separate balance on the first 31 lengths.

## Reproduction

From the repository root, with Python 3.10 or later and GNU C++17 with 128-bit integer support, run

```sh
python3 scripts/splicing/verify.py > /tmp/splicing.txt
diff -u scripts/splicing/verification.txt /tmp/splicing.txt
```

The [runner](verify.py) resolves its inputs relative to its own path. It compiles the C++ checks in temporary directories with signed overflow trapping and nonrecovering undefined-behavior checks. Keep assertions enabled. The Python programs need only the standard library. Verification requires no numerical fitting software.

The two capacity dependencies supply [rational polynomial data](../capacity_threshold_pass.py) and [interval arithmetic](../check_capacity_bracket.py). The splicing suite checks the additional modulus bound at the lower parameter. To verify the underlying capacity bracket separately, run `python3 scripts/capacity_threshold_pass.py`.

## What each check proves

| Files | Part of the proof |
| --- | --- |
| [startup4.py](startup4.py) | The nine tests at allowance one reduce 180 prefix polynomials to 12, each realizable at length 4 alone. |
| [finite_balance.py](finite_balance.py) | Appendix F excludes every separately balanced finite set containing any length above 15 at allowance one. |
| [startup32.py](startup32.py) | Appendix G verifies the 31-row witness and rules out the exact $27/19$ ceiling on that separately balanced event. |
| [check_late_tail.py](check_late_tail.py), [check_digits.py](check_digits.py) | Appendices B and H bound the degree-64 auxiliary polynomial, the prescribed conformal coefficients and the late-tail constants. |
| [w04.py](w04.py), [w13.cpp](w13.cpp) | Appendices A and C bound the first rows of the two infinite tails. |
| [positive.cpp](positive.cpp) | The ordinary positive rows and degree ranges through 4999 use interval arithmetic and the transition bound in Appendix D. |
| [projected.cpp](projected.cpp), [projection.dat](projection.dat), [check_residue.py](check_residue.py) | The uniform rows for $33\le L\le56$ use 462 rational polynomials. The checker bounds the residual from each subtraction. |
| [check_gaussian.py](check_gaussian.py) | Appendix E bounds the geometry, Gaussian integrals and scalar sums for all degrees from 5000 onward. |
| [verify.py](verify.py) | The initial potential estimates combine the row bounds and account for the eight prescribed digits. |

The C++ checks use fixed-point intervals with denominator $10^{12}$. Integer comparisons correct square-root seeds. The fitted coefficients in `projection.dat` are recorded as rows of $L$, $j$ and 13 integers in ascending powers of $s-0.684$, with the same denominator.

The [capacity manuscript](../../logarithmic_capacity_fair_extraction.pdf) supplies the conformal characterization and computability of the critical slope. The proof note explains why the certified inequalities give one deterministic sequence of choices for each tree and how integer rounding realizes the signs on actual words.
