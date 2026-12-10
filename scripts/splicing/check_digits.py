"""Exact first ten conformal digit bounds for N=32.

Run check_late_tail.py as well for its independent |P| > 19/20 certificate.
"""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from capacity_threshold_pass import UPPER

N = 32
COEFFICIENTS = [1, 8, 36, 120, 330, 792, 1716, 3432, 6434, 11430]


def polynomial(m):
    """A(s) = s^64 P(1/s) modulo s^m, with P from UPPER."""
    a = [F(1)] + [F(0)]*(m-1)
    deg = 0
    for x, y in UPPER:
        x, y = F(x, 10**6), F(y, 10**6)
        u, v = (-2*x, x*x+y*y) if y else (-x, F(0))
        for j in range(m-1, 0, -1):
            a[j] += u*a[j-1] + (v*a[j-2] if j >= 2 else 0)
        deg += 2 if y else 1
    assert deg == 64
    return a


def transform(coeff):
    """Lagrange inversion for w=s A^(-1/64)."""
    a = polynomial(len(coeff))
    out = []
    for j in range(len(coeff)):
        n = N+j
        # U=A^(n/64), via A U'=(n/64) U A'.
        U = [F(1)]
        for i in range(1, j+1):
            U.append(sum(((F(n, 64)+1)*h-i)*a[h]*U[i-h] for h in range(1, i+1))/i)
        out.append(sum((N+h)*coeff[h]*U[j-h] for h in range(j+1))/n)
    return out


def norm_bounds(coeff, delta):
    B = transform(coeff)
    error = [F(0)]*len(coeff)
    bounds = []
    for j, b in enumerate(B):
        x = delta*(N+j)/64
        for i in range(1, len(coeff)-j):
            error[j+i] += abs(b)*sum(F(comb(i-1, h-1), factorial(h))*x**h
                                     for h in range(1, i+1))
        bounds.append(abs(b)+error[j])
    return bounds


def main():
    delta = F(103, 1000)
    assert 1 + delta/2 + delta**2/8 > F(20, 19)
    bounds = norm_bounds(COEFFICIENTS, delta)
    rounded = [-((-10000*b.numerator) // b.denominator) for b in bounds]
    assert rounded == [10000, 983, 1158, 4447, 5492, 5144, 3752, 1986, 10436, 4990]
    print("Absolute digit ceilings in units of 1/10000:", rounded)
    for n, ceiling in [(8, 1403), (10, 1818)]:
        assert sum(b*b for b in bounds[:n]) < F(ceiling, 1000)**2
        print("First", n, "digits have Euclidean norm below", ceiling, "/ 1000")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact comparisons")
    main()
