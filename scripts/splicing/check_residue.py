"""Exact residue of the fitted shifts for positive rows L=33,...,56."""

from fractions import Fraction as Q
from math import comb
from pathlib import Path
import sys


def verify(path=Path(__file__).with_name("projection.dat")):
    # Extract [s^7] of the fixed Taylor polynomial times (s - 0.684)^m.
    digits = [1, 8, 36, 120, 330, 792, 1716, 3432]
    terms = [
        sum(Q(-684, 1000)**(m - h) * comb(m, h) * digits[7 - h]
            for h in range(min(m, 7) + 1))
        for m in range(13)
    ]
    worst = 0
    with open(path, encoding="ascii") as stream:
        for length in range(33, 57):
            for j in range(8 * length // 19 + 1):
                row, column, *coefficients = map(int, stream.readline().split())
                if (row, column, len(coefficients)) != (length, j, 13):
                    raise ArithmeticError(f"Expected row {length}, column {j}, degree <= 12")
                residue = sum(t * x for t, x in zip(terms, coefficients)) / 10**12
                worst = max(worst, abs(residue))
        if stream.read().strip():
            raise ArithmeticError("Unexpected trailing projection data")
    if worst >= Q(1886, 10**12):
        raise ArithmeticError("Projection residue exceeds the claimed strict bound")
    print("Largest absolute residue <", 1 + int(worst * 10**12), "/ 10^12")


if __name__ == "__main__":
    verify(*sys.argv[1:])
