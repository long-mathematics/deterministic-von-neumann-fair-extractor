"""Certify the contour inequality for the global affine 7/5 bound.

All interval endpoints and comparisons are rational. Run with Python 3.10+.
"""
from fractions import Fraction as F


def modulus(u):
    """Absolute value of s=p(1-p) on the boundary, decreasing in u."""
    return u**(-3) - u**4


def real_p(u):
    """Real part of p on the boundary, increasing in u."""
    return (1 - u**(-10) + 2*u**(-3))/2


def verify():
    left = F(83886, 100000)
    if left**5 * (1+2*left**2) >= 1:
        raise ArithmeticError("The initial interval misses the triangle endpoint")
    stack = [(left, F(1), 0)]
    leaves = 0
    max_depth = 0
    while stack:
        lo, hi, depth = stack.pop()
        distance = max(F(0), real_p(lo)-F(1, 4), F(1, 4)-real_p(hi))
        denominator = F(3, 4) + 4*distance**2 - 2*hi**4 + modulus(hi)**2
        if denominator > 0 and modulus(lo)**60 < denominator**7:
            leaves += 1
            max_depth = max(depth, max_depth)
            continue
        if depth >= 24:
            raise ArithmeticError(f"Uncertified interval {lo} to {hi}")
        mid = (lo+hi)/2
        stack.extend([(lo, mid, depth+1), (mid, hi, depth+1)])
    print(f"Contour inequality certified on {leaves} intervals, maximum depth {max_depth}")


if __name__ == "__main__":
    verify()
