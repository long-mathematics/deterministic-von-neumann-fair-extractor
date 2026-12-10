"""Exact sector-area certificate for separately fair finite groups.

See Section 2 of notes/affine-optimality-and-finite-groups.md.  All
calculations use integers.  Each radius is checked directly, so the
search need not find the largest possible radius in each sector.
"""

from math import isqrt

M = 10**10
N = 1024


def cosine(j, n):
    """Enclose M*cos(j*pi/n) for 0 <= j <= n, with n a power of two."""
    if j == 0:
        return M, M
    if 2 * j == n:
        return 0, 0
    if 2 * j > n:
        lo, hi = cosine(n - j, n)
        return -hi, -lo
    lo, hi = cosine(j, n // 2)
    return isqrt(M * (M + lo) // 2), isqrt(M * (M + hi) // 2) + 1


def certified(R, C):
    """Prove x^5 (x^2 + r)^4 < 1 for r = R/M and cos(theta) <= C/M."""
    # A = x^2 + y^2 = (1 + abs(1 - 4s))/2.  Bound M^2 * A from below.
    disc = M * M + 16 * R * R - 8 * R * min(M, C)
    a = max(2 * R * M, (M * M + isqrt(M * M * disc)) // 2)
    # x = (sqrt(A + 2r) - sqrt(A - 2r))/2 decreases with A at fixed r.
    # X/(2M) bounds x from above.
    X = isqrt(a + 2 * R * M) + 1 - isqrt(a - 2 * R * M)
    return X**5 * (X * X + 4 * R * M)**4 < (2 * M)**13


def main():
    total = 0
    for j in range(N):
        C = cosine(j, N)[1]
        lo, hi = M // 2, 2 * M
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if certified(mid, C):
                lo = mid
            else:
                hi = mid
        if not certified(lo, C):
            raise ArithmeticError(("uncertified radius", j, lo))
        total += lo * lo
    denominator = N * M * M
    if total <= denominator:
        raise ArithmeticError("area lower bound insufficient")
    if (total, denominator) != (102441874513137475219785, 102400000000000000000000):
        raise ArithmeticError("sector area differs from the published certificate")
    print("sectors per half-plane:", N)
    print("sector union area / pi =", total, "/", denominator, "> 1")


if __name__ == "__main__":
    main()
