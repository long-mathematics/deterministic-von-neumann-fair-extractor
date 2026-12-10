#!/usr/bin/env python3
"""Execute the elementary fair extractor and check the finite certificates.

Run with Python 3.10+ and the standard library, with assertions enabled.
The default extract(bits) uses the L=7 startup. Set optimized=False to use
the original mixed blocks with d=8 or 16. Both variants merge homogeneous
blocks dyadically. The analytic completion is specified in the proof.
The verifier checks the finite estimates for both kinds of completion.
It does not compute the Riemann map.
"""

from fractions import Fraction as F
from itertools import product, zip_longest
from math import comb

if not __debug__:
    raise RuntimeError("Run the verifier with assertions enabled (without -O).")


# Signs for mixed blocks with 1,...,m-1 initial copies of the reference bit.
signs = {
    4: (-1, 1, -1),
    8: (-1, -1, 1, -1, 1, 1, -1),
    16: (-1, -1, 1, -1, 1, 1, -1, -1, 1, 1, -1, 1, -1, -1, 1),
}

# Numbers of negative words after 111, indexed by remaining zero count.
negative = {
    8: (0, 3, 7, 8, 4, 0),
    16: (0, 7, 45, 176, 467, 886, 1232, 1264, 948, 504, 176, 32, 0, 0),
}


def packet(read, m):
    """Return a sign, 0 for all zeros or 2 for all ones. At m=4 all ones give +1."""
    for r in range(m):
        if read() == 1:
            break
    else:
        return 0
    if r:
        return signs[m][r - 1]
    if read() == 0:
        return 1
    if m == 4:
        return -1 if read() == 0 else 1
    if read() == 0:
        return 1

    # The first three bits were 111. At size eight a mixed next pair
    # gives an immediate negative sign, removing two subtrees.
    a, b = read(), read()
    if m == 8 and a != b:
        return -1
    word = (a, b) + tuple(read() for _ in range(m - 5))
    j = word.count(0)
    if j == 0:
        return 2
    removed = 2 * comb(3, j - 1) if m == 8 else 0
    quota = negative[m][j] - removed

    # Lexicographic rank among strings with j zeros. Both removed
    # subtrees precede 11 and follow 00 in the remaining positions.
    rank = 0
    left = j
    for i, bit in enumerate(word):
        if not bit:
            left -= 1
        elif left:
            rank += comb(len(word) - 1 - i, left - 1)
    if a == 1:
        rank -= removed
    return -1 if rank < quota else 1


# At depth m after the change, each entry counts zeros, positive words,
# and continuing words. All remaining live words give a negative sign.
# Missing entries have both counts zero.
START_L = 7
START_HORIZON = 24
START_SIGNS = (-1, -1, 1, 1, -1, -1, 0, 1, 1, 1, 1, -1, -1, -1, 1)
START_COUNTS = (
    ((0, 0, 1),),  # m=0
    ((0, 0, 1),),  # m=1
    ((0, 0, 1), (1, 0, 1)),  # m=2
    ((0, 0, 1), (1, 0, 2), (2, 0, 1)),  # m=3
    ((0, 0, 1), (1, 0, 3), (2, 0, 3)),  # m=4
    ((0, 0, 1), (1, 0, 4), (2, 0, 5), (3, 0, 3)),  # m=5
    ((0, 0, 1), (1, 0, 5), (2, 0, 9), (3, 0, 8), (4, 2, 1)),  # m=6
    ((0, 0, 1), (1, 0, 6), (2, 0, 14), (3, 0, 4), (4, 0, 9), (5, 1, 0)),  # m=7
    ((0, 0, 1), (1, 0, 7), (2, 0, 20), (3, 0, 18), (4, 0, 13), (5, 0, 9)),  # m=8
    ((0, 0, 1), (1, 0, 8), (2, 0, 27), (3, 0, 38), (4, 0, 7), (5, 0, 22), (6, 9, 0)),  # m=9
    ((0, 1, 0), (1, 0, 9), (2, 0, 35), (3, 0, 65), (5, 0, 29), (6, 0, 22)),  # m=10
    ((1, 9, 0), (2, 0, 44), (3, 0, 100), (5, 0, 12), (6, 0, 51), (7, 21, 1)),  # m=11
    ((2, 44, 0), (3, 0, 144), (6, 0, 63), (7, 0, 52), (8, 1, 0)),  # m=12
    ((3, 0, 144), (6, 0, 23), (7, 0, 115), (8, 52, 0)),  # m=13
    ((3, 144, 0), (4, 0, 69), (7, 0, 138), (8, 115, 0)),  # m=14
    ((4, 69, 0), (7, 0, 69), (8, 138, 0)),  # m=15
    ((8, 69, 0),),  # m=16
)
START = {
    (m, k): (a, c)
    for m, row in enumerate(START_COUNTS)
    for k, a, c in row
}


def startup16(read):
    """Read normalized bits after the initial bit. Return 0 if L >= 16."""
    length = 1
    while length < 16:
        if read():
            break
        length += 1
    if length == 16:
        return 0
    if length != START_L:
        return START_SIGNS[length - 1]

    m = k = rank = 0
    while True:
        positive, continuing = START.get((m, k), (0, 0))
        if rank < positive:
            return 1
        rank -= positive
        if rank >= continuing:
            return -1
        # Rank children first by new bit (0 before 1), then by the
        # parent's rank among continuing words of its weight.
        if read():
            rank += START.get((m, k - 1), (0, 0))[1]
        else:
            k += 1
        m += 1


def extract(bits, d=16, optimized=True):
    """Return (sign, flips) for an iterable of bits using the elementary rule.

    The deadline is 2L except at L=7 with the optimized size-16 startup,
    where it is 24. A finite input may run out of bits before a decision.
    """
    if d not in (8, 16):
        raise ValueError("Choose a block size of 8 or 16.")
    it = iter(bits)
    first = next(it)
    used = 1

    def read():
        nonlocal used
        used += 1
        return next(it) ^ first

    def result(sign):
        return (sign if first == 0 else -sign, used)

    if optimized and d == 16:
        outcome = startup16(read)
        if outcome:
            return result(outcome)
    else:
        for sign in (1, 1, -1):
            if read():
                return result(sign)
        m = 4
        while m < d:
            outcome = packet(read, m)
            if outcome:
                return result(1 if outcome == 2 else outcome)
            m *= 2

    # Level h holds a homogeneous block of length d * 2**h, encoded by
    # 0 (all zeros) or 2 (all ones). The first d zeros are already in place.
    stack = {0: 0}
    while True:
        outcome = packet(read, d)
        if outcome in (-1, 1):
            return result(outcome)
        height = 0
        while height in stack:
            left = stack.pop(height)
            if left != outcome:
                return result(1 if left == 0 else -1)
            height += 1
        stack[height] = outcome


def verify_startup16():
    """Check the table symbolically, then enumerate all 2**16 padded suffixes."""
    def choose(n, j):
        return comb(n, j) if 0 <= j <= n else 0

    def live(m, k):
        return START.get((m, k), (0, 0))[1]

    h = START_L
    horizon = START_HORIZON
    depth = horizon - h - 1
    assert len(START_SIGNS) == 15 and START_SIGNS[h - 1] == 0
    assert all(s in (-1, 1) for l, s in enumerate(START_SIGNS, 1) if l != h)
    assert len(START_COUNTS) == depth + 1
    assert len(START) == sum(map(len, START_COUNTS))
    assert all(0 <= k <= m <= depth for m, k in START)

    immediate = [
        sum(s * choose(horizon - 1 - l, j - l) for l, s in enumerate(START_SIGNS, 1))
        for j in range(horizon + 1)
    ]
    hist = immediate.copy()
    for m in range(depth + 1):
        for k in range(m + 1):
            w = 1 if m == 0 else live(m - 1, k) + live(m - 1, k - 1)
            a, c = START.get((m, k), (0, 0))
            assert a >= 0 and c >= 0 and a + c <= w
            assert m < depth or c == 0
            for j in range(horizon + 1):
                hist[j] += (2 * a + c - w) * choose(depth - m, j - h - k)
    assert hist == hist[::-1]
    print("Symmetric histogram:", hist)

    tally = [0] * (depth + 1)
    reached = {}
    for suffix in product((0, 1), repeat=depth):
        it = iter((0,) * (h - 1) + (1,) + suffix)
        sign = startup16(lambda: next(it))
        assert sign in (-1, 1)
        used = depth - len(list(it))
        tally[suffix.count(0)] += sign
        # Count each continuing prefix once by using only its all-zero padding.
        for m in range(used):
            if not any(suffix[m:]):
                key = (m, suffix[:m].count(0))
                reached[key] = reached.get(key, 0) + 1
    assert reached == {key: c for key, (_, c) in START.items() if c}
    for j, count in enumerate(hist):
        deferred = tally[j - h] if h <= j <= h + depth else 0
        assert immediate[j] + deferred == count
    for length, sign in enumerate(START_SIGNS, 1):
        if length == h:
            continue
        it = iter((0,) * (length - 1) + (1,))
        assert startup16(lambda: next(it)) == sign and not list(it)
    it = iter((0,) * 15)
    assert startup16(lambda: next(it)) == 0 and not list(it)
    print(f"Verified all {2**depth} suffixes at L={h} and all continuation counts.")


class Poly(tuple):
    """Exact polynomials with coefficients in ascending powers."""
    def __add__(self, other):
        return Poly(a + b for a, b in zip_longest(self, other, fillvalue=0))

    def __sub__(self, other):
        return self + (-1) * other

    def __mul__(self, other):
        result = [0] * (len(self) + len(other) - 1)
        for j, a in enumerate(self):
            for k, b in enumerate(other):
                result[j + k] += a * b
        return Poly(result)

    def __rmul__(self, scalar):
        return Poly(scalar * a for a in self)

    def __pow__(self, power):
        assert power >= 0
        result = Poly([1])
        for _ in range(power):
            result *= self
        return result


def startup_cost16(x, y):
    """Polynomial contribution of the L=7 continuation counts for one orientation."""
    return sum(
        (c * x**(START_L + k) * y**(1 + m - k) for (m, k), (_, c) in START.items()),
        Poly([0]),
    )


def positive_on_half(poly, grid):
    """Prove strict positivity on [0, 1/2] using integer arithmetic."""
    assert grid >= 2 and grid % 2 == 0
    n = len(poly) - 1
    while n > 0 and poly[n] == 0:
        n -= 1
    for i in range(grid // 2):
        # As t runs from 0 to infinity, X/Z covers the closed interval
        # [i/grid, (i+1)/grid], taking a limit at the right endpoint.
        X = Poly([i, i + 1])
        Z = Poly([grid, grid])
        # Horner evaluation of Z**n * poly(X/Z).
        out = Poly([poly[n]])
        factor = Poly([1])
        for j in range(n - 1, -1, -1):
            factor *= Z
            out = out * X + poly[j] * factor
        assert len(out) == n + 1 and min(out) > 0, (n, grid, i)
    return n


def upper_polynomials(d, optimized=False):
    """Return numerators for the overhead and its completion part, plus their denominator."""
    assert d in (8, 16) and (not optimized or d == 16)
    x, y = Poly([0, 1]), Poly([1, -1])
    one = Poly([1])

    def D(z):
        return sum((z**k for k in range(d)), Poly([0]))

    def f(z, m):
        if m == 8:
            return one + z + 5 * z**2 - 6 * (one - z) * z**3
        return one + z + 13 * z**2

    def fixed(p, q):
        if optimized:
            return startup_cost16(p, q)
        first = p**4 * q * (one + q)
        return first if d == 8 else first + p**8 * q * f(q, 8)

    def recurring(p, q):
        return p**d * f(q, d) * D(p)

    def completion(p, q):
        # Numerator of J_d(p,q) over D_d(p)**2.
        return (46 + 2 * d) * p**d * q**(d - 1) * D(p) + d * p**(2 * d) * q**(d - 2)

    dx, dy = D(x)**2, D(y)**2
    den = dx * dy
    local = (fixed(x, y) + fixed(y, x)) * den
    local += recurring(x, y) * dy + recurring(y, x) * dx
    tail = completion(x, y) * dy + completion(y, x) * dx
    return local + tail, tail, den


def certify_mean(d, target, grid, optimized=False):
    """Bound overhead for both completions. Symmetry reduces the check to [0, 1/2]."""
    num, _, den = upper_polynomials(d, optimized)
    n = positive_on_half(target.numerator * den - target.denominator * num, grid)
    print(
        f"d={d}: degree {n}, {grid//2} intervals, {(grid//2)*(n+1)} positive coefficients. "
        f"Overhead < {target}."
    )


def certify_completion_gap():
    """Each expected excess is between B and B+J, summed over both orientations."""
    _, tail, den = upper_polynomials(16, optimized=True)
    n = positive_on_half(3633 * den - 10**11 * tail, 2)
    print(f"d=16: degree {n}, {n+1} positive coefficients. Completion cost < 3.633e-8.")


def verify_blocks():
    for m in (4, 8, 16):
        hist = [0] * (m + 1)
        used = [0] * (m + 1)
        for word in product((0, 1), repeat=m):
            it = iter(word)
            sign = packet(lambda: next(it), m)
            cost = m - len(list(it))
            j = word.count(0)
            if j == m:
                assert sign == 0 and cost == m
            elif j == 0:
                assert sign == (1 if m == 4 else 2)
            else:
                assert sign in (-1, 1)
                hist[j] += sign
            if word[0] == 0 and j < m:
                assert cost == word.index(1) + 1
            if word[0] == 1:
                used[j] += cost - 1
        assert hist == [0] * (m + 1)
        for j in range(m):
            expected = comb(m - 1, j) + comb(m - 2, j)
            if m > 4:
                expected += (m - 3) * comb(m - 3, j)
            if m == 8 and j >= 1:
                expected -= 6 * comb(3, j - 1)
            assert used[j] == expected
        print(f"m={m}: {2**m} words checked, all mixed classes balanced, costs verified.")

    for d in (8, 16):
        check_sample_deadlines(d, False, 65)
        for word in product((0, 1), repeat=d):
            if len(set(word)) < 2:
                continue
            sign, cost = extract(word, d, False)
            other = extract([1 - x for x in word], d, False)
            assert other == (-sign, cost)
            assert cost <= 2 * word.index(1 - word[0])
        print(f"d={d}: startup, complement and sample deadlines verified.")


def check_sample_deadlines(d, optimized, maximum):
    """Exercise all initial lengths through maximum with a constant continuation."""
    for length in range(1, maximum + 1):
        bits = [0] * length + [1] * (3 * length + 30)
        sign, cost = extract(bits, d, optimized)
        assert extract([1 - x for x in bits], d, optimized) == (-sign, cost)
        limit = 24 if optimized and d == 16 and length == 7 else 2 * length
        assert length + 1 <= cost <= limit


def check_constants():
    """Finite arithmetic in the response, potential and rounding estimates."""
    radius = F(68, 100)
    masses = (comb(47, j) * F(j, 47)**j * (1 - F(j, 47))**(47 - j) for j in range(48))
    assert min(masses) > F(1, 10)
    assert 1 / (4 * radius * F(67, 100)**2) < F(82, 100)
    # Use pi > 3.14, sqrt(12) < 3.5 and sqrt(1000) < 32.
    assert F(10, 6) * 80 * 4 * 32 * F(5, 8)**47 < F(5, 10**6)
    assert F(35, 1) / F(628, 100) * 40 * 10 * F(67, 100)**47 < F(15, 10**6)
    assert F(8, 20000) + F(23, 10) * 20000 * 3 * F(5, 10**6)**2 < F(5, 10000)
    assert F(6, 20000) + F(23, 10) * 20000 * F(15, 10**6)**2 < F(4, 10000)
    for d in (8, 16):
        K = 56 if d == 8 else 67
        error = 21 * (1 / (4 * radius))**d / F(18, 100) + F(4, 10000) + (d - 1) * F(5, 10000)
        assert error < (F(44, 1000) if d == 8 else F(8, 1000))
        assert 4 - K * error > F(11, 10)
        n = 12 if d == 8 else 23
        for t in range(1, K // 2 + 1):
            incoming = sum(comb(n, r) for r in range(min(n, t) + 1))
            assert F(11, 10) * (1 + incoming) < F(992, 1000) * comb(K, t)
        assert F(11, 10) * (1 + 2**n) < F(992, 1000) * comb(K, K // 2)
    print("Contour response arithmetic, row slack, and rounding inequalities verified.")


def check_fair_input():
    """Compute the common local cost and bound both completions at p=1/2."""
    x = F(1, 2)
    den = sum(x**j for j in range(16))
    local = sum(c * x**(8 + m) for (m, _), (_, c) in START.items())
    local += x**16 * (1 + x + 13 * x**2) / den
    tail = x**31 * 78 / den + 16 * x**46 / den**2
    assert F(3037739, 10**6) < 3 + 2 * local < 3 + 2 * (local + tail) < F(3037740, 10**6)
    assert F(30377395, 10**7) < 3 + 2 * local
    print("At p=1/2 both completions have expected cost strictly between 3.0377395 and 3.037740.")


def main():
    verify_blocks()
    check_constants()
    certify_mean(8, F(1612, 10000), 64)
    certify_mean(16, F(1594, 10000), 64)
    verify_startup16()
    check_sample_deadlines(16, True, 129)
    certify_mean(16, F(967, 10000), 64, optimized=True)
    certify_completion_gap()
    check_fair_input()


if __name__ == "__main__":
    main()
