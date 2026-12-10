#!/usr/bin/env python3
"""Exact startup allowance for separate balance on the event 1 <= L < 16.

For C = 1+b, 0.3773 <= b <= 0.3777, the least D in T(L) <= C L + D
on this finite event is 4-8b. No assumptions on the tail or a full
infinite extractor follow without separate balance. Standard library only.

The lower test includes both orientations independently, with arbitrary
adaptive stopping padded out to the allowed per-level deadlines. A class of
c words at a deadline can contribute any signed count in {-c,-c+2,...,c}.
At a common horizon H a word having w zeros at time t contributes
binom(H-t,k-w) extensions to the k-zero class. The signed class counts
must all vanish because the H+1 polynomials p^k(1-p)^(H-k) are independent.
"""
from fractions import Fraction
from math import ceil, comb, floor

B_LO = Fraction(3773, 10000)
B_HI = Fraction(3777, 10000)
# Row L gives the positive counts on zero-initial words, indexed by j,
# the number of zero symbols read AFTER the first change. For reversed
# initial orientation flip the answer on the bitwise complement.
WITNESS = (
    (0,), (0,), (0, 1), (1, 1), (0, 1),
    (1, 0, 0), (1, 0, 0), (1, 0, 1, 1), (0, 1, 3, 1), (0, 3, 0, 1),
    (1, 0, 0, 0, 0), (0, 0, 0, 0), (0, 0, 0), (1, 0), (1,)
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def deadlines(strict):
    # C L + (4-8b) = L+4 + (L-8)b. Endpoint tests suffice by linearity.
    def bound(b, length):
        value = length + 4 + (length - 8) * b
        return ceil(value) - 1 if strict else floor(value)
    result = []
    for length in range(1, 16):
        t = bound(B_LO, length)
        require(t == bound(B_HI, length), "bracket crosses a threshold")
        result.append(t)
    return result


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def packets(times):
    horizon = max(times)
    for length, t in enumerate(times, 1):
        r = t - length - 1
        require(r >= 0, "stops before change")
        for orientation in (0, 1):
            for j in range(r + 1):
                zeros = length + j if orientation == 0 else 1 + r - j
                v = tuple(choose(horizon - t, k - zeros)
                          for k in range(1, horizon))
                yield (length, orientation, j), comb(r, j), v


def verify_upper():
    times = [length + len(row) for length, row in enumerate(WITNESS, 1)]
    require(len(times) == 15, "incomplete startup")
    require(all(x <= y for x, y in zip(times, deadlines(False))),
            "witness violates an allowed deadline")
    require(times[7] == 12, "wrong active constraint")
    signed = [0] * (max(times) - 1)
    for (length, orientation, j), c, v in packets(times):
        a = WITNESS[length - 1][j]
        require(0 <= a <= c, "invalid count")
        coeff = (2*a - c) * (1 - 2*orientation)
        signed = [x + coeff*y for x, y in zip(signed, v)]
    require(not any(signed), "nonzero signed coefficient")
    return times


def verify_lower():
    times = deadlines(True)
    h = max(times)
    rows = list(packets(times))
    remaining = [sum(c*v[k] for _, c, v in rows) for k in range(h - 1)]
    # Cross-check the total against all words except the two constant
    # length-16 prefixes, padded to the common horizon.
    require(remaining == [comb(h, k) - choose(h-16, k) - choose(h-16, k-16)
                          for k in range(1, h)], "bad partition")
    states = {(0,)*(h-1)}
    peak = 1
    for step, (label, c, v) in enumerate(rows, 1):
        remaining = [x - c*y for x, y in zip(remaining, v)]
        # A completion can change coordinate k by at most remaining[k].
        states = {
            tuple(x + a*y for x, y in zip(state, v))
            for state in states
            for a in range(-c, c+1, 2)
            if all(abs(x + a*y) <= rem
                   for x, y, rem in zip(state, v, remaining))
        }
        peak = max(peak, len(states))
        if not states:
            return times, peak, step, label
    raise ArithmeticError("strict allowance actually feasible")


if __name__ == "__main__":
    print("Balanced witness deadlines", verify_upper())
    ts, peak, step, label = verify_lower()
    print("Strict upper profile", ts)
    print("Peak states", peak)
    print("Empty after packet", step, "indexed by (L, orientation, j)", label)
    print("Separate-startup optimum for L=1,...,15 is 4-8b.")
