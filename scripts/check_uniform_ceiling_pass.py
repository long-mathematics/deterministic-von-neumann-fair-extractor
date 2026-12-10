#!/usr/bin/env python3
"""Verify finite fair-startup certificates using exact integer arithmetic.

The certificates are for 1 <= L < N only, with common horizon N.  They do
not prove an infinite extractor at either displayed coefficient.  Every
row gives the numbers of H-labelled read tails, grouped by the number of
symbols equal to the initial symbol, for the two initial orientations.
The independent verifier pads decisions and checks every Hamming class.

Only Python's standard library is used.  A mixed-integer search supplied
candidates; no solver or floating-point arithmetic is used here.
"""
from math import comb
import json

CERTIFICATES = ({'horizon': 16,
  'slope': (69, 50),
  'rows': [(0, (1,), (0,)),
           (0, (0,), (1,)),
           (1, (0, 1), (1, 0)),
           (1, (1, 1), (0, 0)),
           (1, (0, 1), (1, 0)),
           (2, (1, 0, 0), (0, 2, 1)),
           (2, (1, 0, 0), (0, 2, 1)),
           (3, (1, 0, 2, 1), (0, 3, 1, 1)),
           (3, (0, 0, 2, 1), (1, 3, 0, 1)),
           (3, (0, 3, 0, 1), (1, 0, 1, 1)),
           (4, (1, 0, 0, 0, 0), (0, 4, 3, 0, 0)),
           (3, (0, 0, 0, 0), (1, 3, 0, 0)),
           (2, (0, 0, 0), (1, 2, 0)),
           (1, (1, 0), (1, 0)),
           (0, (1,), (1,))]},
 {'horizon': 32,
  'slope': (37, 25),
  'rows': [(0, (1,), (0,)),
           (0, (0,), (1,)),
           (1, (1, 1), (0, 0)),
           (1, (1, 0), (0, 1)),
           (2, (1, 1, 0), (0, 2, 0)),
           (2, (0, 2, 1), (0, 1, 0)),
           (3, (0, 3, 1, 1), (0, 0, 1, 1)),
           (3, (0, 3, 2, 0), (0, 2, 0, 1)),
           (4, (0, 4, 6, 3, 1), (0, 0, 3, 0, 0)),
           (4, (1, 4, 6, 4, 0), (1, 3, 6, 0, 1)),
           (5, (0, 4, 9, 0, 2, 1), (1, 0, 10, 9, 5, 1)),
           (5, (1, 0, 8, 0, 3, 1), (1, 2, 9, 10, 5, 0)),
           (6, (0, 1, 3, 17, 15, 6, 0), (0, 0, 15, 20, 0, 3, 1)),
           (6, (1, 0, 14, 20, 15, 0, 0), (0, 6, 4, 0, 1, 0, 0)),
           (7, (1, 0, 2, 35, 0, 0, 3, 0), (1, 7, 21, 0, 33, 14, 2, 0)),
           (7, (0, 2, 21, 16, 0, 18, 0, 0), (1, 7, 0, 35, 35, 21, 0, 0)),
           (8, (0, 8, 18, 0, 65, 55, 23, 0, 1), (0, 6, 28, 54, 17, 0, 7, 0, 0)),
           (8, (1, 1, 1, 56, 67, 2, 28, 8, 0), (1, 1, 21, 6, 0, 4, 25, 0, 0)),
           (9, (1, 9, 4, 5, 0, 126, 0, 0, 0, 0), (0, 0, 0, 0, 21, 1, 0, 0, 0, 0)),
           (9, (1, 1, 1, 14, 1, 126, 69, 36, 1, 0), (1, 9, 9, 36, 121, 126, 80, 36, 8, 0)),
           (10,
            (1, 3, 0, 0, 0, 0, 86, 120, 45, 10, 0),
            (1, 1, 35, 117, 207, 252, 210, 120, 45, 6, 0)),
           (9, (1, 0, 0, 0, 43, 126, 84, 36, 9, 0), (1, 9, 36, 84, 126, 126, 84, 36, 9, 0)),
           (8, (0, 7, 4, 56, 70, 56, 28, 8, 0), (1, 8, 28, 56, 70, 56, 28, 8, 0)),
           (7, (1, 7, 21, 35, 35, 21, 7, 1), (1, 7, 21, 35, 35, 21, 7, 1)),
           (6, (1, 6, 15, 20, 15, 6, 1), (1, 6, 15, 20, 15, 6, 1)),
           (5, (1, 5, 10, 10, 5, 1), (1, 5, 10, 10, 5, 1)),
           (4, (1, 4, 6, 4, 1), (1, 4, 6, 4, 1)),
           (3, (1, 3, 3, 1), (1, 3, 3, 1)),
           (2, (1, 2, 1), (1, 2, 1)),
           (1, (1, 1), (1, 1)),
           (0, (1,), (1,))]})

def verify(cert):
    n = cert["horizon"]
    a, b = cert["slope"]
    rows = cert["rows"]
    if len(rows) != n - 1:
        raise AssertionError("Missing run-length rows")
    heads = [0] * (n + 1)
    packets = 0
    for length, (r, zero, one) in enumerate(rows, 1):
        deadline = length + 1 + r
        bound = min(n, (a * length + b - 1) // b)
        if not length + 1 <= deadline <= bound:
            raise AssertionError((length, deadline, bound))
        if len(zero) != r + 1 or len(one) != r + 1:
            raise AssertionError("Malformed packet row")
        padding = n - deadline
        for orientation, counts in enumerate((zero, one)):
            for j, positive in enumerate(counts):
                if not isinstance(positive, int) or not 0 <= positive <= comb(r, j):
                    raise AssertionError((length, orientation, j, positive))
                zeros_read = length + j if orientation == 0 else r - j + 1
                for extra_zeros in range(padding + 1):
                    heads[zeros_read + extra_zeros] += positive * comb(padding, extra_zeros)
                packets += 1
    for zeros, positive in enumerate(heads):
        total = comb(n, zeros) if 0 < zeros < n else 0
        if 2 * positive != total:
            raise AssertionError((zeros, positive, total))
    return {"horizon": n, "coefficient": f"{a}/{b}",
            "run_lengths": [1, n-1], "packet_counts_checked": packets,
            "hamming_classes_checked": n+1,
            "status": "exactly balanced finite startup"}


def main():
    print(json.dumps({"certificates": [verify(c) for c in CERTIFICATES],
        "scope": "Finite startup events only; the infinite uniform ceiling problem remains open."}, indent=2))


if __name__ == "__main__":
    main()
