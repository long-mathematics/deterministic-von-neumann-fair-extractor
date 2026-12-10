"""Exclude polynomials at every real number in a rational interval by exact lattice bounds."""

import json
from fractions import Fraction
from pathlib import Path
from sage.all import QQ, ZZ, matrix, identity_matrix

L, U = (
    QQ(Fraction(s))
    for s in (
        "0.3775246297516415785858472570018700196221",
        "0.3775246297516415785858472570018700196222",
    )
)
X = (L + U) / 2
N = ZZ(10) ** 40
transforms = json.loads(
    (Path(__file__).with_name("witnesses") / "lattice.json").read_text()
)
heights = [
    38436551635637218712,
    9003995383158,
    1201745994,
    20640706,
    1022479,
    102231,
    18884,
    5041,
]
for degree in range(1, 9):
    dim = degree + 1
    coeff = matrix(ZZ, dim, 1, [(N * X**j + QQ(1) / 2).floor() for j in range(dim)])
    err = sum(
        max(abs(coeff[j, 0] - N * L**j), abs(coeff[j, 0] - N * U**j))
        for j in range(dim)
    )
    basis = identity_matrix(ZZ, dim).augment(coeff)
    T = matrix(ZZ, transforms[str(degree)])
    assert T.dimensions() == (dim, dim) and abs(T.det()) == 1
    reduced = T * basis
    orth, change = reduced.change_ring(QQ).gram_schmidt(orthonormal=False)
    assert change * orth == reduced and all(
        change[i, j] == 0 for i in range(dim) for j in range(i + 1, dim)
    )
    assert all(change[i, i] == 1 for i in range(dim))
    assert (orth * orth.transpose()).is_diagonal()
    shortest2 = min(row.dot_product(row) for row in orth.rows())
    ratio = shortest2 / (dim + err**2)
    H = ZZ(ratio.floor()).isqrt()
    if H * H == ratio:
        H -= 1
    assert H**2 * (dim + err**2) < shortest2
    assert H >= heights[degree - 1]
    print(degree, H)

# Consecutive Farey neighbors surrounding [L,U]. Their mediant is inside.
a, b, c, d = ZZ(0), ZZ(1), ZZ(1), ZZ(1)
while True:
    p, q = a + c, b + d
    if QQ(p) / q < L:
        k = ((L * b - a) / (c - L * d)).ceil() - 1
        a, b = a + k * c, b + k * d
    elif QQ(p) / q > U:
        k = ((c - U * d) / (U * b - a)).ceil() - 1
        c, d = c + k * a, d + k * b
    else:
        break
assert b * c - a * d == 1 and QQ(a) / b < L <= QQ(p) / q <= U < QQ(c) / d
assert q == b + d == 60705787766937833811
print("Farey neighbors", f"{a}/{b}", f"{c}/{d}")
print("Smallest possible denominator", q)
