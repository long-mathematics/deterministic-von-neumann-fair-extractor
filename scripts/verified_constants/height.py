"""Exact minimum polynomial heights in the C_opt enclosure. Python 3.10+."""
from fractions import Fraction as Q
from math import isqrt
from flint import fmpz_mat

N = 10**40
L = Q('1.3775246297516415785858472570018700196221')
U = L + Q(1, N)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def search(d, H):
    n = d+1
    m = [round(N*((L+U)/2)**j) for j in range(n)]
    err = sum(max(abs(v-N*t**j) for t in (L, U)) for j, v in enumerate(m))
    w = max(1, round(err))
    rows = [[w*int(i == j) for j in range(n)] + [m[i]] for i in range(n)]
    B = [[int(v) for v in r] for r in fmpz_mat(rows).lll().tolist()]
    assert all(v % w == 0 for row in B for v in row[:-1])
    assert all(dot(row[:-1], m) == w*row[-1] for row in B)
    assert abs(fmpz_mat([r[:-1] for r in B]).det()) == w**n
    # Gram-Schmidt with exact projections
    orth, norm, mu = [], [], []
    for r in B:
        c = [dot(r, u)/s for u, s in zip(orth, norm)]
        v = [Q(x)-sum(a*u[j] for a, u in zip(c, orth)) for j, x in enumerate(r)]
        norm.append(dot(v, v))
        orth.append(v)
        mu.append(c)
    powers = [[int(t*N)**j*N**(d-j) for j in range(n)] for t in (L, U)]
    z = [0]*n
    best = H+1
    witness = None

    def visit(i, used):
        nonlocal best, witness
        left = (best-1)**2*(n*w*w+err**2)-used
        if left < 0:
            return
        if i >= 0:
            shift = sum((mu[j][i]*z[j] for j in range(i+1, n)), Q(0))
            a, b = shift.numerator, shift.denominator
            k = isqrt(int(left*b*b/norm[i]))
            for t in range(-((k+a)//b), (k-a)//b+1):
                z[i] = t
                visit(i-1, used+norm[i]*(t+shift)**2)
            return
        coeff = [dot(z, col)//w for col in list(zip(*B))[:-1]]
        h = max(map(abs, coeff))
        if not 0 < h < best:
            return
        if dot(coeff, powers[0])*dot(coeff, powers[1]) <= 0:
            best, witness = h, coeff
        else:
            # Same signs suffice only after ruling out a stationary point.
            lo = sum(j*v*powers[int(v < 0)][j-1] for j, v in enumerate(coeff) if j)
            hi = sum(j*v*powers[int(v > 0)][j-1] for j, v in enumerate(coeff) if j)
            assert lo > 0 or hi < 0 or not any(coeff[1:])
    visit(n-1, Q(0))
    return best, witness


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    # Neighbors in b = C-1, checked independently of Sage.
    a, b, c, d = 0, 1, 1, 1
    while True:
        p, q = a+c, b+d
        if Q(p, q) < L-1:
            a, b = p, q
        elif Q(p, q) > U-1:
            c, d = p, q
        else:
            break
    assert b*c-a*d == 1 and Q(a,b) < L-1 <= Q(p,q) <= U-1 < Q(c,d)
    assert q == 60705787766937833811
    print("minimum denominator", q, "C numerator", p+q)
    targets = [11530421361407, 6453292063, 86346963, 2772377, 365855, 42900, 15757]
    for degree, target in enumerate(targets, 2):
        h, polynomial = search(degree, target)
        assert h == target and polynomial is not None
        print(degree, h, polynomial, flush=True)
