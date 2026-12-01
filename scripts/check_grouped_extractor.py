"""Construct finite grouped-block signings and check every Hamming-weight class.

Python 3.10+. Run without -O. Give the path to scripts/verify_glazer_critical.py in the cited
repository at 6c5b433. Only its character recurrence and lattice rounding are
used. The final type-count check is independent of both routines.

    python check_grouped_extractor.py path/to/verify_glazer_critical.py 4 16 64 256
    python check_grouped_extractor.py path/to/verify_glazer_critical.py 1024 --reserve-only
    The optional --beta argument tests an alternative slope on finite blocks.
"""
import argparse
from fractions import Fraction
import hashlib
import importlib.util
from math import comb
from pathlib import Path


def check_analytic_constants():
    """Rational certificates for the two analytic estimates in the note."""
    f = Fraction
    lower_root, upper_root = f(22360679, 10**7), f(22360680, 10**7)
    assert lower_root**2 < 5 < upper_root**2
    r = f(9, 4)
    h = r / (1+r)**2
    g = h * (5-r*r)**2 / (40*r*r)
    assert (2/(r-1))**200 < r**117
    assert r**317 < 4**200
    assert (f(5, 4)*r*r) < f(83, 25)**2 * f(27, 10) * h
    assert (((1+r)/2)/(1-g))**200 < f(809, 800)**200 * r**117
    for d in (32, 63):
        assert f(809, 800)**(2*d)*f(83, 25)**2 < d*f(199, 200)**64
    assert 32*24*4096*f(199, 200)**4096 < f(1, 200)
    for v in (0, f(13, 25)):
        lam = f(2, 3)
        margin = (lower_root - f(1, 32) - (upper_root-1)*v
                  - (1+f(1, 32)-v)/lam - upper_root*v*lam)
        assert margin > f(1, 100)
    for z in (f(4, 5), f(27, 25)):
        assert (5-z*z)**2 > 20*z*(1+z)**2 / 31
    z = f(27, 25)
    upper_base = ((1+z)/2)**25 / z**13
    assert upper_base < 1
    assert (300*z/(z-1))**25 * upper_base**4096 * ((5-z*z)/4)**3200 < 1
    z = f(4, 5)
    assert ((1+z)/2)**32 * ((5-z*z)/4) < z**8 / 4
    assert 6*f(1, 4)**128 < f(1, 1000)

    # Positive Bernstein coefficients put the entire bad set inside a
    # disk of radius strictly less than one in the reciprocal s-plane.
    left, right = f(92903, 100000), f(95761, 100000)
    assert left**13 * (1+2*left**3) < 1 < 2*right**16
    coefficients = {0: -30, 16: 120, 26: 30, 32: -29, 42: -60,
                    48: -182, 52: -100, 58: 60, 64: 91}
    # Both sides are polynomials of degree at most 64. Check the expansion
    # independently before using its Bernstein coefficients.
    c = f(3, 10)
    for point in range(1, 66):
        u = f(point)
        y = u**(-13) - u**3
        real_p = (1 + u**6 - y*y)/2
        real_s = real_p - 2*real_p**2 + u**6
        gap = 2*c*real_s + (1-c*c)*u**6*y*y - 1
        assert sum(value*u**j for j, value in coefficients.items()) == 100*u**52*gap
    power = [(right-left)**i * sum(value * comb(j, i) * left**(j-i)
                                  for j, value in coefficients.items() if j >= i)
             for i in range(65)]
    bernstein = [sum(power[i] * f(comb(j, i), comb(64, i))
                     for i in range(j+1)) for j in range(65)]
    assert min(bernstein) > f(36, 1000)
    print("Analytic constants and all 65 disk-containment coefficients passed", flush=True)


def load_reference(path):
    fingerprint = hashlib.sha256(path.read_bytes()).hexdigest()
    if fingerprint != "07801d62aedf91b87e122bd96f53a9bd450d64dd4e265caaff364f3da0dced61":
        raise ValueError("Expected the manuscript's exact reference verifier")
    spec = importlib.util.spec_from_file_location("reference_verifier", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def seed_coefficients(m, k):
    """Numerators of ((1+u)/2)^(m-1) ((5-u^2)/4)^k."""
    a = m - 1
    coefficients = [0] * (a + 2 * k + 1)
    row = [comb(a, j) for j in range(a + 1)]
    for i in range(k + 1):
        factor = (-1) ** i * comb(k, i) * 5 ** (k - i)
        for j, term in enumerate(row):
            coefficients[2 * i + j] += factor * term
    return coefficients


def folded_rows(n, reads):
    k = max(1, n // 32)
    common_bits = (2 * n - k - 1) + 2 * k
    rows = [[0] * (read + 1) for read in reads]
    for m in range(n, 2 * n, k):
        level = m - n
        coefficients = seed_coefficients(m, k)
        # The accumulated signed value at u=1 fixes the sign at this seed.
        sign = -1 if sum(rows[level]) > 0 else 1
        scale = sign * (1 << (common_bits - (m - 1 + 2 * k)))
        while coefficients:
            read = reads[level]
            row = rows[level]
            for t, value in enumerate(coefficients):
                row[min(t, read)] += scale * value
            if len(coefficients) <= read + 1:
                break
            residual = [0] * (len(coefficients) - 1)
            suffix = 0
            for t in range(len(residual) - 1, read - 1, -1):
                suffix += coefficients[t + 1]
                residual[t] = -2 * suffix
            coefficients = residual
            level += 1
    return rows, 1 << common_bits


def check_real_reserve(n, unread, reads, weights, denominator):
    """Use the swap bound to certify the hypotheses of integer rounding."""
    least = None
    for i, (read, row) in enumerate(zip(reads, weights)):
        if abs(sum(row)) > denominator or abs(sum(row[::2])-sum(row[1::2])) > denominator:
            raise ArithmeticError(f"Real packet boundary failed at {n+i}")
        if any(row):
            if read < 2 or i >= len(reads)-2:
                raise ArithmeticError("Nonzero final center")
            factor = read * (read-1)
            weighted = sum(abs(w)*(factor-2*t*(read-t)) for t, w in enumerate(row))
            margin = Fraction(factor*denominator-weighted, (read-1)*denominator)
            if margin <= 5:
                raise ArithmeticError(f"Interior reserve insufficient at {n+i}")
            least = margin if least is None else min(least, margin)
        elif 1 < read < 5 and (i == 0 or unread[i-1] or unread[i]):
            raise ArithmeticError("Small interior capacity outside the zero tail")
    if sum(weights[0]) != denominator:
        raise ArithmeticError("First lower packet must be +1")
    print(f"N={n}, all real boundaries and reserves certified, "
          f"nonzero-row interior reserve at least {int(least)}", flush=True)


def packet_center(reference, reads, weights, denominator):
    center = []
    for i, (read, terms) in enumerate(zip(reads, weights)):
        numerators = [0] * (read + 1)
        for t, value in enumerate(terms):
            if value:
                character = reference.parity_character_polynomial(read, t)
                for r, count in enumerate(character):
                    numerators[r] += value * count
        center.append([Fraction((-1) ** (i + r) * v, denominator)
                       for r, v in enumerate(numerators)])
    return center


def check_types(n, unread, reads, rows):
    """Expand all signed zero-run counts and subtract their reflections."""
    counts = []
    sites = 0
    for i, (read, row) in enumerate(zip(reads, rows)):
        if len(row) != read + 1:
            raise ArithmeticError("Wrong packet count")
        drop = unread[i - 1] - unread[i] if i else 0
        for _ in range(drop):
            counts = [a + b for a, b in zip([0] + counts, counts + [0])]
        counts += [0] * max(0, i + len(row) - len(counts))
        for r, signed in enumerate(row):
            capacity = comb(read, r)
            if type(signed) is not int or abs(signed) > capacity or (capacity - signed) % 2:
                raise ArithmeticError(f"Capacity or parity failed at {(i, r)}")
            counts[i + r] += (-1) ** (i + r) * signed
            sites += 1
    if unread[-1] != 0:
        raise ArithmeticError("Incomplete padding")
    by_weight = [0] * n + counts
    by_weight += [0] * (4 * n + 1 - len(by_weight))
    if len(by_weight) != 4 * n + 1 or by_weight != by_weight[::-1]:
        raise ArithmeticError("Nonzero signed Hamming-weight discrepancy")
    return sites


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verifier", type=Path)
    parser.add_argument("blocks", type=int, nargs="+")
    parser.add_argument("--beta", type=Fraction, default=Fraction(117, 200))
    parser.add_argument("--reserve-only", action="store_true",
                        help="Check real centers and rounding reserves without materializing the integer signing")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O so all exact checks execute")
    check_analytic_constants()
    reference = load_reference(args.verifier)
    for n in args.blocks:
        if n < 4 or n & (n - 1):
            parser.error("Each block start must be a power of two at least 4")
        if not 0 < args.beta < 1:
            parser.error("Require 0 < beta < 1")
        levels = range(n, 4 * n)
        reads = [min(4 * n - length - 1, (args.beta.numerator * length - 1) // args.beta.denominator) for length in levels]
        unread = [4 * n - length - 1 - read for length, read in zip(levels, reads)]
        weights, denominator = folded_rows(n, reads)
        if args.reserve_only:
            check_real_reserve(n, unread, reads, weights, denominator)
            continue
        center = packet_center(reference, reads, weights, denominator)
        rows, _ = reference.integral_rounding(len(reads), unread, reads, center)
        sites = check_types(n, unread, reads, rows)
        print(f"N={n}, beta={args.beta}, {sites:,} packet sites, "
              f"{4*n+1:,} weight classes, all balanced", flush=True)


if __name__ == "__main__":
    main()
