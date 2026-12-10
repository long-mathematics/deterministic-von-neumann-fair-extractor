"""Bounded, geometry-guided PSLQ search for the fair-extraction capacity root.

Run with SageMath 10.9: sage -python entropy_pslq.py --output repeat.json
All stated height exclusions enclose the entire certified input box.
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import mpmath as mp
from sage.all import ComplexBallField, QQ, RealBallField, ZZ, identity_matrix, matrix

R = RealBallField(448)
CC = ComplexBallField(448)
mp.mp.dps = 105
BOUNDS = {
    "J": (
        "0.7408453366511568082867933262201881097060",
        "0.7408453366511568082867933262201881097062",
    ),
    "b": (
        "0.3775246297516415785858472570018700196221",
        "0.3775246297516415785858472570018700196222",
    ),
    "beta": (
        "0.44852830062458345088972473983209719",
        "0.44852830062458345088972473983209720",
    ),
    "area": (
        "0.4449252795145648371458090516940147695621",
        "0.4449252795145648371458090516940147695622",
    ),
}


def ball(lo, hi):
    return R((lo + hi) / 2, (hi - lo) / 2)


def endpoints(y):
    return y.lower().exact_rational(), y.upper().exact_rational()


def mpq(q):
    return mp.mpf(int(q.numerator())) / int(q.denominator())


def inputs(training):
    exact = {}
    for k, pair in BOUNDS.items():
        lo, hi = [QQ(Fraction(v)) for v in pair]
        if training:
            ten = ZZ(10) ** 28
            m = (((lo + hi) * ten / 2 + QQ(1) / 2).floor()) / ten
            lo, hi = m - QQ(1) / (2 * ten), m + QQ(1) / (2 * ten)
        exact[k] = (lo, hi)
    return exact


def root(f, lo, hi):
    lo, hi = QQ(lo), QQ(hi)
    assert f(R(lo)) < 0 and f(R(hi)) > 0
    for _ in range(310):
        mid = (lo + hi) / 2
        v = f(R(mid))
        if v < 0:
            lo = mid
        elif v > 0:
            hi = mid
        else:
            raise ArithmeticError("ambiguous bisection")
    return lo, hi


def geometry(training):
    ranges = inputs(training)
    b, beta, area = [ball(*ranges[k]) for k in ("b", "beta", "area")]
    one = R(1)
    pi = R.pi()
    A = R(2) ** (1 / (1 + b))
    lo, hi = [R(q) for q in ranges["b"]]

    # Monotone in x on the indicated ranges. U decreases and V increases with b.
    def endpoint(B):
        return root(lambda x: (x - 1) * x**B - 2, 2, 3)

    def unit(B):
        return root(lambda x: x - 2 * (B * x.log()).cosh(), 2, QQ(9) / 4)

    U = ball(endpoint(hi)[0], endpoint(lo)[1])
    V = ball(unit(lo)[0], unit(hi)[1])
    cosine = (17 - (2 * V**2 - 5) ** 2) / 8
    turn = cosine.arccos() / (2 * pi)
    corner = ((1 + b) * (A**2 - 1).sqrt()).arctan() / pi
    m = (1 - 1 / U**2) * (1 - 1 / A**2)

    def K(m):
        return pi / (2 * one.agm((1 - m).sqrt()))

    def tau(m):
        return K(1 - m) / K(m)

    tau0 = tau(R(2) / 3)
    T = tau(m)
    sid = (R(7).sqrt() + R(3).sqrt()) / 2
    unit4 = (sid + (sid**2 - 4).sqrt()) / 2
    phi = (1 + R(5).sqrt()) / 2
    g = {
        "1": one,
        "b": b,
        "C": 1 + b,
        "beta": beta,
        "b0": area,
        "pi": pi,
        "L2": R(2).log(),
        "L3": R(3).log(),
        "L5": R(5).log(),
        "Lphi": phi.log(),
        "LS4": sid.log(),
        "Lu4": unit4.log(),
        "Lsilver": (1 + R(2).sqrt()).log(),
        "A": A,
        "U": U,
        "V": V,
        "splus": A**2 / 4,
        "sminus": -(U**2 - 1) / 4,
        "unitTurn": turn,
        "unitTrace": 2 * cosine,
        "cornerTurn": corner,
        "cornerTrace": 2 * (2 * pi * corner).cos(),
        "angleExponent": 1 / (2 * (1 - corner)),
        "m": m,
        "tau": T,
        "tauSq": T**2,
        "nome": (-pi * T).exp(),
        "Kcrit/pi": K(m) / pi,
        "K0/pi": K(R(2) / 3) / pi,
        "Klem/pi": K(one / 2) / pi,
        "tau0": tau0,
        "Lpi": pi.log(),
        "LGquarter": (one / 4).gamma().log(),
        "LGthird": (one / 3).gamma().log(),
        "Cl3": (CC(0, 1) * CC.pi() / 3).exp().polylog(2).imag(),
        "Catalan": CC(0, 1).polylog(2).imag(),
        "LB": b.log(),
        "LC": (1 + b).log(),
        "UAlogRatio": U.log() / A.log(),
        "logNegPos": ((U**2 - 1) / A**2).log(),
        "expb": b.exp(),
        "pow2b": R(2) ** b,
        "pow3b": R(3) ** b,
        "pow5b": R(5) ** b,
        "powPhib": phi**b,
        "powS4b": sid**b,
        "logU": U.log(),
        "logV": V.log(),
        "logA": A.log(),
    }

    def binary_entropy(p):
        return -(p * p.log() + (1 - p) * (1 - p).log()) / g["L2"]

    def inverse_entropy(value):
        yl, yu = endpoints(value)

        def solve(p):
            return root(lambda t: binary_entropy(t) - R(p), QQ(1) / 1000, QQ(1) / 2)

        return ball(solve(yl)[0], solve(yu)[1])

    def algebraic(f, l, r):
        return ball(*root(f, l, r))

    rates = {"rate": 1 / (1 + b), "1-b": 1 - b, "1-rate": 1 - 1 / (1 + b)}
    g.update(rates)
    punit = V ** (-1 - b)
    pminus = (U - 1) / (2 * U)
    g.update(
        {
            "punit": punit,
            "hunit": binary_entropy(punit),
            "hminus": binary_entropy(pminus),
            "muLow": A.arccosh(),
            "muHigh": U.arccosh(),
            "muRatio": U.arccosh() / A.arccosh(),
            "Lbronze": (2 + R(3).sqrt()).log(),
            "L7": R(7).log(),
            "Lplastic": algebraic(lambda x: x**3 - x - 1, 1, 2).log(),
            "Ltrib": algebraic(lambda x: x**3 - x**2 - x - 1, 1, 2).log(),
            "Ltetr": algebraic(lambda x: x**4 - x**3 - x**2 - x - 1, 1, 2).log(),
            "Llehmer": algebraic(
                lambda x: x**10 + x**9 - x**7 - x**6 - x**5 - x**4 - x**3 + x + 1,
                QQ(117) / 100,
                QQ(118) / 100,
            ).log(),
            "Mtriangle": g["Cl3"] / pi,
            "Mfour": 7 * R(3).zeta() / (2 * pi**2),
            "Mgrid": 4 * g["Catalan"] / pi,
        }
    )
    for name in ["b", "rate", "1-b", "1-rate"]:
        g["invH_" + name] = inverse_entropy(g[name])
    for d in [3, 5, 8]:
        g["H1/" + str(d)] = binary_entropy(one / d)
    assert (punit + V ** (-1 + b) - 1).contains_zero()
    assert (
        binary_entropy(punit) * g["L2"] - (1 + b * (2 * punit - 1)) * V.log()
    ).contains_zero()
    J = ball(*ranges["J"])
    g.update({"J": J, "lossSmall": (1 + b) * J, "lossLarge": (1 - b) * J})
    return g


def models(g):
    models = {}

    def add(family, label, entries):
        key = family + "/" + label
        assert key not in models
        names, values = zip(*entries)
        models[key] = (names, values)

    def vector(names):
        return [(n, g[n]) for n in names]

    def ratios(fam, names, b="b"):
        add(
            fam,
            ",".join(names),
            [(b + "*" + k, g[b] * g[k]) for k in names] + vector(names),
        )

    logs = ["L2", "L3", "L5", "Lphi", "LS4", "Lu4"]
    for n in range(1, len(logs) + 1):
        for ns in combinations(logs, n):
            ratios("log-ratio", ns)
    for ns in [("L2", "L3", "Lsilver"), ("L2", "L5", "Lsilver", "Lphi")]:
        ratios("log-ratio", ns)
    for ns in [
        ("1", "K0/pi", "tau0"),
        ("1", "Klem/pi", "K0/pi", "tau0"),
        ("1", "Cl3", "Catalan", "pi"),
        ("L2", "L3", "Lpi", "LGthird", "LGquarter"),
        ("1", "pi", "Klem/pi"),
        ("1", "pi", "L2", "L3"),
    ]:
        ratios("reference-ratio", ns)
    for v in ["LB", "LC", "logV", "logU", "logA", "logNegPos"]:
        for ns in [logs[:4], logs, ["Lpi", "LGthird", "LGquarter", "L2", "L3"]]:
            add("log-linear", v + ":" + ",".join(ns), vector([v] + ns))
    # Geometric transforms may be simpler algebraic numbers than b itself.
    for v in [
        "A",
        "U",
        "V",
        "splus",
        "sminus",
        "cornerTurn",
        "angleExponent",
        "unitTurn",
        "unitTrace",
        "cornerTrace",
        "m",
        "tau",
        "tauSq",
        "nome",
        "UAlogRatio",
        "expb",
        "pow2b",
        "pow3b",
        "pow5b",
        "powPhib",
        "powS4b",
    ]:
        for d in (1, 2, 3, 4, 6, 8):
            add(
                "polynomial",
                f"{v}:{d}",
                [(f"{v}^{j}", g[v] ** j) for j in range(d + 1)],
            )
    # Bivariate polynomial models allow both implicit low-degree formulas and ratios.
    for v in [
        "tau0",
        "K0/pi",
        "Klem/pi",
        "m",
        "tau",
        "Kcrit/pi",
        "unitTurn",
        "cornerTurn",
        "UAlogRatio",
        "beta",
        "b0",
    ]:
        for db, dc in [(1, 2), (2, 2)]:
            add(
                "bivariate",
                f"{v}:{db},{dc}",
                [
                    (f"b^{i}*{v}^{j}", g["b"] ** i * g[v] ** j)
                    for i in range(db + 1)
                    for j in range(dc + 1)
                ],
            )
    add("thresholds", "affine", vector(["1", "b", "beta", "b0"]))
    add(
        "thresholds",
        "mixed",
        vector(["1", "b", "beta", "b0"])
        + [("b*beta", g["b"] * g["beta"]), ("b*b0", g["b"] * g["b0"])],
    )
    for v in ["b", "cornerTurn", "unitTurn", "m", "tau", "UAlogRatio"]:
        add("periods", v, vector([v, "1", "pi", "K0/pi", "Klem/pi", "tau0"]))
    for v in ["b", "cornerTurn", "unitTurn"]:
        # Direct test of rational linear combinations of familiar angles/periods.
        add(
            "angle-logs",
            v,
            [(v + "*pi", g[v] * g["pi"])] + vector(["pi", "L2", "L3", "Lphi"]),
        )
    for v in [
        "punit",
        "hunit",
        "hminus",
        "muRatio",
        "invH_b",
        "invH_rate",
        "invH_1-b",
        "invH_1-rate",
    ]:
        for d in (1, 2, 3, 4, 6, 8):
            add(
                "source-polynomial",
                f"{v}:{d}",
                [(f"{v}^{j}", g[v] ** j) for j in range(d + 1)],
            )
    for v in ["b", "rate"]:
        for ns in [
            ("1", "L2", "L3", "L5", "Lphi"),
            ("1", "H1/3", "H1/5", "H1/8"),
            ("1", "Lphi", "Lplastic", "Ltrib", "Ltetr"),
            ("1", "Mtriangle", "Mfour", "Mgrid", "Llehmer"),
            ("1", "muLow", "muHigh", "Lbronze", "Lsilver"),
        ]:
            add("source-linear", v + ":" + ",".join(ns), vector([v] + list(ns)))
        for ns in [
            ("1", "H1/3", "H1/5", "H1/8"),
            ("L2", "Lphi", "Lplastic", "Ltrib", "Ltetr"),
            ("L2", "Mtriangle", "Mfour", "Mgrid", "Llehmer"),
            ("L2", "L3", "Lsilver", "Lbronze"),
        ]:
            add(
                "source-ratio",
                v + ":" + ",".join(ns),
                [(v + "*" + k, g[v] * g[k]) for k in ns] + vector(ns),
            )
        for ns in [
            ("Lphi", "Lplastic", "Ltrib"),
            ("Mtriangle", "Mfour", "Mgrid"),
            ("Llehmer", "Lphi", "Lplastic"),
        ]:
            # Natural-log entropies converted to bits via log 2.
            add(
                "bit-entropies",
                v + ":" + ",".join(ns),
                [(v + "*L2", g[v] * g["L2"])] + vector(["L2", *ns]),
            )
    for k in ["punit", "hunit", "hminus", "muRatio"]:
        add("entropy-geometry", k, vector([k, "1", "b", "H1/3", "H1/5", "H1/8"]))
    for v in [
        "Lphi",
        "Lplastic",
        "Ltrib",
        "Ltetr",
        "Llehmer",
        "Mtriangle",
        "Mfour",
        "Mgrid",
    ]:
        ratios("code-log-pair", ["L2", v])
    for k in ["J", "lossSmall", "lossLarge"]:
        for ns in [
            ["L2", "L3", "L5", "Lphi"],
            ["L2", "Mtriangle", "Mfour", "Mgrid"],
            ["1", "K0/pi", "Klem/pi", "tau0"],
            ["Lpi", "LGquarter", "LGthird", "L2", "L3"],
            ["L2", "Lphi", "Lplastic", "Ltrib", "Ltetr"],
        ]:
            add("harmonic-mean", k + ":" + ",".join(ns), vector([k] + ns))
        for d in [1, 2, 3, 4, 6, 8]:
            z = g[k].exp()
            add(
                "harmonic-growth",
                f"exp({k}):{d}",
                [(f"exp({k})^{j}", z**j) for j in range(d + 1)],
            )
    return models


def midpoint_and_error(xs):
    boxes = [endpoints(x) for x in xs]
    return ([(l + r) / 2 for l, r in boxes], [(r - l) / 2 for l, r in boxes])


def pslq(xs, H):
    centers, errors = midpoint_and_error(xs)
    vals = [mpq(v) for v in centers]
    norm = mp.sqrt(sum(v * v for v in vals))
    # mpmath normalizes the input vector to Euclidean norm 1. A true relation
    # has midpoint residual bounded by H times the sum of input radii.
    tol = max(mp.mpf("1e-83"), 2 * H * mpq(sum(errors)) / norm)
    sol = mp.pslq(vals, tol=tol, maxcoeff=H + 1, maxsteps=12000)
    return None if sol is None else [int(i) for i in sol]


def certificate(xs):
    centers, errors = midpoint_and_error(xs)
    n = len(xs)
    # Search for a useful lattice scale near the reciprocal input uncertainty.
    exponent = min(84, int(mp.floor(-mp.log10(mpq(sum(errors))))))
    best = -1
    for exp in [exponent - 1, exponent, exponent + 1]:
        N = ZZ(10) ** exp
        m = [(N * v + QQ(1) / 2).floor() for v in centers]
        delta = sum(abs(mi - N * c) + N * e for mi, c, e in zip(m, centers, errors))
        B = identity_matrix(ZZ, n).augment(matrix(ZZ, n, 1, m))
        red, T = B.LLL(transformation=True)
        assert abs(T.det()) == 1 and T * B == red
        orth, U = red.change_ring(QQ).gram_schmidt(orthonormal=False)
        assert U * orth == red and all(U[i, i] == 1 for i in range(n))
        assert all(U[i, j] == 0 for i in range(n) for j in range(i + 1, n))
        gram = orth * orth.transpose()
        assert gram.is_diagonal()
        ratio = min(gram.diagonal()) / (n + delta**2)
        h = ZZ(ratio.floor()).isqrt()
        if h * h == ratio:
            h -= 1
        if h > best:
            best, scale = int(h), int(exp)
    return best, scale


def farey(x):
    l, r = endpoints(x)
    a, b, c, d = ZZ(0), ZZ(1), ZZ(1), ZZ(1)
    assert 0 < l < r < 1
    while True:
        p, q = a + c, b + d
        if QQ(p) / q < l:
            k = ((l * b - a) / (c - l * d)).ceil() - 1
            a, b = a + k * c, b + k * d
        elif QQ(p) / q > r:
            k = ((c - r * d) / (r * b - a)).ceil() - 1
            c, d = c + k * a, d + k * b
        else:
            break
    assert b * c - a * d == 1 and QQ(a) / b < l <= QQ(p) / q <= r < QQ(c) / d
    return {"neighbors": [f"{a}/{b}", f"{c}/{d}"], "smallest_denominator": int(q)}


def check_short_monic_vectors(U, gram, T, limits, cap, xs, budget=5000):
    """Verify every vector in the enclosing ball if the exact enumeration fits."""
    n = len(limits)
    z = [ZZ(0)] * n
    visits = 0

    def walk(j, left):
        nonlocal visits
        visits += 1
        if visits > budget:
            return False
        if j < 0:
            a = [sum(z[i] * T[i, k] for i in range(n)) for k in range(n)]
            if a[-1] != 1 or any(abs(ai) > h for ai, h in zip(a, limits)):
                return True
            return not sum(ai * t for ai, t in zip(a, xs)).contains_zero()
        center = sum((z[i] * U[i, j] for i in range(j + 1, n)), QQ(0))
        p, q = center.numerator(), center.denominator()
        sq = left * q * q / gram[j, j]
        r = ZZ(sq.floor()).isqrt()
        low = ((-r - p) / q).ceil()
        high = ((r - p) / q).floor()
        for value in range(low, high + 1):
            z[j] = ZZ(value)
            remainder = left - (value + center) ** 2 * gram[j, j]
            assert remainder >= 0
            if not walk(j - 1, remainder):
                return False
        return True

    success = walk(n - 1, QQ(cap))
    return success, visits


def spectral_radius_test(x, n):
    """Exclude characteristic polynomials whose spectral radius is x."""
    from sage.all import binomial, lcm

    xs = [x**j for j in range(n + 1)]
    centers, errors = midpoint_and_error(xs)
    limits = [(binomial(n, j) * xs[n - j]).upper().floor() for j in range(n + 1)]
    start = int(mp.floor(-mp.log10(mpq(sum(errors)))))
    for exp in [start - 1, start, start + 1, start + 2, start + 3]:
        N = ZZ(10) ** exp
        col = [(N * t + QQ(1) / 2).floor() for t in centers]
        error = sum(
            h * (abs(k - N * t) + N * e)
            for h, k, t, e in zip(limits, col, centers, errors)
        )
        last = max(ZZ(1), error.ceil())
        scale = lcm(limits + [last])
        B = matrix(ZZ, n + 1, n + 2)
        for j in range(n + 1):
            B[j, j] = scale // limits[j]
            B[j, n + 1] = col[j] * (scale // last)
        red, T = B.LLL(transformation=True)
        assert abs(T.det()) == 1 and T * B == red
        orth, U = red.change_ring(QQ).gram_schmidt(orthonormal=False)
        assert U * orth == red and all(U[i, i] == 1 for i in range(n + 1))
        assert all(U[i, j] == 0 for i in range(n + 1) for j in range(i + 1, n + 1))
        G = orth * orth.transpose()
        assert G.is_diagonal()
        cap = (n + 2) * scale**2
        if min(G.diagonal()) > cap:
            return dict(scale_exponent=int(exp), enumeration_nodes=0)
        ok, visited = check_short_monic_vectors(U, G, T, limits, cap, xs)
        if ok:
            return dict(scale_exponent=int(exp), enumeration_nodes=visited)
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions for certificate checks.")
    training = models(geometry(True))
    g = geometry(False)
    full = models(g)
    # Rounded 28-place inputs and extra unused log columns give positive controls.
    controls = {}
    for label, digits, terms, expected in [
        (
            "dyadic",
            "0.5979874356654401497450265020",
            ["L5", "L2", "L3", "L5", "Lphi"],
            [1, 0, 0, 0, -2],
        ),
        (
            "grouped",
            "0.5505201989559363633060895396",
            ["LS4", "Lu4", "LS4", "L2", "Lphi"],
            [1, -1, 0, 0, 0],
        ),
    ]:
        mid = QQ(Fraction(digits))
        target = R(mid, QQ(1) / (2 * ZZ(10) ** 28))
        sol = pslq([target * g[terms[0]]] + [g[k] for k in terms[1:]], 100)
        assert sol == expected or sol == [-i for i in expected]
        controls[label] = {"rounded_offset": digits, "factors": terms, "relation": sol}
    records = []
    for name, (names, xs) in full.items():
        trnames, train = training[name]
        assert names == trnames
        n = len(xs)
        H = min(10**6, 10 ** max(1, 33 // n))
        candidates = []
        for stage, data in [("28 places", train), ("full interval", xs)]:
            sol = pslq(data, H)
            if sol is not None:
                residual = sum(k * x for k, x in zip(sol, xs))
                lower, upper = endpoints(residual)
                candidates.append(
                    {
                        "stage": stage,
                        "relation": sol,
                        "residual": str(residual),
                        "zero_in_interval": bool(lower <= 0 <= upper),
                    }
                )
        height, scale = certificate(xs)
        records.append(
            dict(
                model=name,
                basis=list(names),
                pslq_height=H,
                certified_height=height,
                scale_exponent=scale,
                candidates=candidates,
            )
        )
    report = {
        "bounds": BOUNDS,
        "reference_controls": controls,
        "unit_circle_turn": str(g["unitTurn"]),
        "unit_circle_farey": farey(g["unitTurn"]),
        "corner_turn": str(g["cornerTurn"]),
        "corner_farey": farey(g["cornerTurn"]),
        "critical_cross_ratio": str(g["m"]),
        "unit_sum": str(g["V"]),
        "source_angles_and_biases": {
            k: {"value": str(g[k]), **farey(g[k])}
            for k in ["punit", "invH_b", "invH_rate", "invH_1-b", "invH_1-rate"]
        },
        "rows": records,
    }
    report["spectral_radius_exclusions"] = {}
    for key in ["pow2b", "A"]:
        exclusions = {}
        for degree in range(8, 16):
            exp = spectral_radius_test(g[key], degree)
            if exp is None:
                break
            exclusions[str(degree)] = exp
        report["spectral_radius_exclusions"][key] = exclusions
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(len(records), "models")
    for stage in ("28 places", "full interval"):
        print(stage, "candidates:", sum(c["stage"] == stage for r in records for c in r["candidates"]))
    print("unit circle:", report["unit_circle_turn"], report["unit_circle_farey"])
    print("controls:", controls)
    print(
        "accepted interval candidates:",
        sum(h["zero_in_interval"] for r in records for h in r["candidates"]),
    )


if __name__ == "__main__":
    main()
