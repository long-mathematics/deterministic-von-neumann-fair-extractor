"""Check an interior harmonic approximation by validated Chebyshev interpolation."""

from pathlib import Path
import json, math
from sage.all import RealIntervalField, ComplexIntervalField, QQ
from functools import lru_cache


def verify_boundary_data(path, expected_b, expected_domain, *, log_sum=False, tolerance=None):
    """Bound the error of H(0) for boundary values log|z| or log S on Omega."""
    data = json.loads(Path(path).read_text())
    assert data["b"] == expected_b and data.get("domain", "Omega") == expected_domain
    fractional = "exponents" in data
    precision = 768 if fractional else 430
    R = RealIntervalField(precision)
    C = ComplexIntervalField(precision)
    b = R(data["b"])
    degree = data["degree"]
    coeff = [R(x) for x in data["coef"]]
    poles = [R(x) for x in data.get("poles", [])]
    exponents = data.get("exponents", [])
    assert fractional == (expected_domain == "Omega") and degree >= 1
    assert len(coeff) == 1 + degree + len(poles) + len(exponents) and all(
        d > 0 for d in poles
    )
    weights = [a * d for a, d in zip(coeff[degree + 1 :], poles)]
    S0 = R(2) ** (1 / (1 + b))
    s_tip = S0 * S0 / 4
    exterior = data.get("domain", "Omega") == "K"
    tip = 1 / s_tip if exterior else s_tip
    if fractional:
        assert not exterior
        alpha = R.pi() / (2 * (R.pi() - ((1 + b) * (S0 * S0 - 1).sqrt()).arctan()))
        jmax = max(j for j, k in exponents)
        kmax = max(k for j, k in exponents)
        assert all(j >= 1 and k >= 0 for j, k in exponents)
        h0 = coeff[0] + sum(coeff[degree + 1 :])
    else:
        h0 = coeff[0] + sum(w / (tip + d) for w, d in zip(weights, poles))
    if log_sum and expected_domain != "Omega":
        raise ValueError("The log S witness uses the domain Omega.")
    if tolerance is None:
        tolerance = abs(h0)
    assert tolerance > 0

    # The upper endpoint of the full boundary arc solves h(v)=1.
    def h_real(v):
        return S0 * ((1 + v) - (1 + v) ** (-b))

    l, r = QQ(0), QQ(1)
    assert h_real(R(r)) > 1
    for i in range(710 if fractional else 190):
        m = (l + r) / 2
        test = h_real(R(m))
        if test < 1:
            l = m
        elif test > 1:
            r = m
        else:
            raise ArithmeticError("insufficient precision in endpoint check")

    def variables(v):
        t = 1 + v
        S = S0 * t
        S2 = S * S
        h = S0 * (t - (-b * t.log()).exp())
        h2 = h * h
        shift = s_tip * v * (2 + v) - (2 * S2 - 1) * h2 / 4
        w2 = S2 * h2 * (S2 - 1) * (1 - h2) / 4
        modulus = (S2 - h2) / 4
        if exterior:
            shift = (s_tip * shift - (modulus - s_tip) * (modulus + s_tip)) / (
                s_tip * modulus**2
            )
            w2 = w2 / modulus**4
            modulus = 1 / modulus
        log_argument = S if log_sum else modulus
        return shift, w2, modulus, log_argument

    def power_list(z, n):
        result = [z.parent()(1)]
        for i in range(n):
            result.append(result[-1] * z)
        return result

    def residual(v, endpoint=False):
        shift, w2, modulus, log_argument = variables(v)
        u = tip + shift
        p0, p1 = R(1), u
        poly = coeff[0] + coeff[1] * u
        twice_u = 2 * u
        norm = modulus * modulus
        for k in range(2, degree + 1):
            p0, p1 = p1, twice_u * p1 - norm * p0
            poly += coeff[k] * p1
        for d, w in zip(poles, weights):
            z = d - shift
            poly += w * z / (z * z + w2)
        if fractional:
            # The boundary has w >= 0. At the arc end, intersect w^2 with [0,infinity).
            w = w2.intersection(R(0, max(0, w2.upper()))).sqrt()
            z = C(-shift, -w) / tip
            if endpoint and 0 in z.real() and 0 in z.imag():
                # No logarithm is needed at the branch point. Bound every term by modulus.
                rad = R(abs(z).upper())
                rp = power_list(rad, kmax)
                ap = power_list(rad**alpha, jmax)
                e = sum(
                    abs(c) * rp[k] * ap[j]
                    for c, (j, k) in zip(coeff[degree + 1 :], exponents)
                )
                return poly - log_argument.log() + R(-1, 1) * e
            rp = power_list(z, kmax)
            ap = power_list((alpha * z.log()).exp(), jmax)
            poly += sum(
                c * (ap[j].real() * rp[k].real() - ap[j].imag() * rp[k].imag())
                for c, (j, k) in zip(coeff[degree + 1 :], exponents)
            )
        return poly - log_argument.log()

    def majorant(v):
        shift, w2, _, log_argument = variables(v)
        if not log_argument.real() > 0:
            return None
        # The two complexifications of s and its reflection are
        # tip+shift +/- i sqrt(w2). Their k-th power mean is holomorphic.
        radius = R(abs(tip + shift).upper()) + R(abs(w2).upper()).sqrt()
        M = R(0)
        for a in reversed(coeff[: degree + 1]):
            M = M * radius + abs(a)
        M += abs(log_argument.log())
        if fractional:
            rad = R(abs(w2).upper()).sqrt()
            if not (-shift.real() > rad):
                # If both factors exclude zero on this simply connected rectangle,
                # the two branches admit analytic square roots and logarithms.
                if not abs(w2) > 0 or not abs(shift * shift + w2) > 0:
                    return None
            zmax = (abs(shift) + rad) / tip
            rp = power_list(R(zmax.upper()), kmax)
            ap = power_list(R(zmax.upper()) ** alpha, jmax)
            M += sum(
                abs(c) * rp[k] * ap[j]
                for c, (j, k) in zip(coeff[degree + 1 :], exponents)
            )
        for d, w in zip(poles, weights):
            z = d - shift
            den = z * z + w2
            if not abs(den) > 0:
                return None
            M += abs(w) * abs(z) / abs(den)
        return M

    @lru_cache(None)
    def nodes(n):
        return [((R.pi() * (2 * k + 1) / (2 * n)).cos()) for k in range(n)]

    # Use the Bernstein ellipse of parameter 2, enclosed in this rectangle.
    panels = points = 0
    bound = R(0)

    def visit(left, right):
        nonlocal panels, points, bound
        assert 0 <= left < right
        mid = (left + right) / 2
        rad = (right - left) / 2
        box = C(R(mid - 5 * rad / 4, mid + 5 * rad / 4), R(-3 * rad / 4, 3 * rad / 4))
        assert (1 + box).real() > 0
        M = majorant(box)
        if M is None:
            visit(left, mid)
            visit(mid, right)
            return
        # n is merely a trial order. The interval bound below controls acceptance.
        n = max(8, math.ceil(math.log2(float(32 * (M + 1) / tolerance))) + 1)
        tail = 8 * M * R(2) ** (-n)
        offset, scale = R(mid), R(rad)
        E = max(abs(residual(offset + scale * t)).upper() for t in nodes(n))
        # The Chebyshev interpolant has Lebesgue constant at most 3 + log(n).
        total = (3 + R(n).log()) * R(E) + tail
        if not total < tolerance:
            raise ArithmeticError(
                "residual too large: " + str((left, right, n, E, total, h0))
            )
        bound = bound.union(total)
        panels += 1
        points += n

    if fractional:
        # Cover the two end segments directly, then interpolate on the rest.
        tiny = QQ(1) / 10**100
        for interval in [R(0, tiny), R(l, r)]:
            e = abs(residual(interval, endpoint=True))
            assert e < tolerance, (interval, e, h0)
            bound = bound.union(e)
        top = l
        while top > 2 * tiny:
            visit(top / 2, top)
            top /= 2
        visit(tiny, top)

    else:
        # Dyadic grading resolves poles close to v=0.
        top = r
        while R(top) > poles[0] / 8:
            visit(top / 2, top)
            top /= 2
        visit(QQ(0), top)
    return h0, bound, panels, points


def check(path, expected_b, expected_domain):
    h0, bound, panels, points = verify_boundary_data(path, expected_b, expected_domain)
    R = h0.parent()
    print(
        "b =",
        expected_b,
        "H(0) =",
        "%.9e" % float(h0.center()),
        "sign =",
        "+" if h0 > 0 else "-",
    )
    # Round the displayed rational upper bound upward to three significant digits.
    power = 10 ** (-math.floor(math.log10(float(bound.upper()))) + 2)
    upper = QQ((R(power) * bound).upper().ceil()) / power
    print(
        "boundary residual upper bound",
        upper,
        "panels",
        panels,
        "nodes",
        points,
        flush=True,
    )
    return 1 if h0 > 0 else -1
