"""Verify the finite-group area crossing by rigorous complex-ball quadrature."""

from fractions import Fraction
from sage.all import QQ, RealBallField, ComplexBallField, NaN

R = RealBallField(320)
C = ComplexBallField(320)


def verify_area(text):
    b = R(QQ(Fraction(text)))
    A = R(2) ** (1 / (1 + b))

    def h(v):
        return A * ((1 + v) - (1 + v) ** (-b))

    lo, hi = QQ(0), QQ(1)
    assert h(R(lo)) < 1 < h(R(hi))
    for i in range(240):
        mid = (lo + hi) / 2
        val = h(R(mid))
        if val < 1:
            lo = mid
        elif val > 1:
            hi = mid
        else:
            raise ArithmeticError("ambiguous bisection")

    def components(t, power):
        S = A * t
        y = A * (t - power)
        yp = A * (1 + b * power / t)
        up = (2 * S * A * (1 - 2 * y * y) - 2 * (2 * S * S - 1) * y * yp) / 4
        return -S * y * up, (S * S - 1) * (1 - y * y)

    def integrand(v, analytic):
        t = 1 + v
        if analytic and not t.real() > 0:
            return C(NaN)
        factor, rad = components(t, (-b * t.log()).exp())
        if analytic and not rad.real() > 0:
            return C(NaN)
        return factor * rad.sqrt()

    tol = QQ(1) / 10**55
    integ = C.integral(integrand, 0, lo, abs_tol=tol, rel_tol=tol, depth_limit=300)
    # Enclose the omitted end by length times a uniform magnitude bound.
    interval = R((lo + hi) / 2, (hi - lo) / 2)
    t = 1 + interval
    factor, rad = components(t, t ** (-b))
    tail = (hi - lo) * abs(factor) * R(abs(rad).upper()).sqrt()
    result = integ.real() + R(0, tail.upper()) - R.pi()
    print(text, result, flush=True)
    if result > 0:
        return 1
    if result < 0:
        return -1
    raise ArithmeticError("undetermined sign")


if __name__ == "__main__":
    assert verify_area("0.4449252795145648371458090516940147695621") == 1
    assert verify_area("0.4449252795145648371458090516940147695622") == -1
