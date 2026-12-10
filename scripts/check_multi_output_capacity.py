#!/usr/bin/env python3
"""Exact finite algebra checks for notes/multi-output-capacity.md.

Only Python's standard library is used. The toy H(s)=1-s+s^2 is a formal
unit, not an asserted strict capacity certificate. These checks validate
truncated congruences, full polynomial antisymmetry, packet-column
identities, and finite rational vector-rounding instances. They do not
prove analytic continuation, contour estimates, reserves at infinitely
many rows, or the all-parameter extraction theorem.
"""

from fractions import Fraction
from math import comb
import json
from random import Random


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def add(a, b):
    out = [0] * max(len(a), len(b))
    for i, value in enumerate(a):
        out[i] += value
    for i, value in enumerate(b):
        out[i] += value
    return trim(out)


def multiply(a, b, order=None):
    size = len(a) + len(b) - 1
    if order is not None:
        size = min(size, order + 1)
    out = [0] * size
    for i, x in enumerate(a):
        for j, y in enumerate(b[:max(0, size - i)]):
            out[i + j] += x * y
    return trim(out)


def power(a, exponent, order=None):
    out = [1]
    for _ in range(exponent):
        out = multiply(out, a, order)
    return out


def coefficient(a, n):
    return a[n] if n < len(a) else 0


def formal_inverse(a, order):
    require(a[0] == 1, "The formal inverse expects constant coefficient one.")
    out = [1]
    for n in range(1, order + 1):
        out.append(-sum(a[j] * out[n - j] for j in range(1, min(n + 1, len(a)))))
    require(multiply(a, out, order) == [1], "Formal inverse identity failed.")
    return out


def substitute_pq(a):
    """Expand sum a_n p^n(1-p)^n directly with binomial coefficients."""
    out = [0] * (2 * len(a) - 1)
    for n, value in enumerate(a):
        for j in range(n + 1):
            out[n + j] += value * (-1) ** j * comb(n, j)
    return trim(out)


def reflect(a):
    """Expand a(1-p) independently, coefficient by coefficient."""
    return trim([
        (-1) ** j * sum(a[n] * comb(n, j) for n in range(j, len(a)))
        for j in range(len(a))
    ])


def check_formal_targets(m, order=24):
    # Independent closed-form reference coefficients: Catalan numbers and
    # half the central binomial coefficients, not digits generated below.
    p0 = [0] + [comb(2 * n - 2, n - 1) // n for n in range(1, order + 1)]
    target = [0] + [comb(2 * n, n) // 2 for n in range(1, order + 1)]
    p0_squared = multiply(p0, p0, order)
    require(
        all(p0[n] - coefficient(p0_squared, n) == int(n == 1) for n in range(order + 1)),
        "The reference inverse germ does not satisfy p0-p0^2=s.",
    )
    unit = [1] + [-2 * x for x in p0[1:]]
    require(multiply(target, unit, order) == trim(p0), "Reference Z(1-2p0)=p0 failed.")

    h = [1, -1, 1]  # Formal toy only; no capacity conclusion uses this H.
    degree = 2
    inverse = formal_inverse(h, order)
    inverse_powers = [[1]]
    for _ in range(order // degree):
        inverse_powers.append(multiply(inverse_powers[-1], inverse, order))
    lifted = [0] * (order + 1)
    digits = []
    for n in range(order + 1):
        digit = (target[n] - lifted[n]) % m
        digits.append(digit)
        basis = inverse_powers[n // degree]
        for j in range(min(len(basis), order + 1 - n)):
            lifted[n + j] += digit * basis[j]
    require(digits[:2] == [0, 1], "Wrong first two triangular digits.")
    require(all(0 <= x < m for x in digits), "Digit out of range.")
    require(all((x - y) % m == 0 for x, y in zip(lifted, target)), "Digit lift failed.")

    # D=1-m*s*(1-s)^k, with k>m. Only its formal properties are tested.
    k = m + 1
    damping = [1] + [-m * (-1) ** j * comb(k, j) for j in range(k + 1)]
    f_s = multiply(power(damping, 3), lifted)
    f = multiply([-1, 2], substitute_pq(f_s))
    g = multiply([-1, 2], substitute_pq(f_s[1:]))
    require(multiply([0, 1, -1], g) == f, "f=pq*G failed as a full polynomial identity.")
    require(add(f, reflect(f)) == [0], "Full polynomial antisymmetry failed.")
    require(g[0] == -1 and sum(g) == 1, "Wrong endpoint values of G.")
    require(
        all((coefficient(f, n) + int(n == 1)) % m == 0 for n in range(order + 1)),
        "Damped f is not congruent to -p to the tested order.",
    )
    require(
        all((coefficient(g, n) + 1) % m == 0 for n in range(order)),
        "G is not congruent to -1/(1-p) to the tested order.",
    )
    return {"modulus": m, "f_congruence_through_degree": order, "full_f_degree": len(f) - 1}


def root_lattice_coset(delta, gamma, m):
    return sum(delta) == sum(gamma) == 0 and all(
        ((Fraction(x) - Fraction(y)) / m).denominator == 1
        for x, y in zip(delta, gamma)
    )


def nearest_integer(x):
    """Exact rational rounding, with a fixed rule at half-integer ties."""
    return (x + Fraction(1, 2)).__floor__()


def vertex(m, selected):
    return [m * int(j == selected) - 1 for j in range(m)]


def probability_vector(m, step, rng):
    """Include vertices, uniform vectors, near-vertices, and rational interiors."""
    denominator = 97 * m
    selected = (step // 5) % m
    if step % 5 == 0:
        counts = [denominator * int(j == selected) for j in range(m)]
    elif step % 5 == 1:
        counts = [97] * m
    elif step % 5 == 2:
        counts = [1] * m
        counts[selected] += denominator - m
    else:
        cuts = [0] + sorted(rng.randrange(denominator + 1) for _ in range(m - 1)) + [denominator]
        counts = [y - x for x, y in zip(cuts, cuts[1:])]
    return [Fraction(x, denominator) for x in counts]


def check_vectors(m, steps=128):
    rng = Random(20261210 + m)
    bound = m * (m - 1)
    for step in range(steps):
        if step % 7 == 0:
            gamma = [Fraction((j + step) * m, 2) for j in range(m - 1)]
        else:
            gamma = [Fraction(rng.randrange(-1000, 1001), 97) for _ in range(m - 1)]
        gamma.append(-sum(gamma))
        delta = [x - m * nearest_integer(x / m) for x in gamma[:-1]]
        delta.append(-sum(delta))
        require(root_lattice_coset(delta, gamma, m), "Interior root-lattice coset failed.")
        require(max(map(abs, delta)) <= Fraction(m * (m - 1), 2), "Interior residual bound failed.")

        a = probability_vector(m, step, rng)
        u = [m * x - 1 for x in a]
        v = vertex(m, step % m)
        z = [(step + j) % 9 - 4 for j in range(m - 1)]
        z.append(-sum(z))
        c = [x + m * y for x, y in zip(vertex(m, (step + 1) % m), z)]
        gamma = [x - y for x, y in zip(u, c)]
        delta = [x - y for x, y in zip(u, v)]
        require(root_lattice_coset(delta, gamma, m), "Lower-boundary coset failed.")
        require(max(map(abs, delta)) <= m, "Lower-boundary residual bound failed.")
        require([x - y for x, y in zip(u, delta)] == v, "Lower packet is not the chosen vertex.")

    for approximate in (False, True):
        previous = [Fraction(0)] * m
        previous_gamma = [Fraction(0)] * m
        for step in range(steps):
            a = probability_vector(m, step, rng)
            u = [m * x - 1 for x in a]
            x = [old / m - value for old, value in zip(previous, a)]
            if approximate:
                grid = 16 * m
                approximations = [Fraction(nearest_integer(value * grid), grid) for value in x]
                selected = min(range(m), key=lambda j: approximations[j])
                require(x[selected] <= min(x) + Fraction(1, 4 * m), "Approximate minimum is too inaccurate.")
            else:
                selected = min(range(m), key=lambda j: x[j])
            delta = [m * (value + int(j == selected)) for j, value in enumerate(x)]

            # Track an independent integer preimage so that the whole
            # recurrence tests the coset condition, not just discrepancy.
            z = [(step + 2 * j) % 11 - 5 for j in range(m - 1)]
            z.append(-sum(z))
            c = [v + m * t for v, t in zip(vertex(m, step % m), z)]
            gamma = [v - real + old for v, real, old in zip(c, u, previous_gamma)]
            require(root_lattice_coset(delta, gamma, m), "Upper-boundary root-lattice coset failed.")
            require(sum(delta) == 0, "Upper discrepancy lost its zero sum.")
            require(all(-m * (m - 1) < value < m for value in delta), "Upper greedy invariant failed.")
            require(max(map(abs, delta)) <= bound, "Upper residual bound failed.")
            packet = [real + new - old for real, new, old in zip(u, delta, previous)]
            require(packet == vertex(m, selected), "Upper packet is not the chosen vertex.")
            previous, previous_gamma = delta, gamma

    return {"outputs": m, "interior_cases": steps, "lower_boundary_cases": steps,
            "upper_exact_steps": steps, "upper_approximate_steps": steps}


def column(n, r, degree):
    return [0] * (n + r) + [(-1) ** j * comb(degree - r, j) for j in range(degree - r + 1)]


def check_kernel_columns():
    checked = 0
    increments = set()
    for n in range(24):
        degree = 4 + (19 * n) // 50
        next_degree = 4 + (19 * (n + 1)) // 50
        increment = 1 + next_degree - degree
        increments.add(increment)
        for r in range(1, degree + 1):
            children = [0]
            for t in range(increment + 1):
                child = column(n + 1, r - 1 + t, next_degree)
                children = add(children, [comb(increment, t) * value for value in child])
            require(trim(column(n, r, degree)) == children, "Packet kernel polynomial identity failed.")
            checked += 1
    require(increments == {1, 2}, "Both row-degree increments must be exercised.")
    return checked


def main():
    report = {
        "status": "passed_exact_finite_checks",
        "scope": "formal congruences, polynomial identities, finite rational rounding; not an analytic theorem proof",
        "toy_formal_H_coefficients": [1, -1, 1],
        "formal_targets": [check_formal_targets(m) for m in range(2, 13)],
        "vector_rounding": [check_vectors(m) for m in range(2, 13)],
        "packet_kernel_identities": check_kernel_columns(),
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
