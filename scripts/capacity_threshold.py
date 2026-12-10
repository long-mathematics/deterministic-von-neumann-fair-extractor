#!/usr/bin/env python3
"""Optional floating-point exploration of the affine capacity threshold.

This is NOT a certificate and is not part of the standard-library exact CI.
Requires NumPy and SciPy. See notes/numerical-capacity.md for the derivation,
normalizations, convergence evidence, and limitations.

Example:
  OPENBLAS_NUM_THREADS=1 python scripts/capacity_threshold.py \
      --meshes 128 256 512 1024 2048 --output result.json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

try:
    import numpy as np
    import scipy
    from scipy.linalg import solve
    from scipy.optimize import brentq
    from scipy.special import betainc, betaln, gamma
except ImportError as exc:
    raise SystemExit(
        "This optional numerical script requires NumPy and SciPy. "
        "The exact capacity checker has no such dependencies."
    ) from exc


def midpoint_angles(n: int) -> np.ndarray:
    """The number n counts nodes on the entire boundary, not one half."""
    return 2 * np.pi * (np.arange(n) + 0.5) / n


def grade_parameter(t: np.ndarray, order: int) -> tuple[np.ndarray, np.ndarray]:
    """Beta-CDF change of variable, with its derivative on 0 < t < 1."""
    value = betainc(order, order, t)
    derivative = np.exp(
        (order - 1) * (np.log(t) + np.log1p(-t)) - betaln(order, order)
    )
    return value, derivative


def capacity_from_boundary(z: np.ndarray, dz: np.ndarray) -> dict[str, float]:
    """Product integration for augmented Symm's equilibrium equation.

    z and dz are boundary values and derivatives with respect to the uniform
    midpoint angle. Density is relative to dtheta/(2*pi), not arc length.
    The reported residual is a discrete linear-system residual; it is NOT a
    bound on discretization error or an interval enclosure of the capacity.
    """
    n = len(z)
    if n < 8 or n % 2:
        raise ValueError("The boundary must have an even number of nodes >= 8.")
    if not np.all(np.isfinite(z)) or not np.all(np.isfinite(dz)):
        raise ValueError("Nonfinite boundary data; use a coarser mesh.")
    if np.any(np.abs(dz) == 0) or np.unique(z).size != n:
        raise ValueError("Boundary points have coalesced in float64; use a coarser mesh.")

    theta = midpoint_angles(n)
    difference = z[:, None] - z[None, :]
    sine = 2 * np.sin((theta[:, None] - theta[None, :]) / 2)
    np.fill_diagonal(difference, 1)
    np.fill_diagonal(sine, 1)
    matrix = np.log(np.abs(difference / sine))
    np.fill_diagonal(matrix, np.log(np.abs(dz)))
    matrix /= n

    # Fourier multipliers of log|2 sin(theta/2)| for normalized integration.
    # The even-mesh Nyquist multiplier is -1/n.
    index = np.arange(n)
    frequency = np.minimum(index, n - index)
    multiplier = np.zeros(n)
    multiplier[1:] = -1 / (2 * frequency[1:])
    weights = np.fft.ifft(multiplier).real
    matrix += weights[(index[:, None] - index[None, :]) % n]

    # Solve for both equilibrium density and log(capacity). Augmentation
    # remains well posed at capacity one, where the unaugmented equation
    # would have a constant-potential null vector.
    augmented = np.empty((n + 1, n + 1))
    augmented[:n, :n] = matrix
    augmented[:n, n] = -1
    augmented[n, :n] = 1 / n
    augmented[n, n] = 0
    rhs = np.zeros(n + 1)
    rhs[n] = 1
    solution = solve(augmented, rhs, assume_a="gen", check_finite=True)
    residual = np.max(np.abs(augmented @ solution - rhs))
    log_capacity = float(solution[-1])
    return {
        "capacity": float(np.exp(log_capacity)),
        "log_capacity": log_capacity,
        "minimum_parameter_density": float(np.min(solution[:-1])),
        "discrete_residual_max": float(residual),
    }


def affine_boundary(b: float, n: int, order: int = 4) -> tuple[np.ndarray, np.ndarray]:
    """Parametrize the boundary of K_b and its derivative.

    One arc uses x=|p| <= y=|1-p| with x(x+y)^b=1. Reflection gives the
    other arc. Squaring the distance in x regularizes the negative-real
    endpoint. Beta-CDF grading concentrates nodes at the positive corner.
    """
    if not 0 < b < 1:
        raise ValueError("This exploratory parametrization expects 0 < b < 1.")
    theta = midpoint_angles(n)
    graded, grading_derivative = grade_parameter(theta / (2 * np.pi), order)
    phi = 2 * np.pi * graded
    u = np.minimum(phi, 2 * np.pi - phi) / np.pi
    lower_x = brentq(lambda x: x * (1 + 2 * x) ** b - 1, 0.1, 1, xtol=5e-15)
    upper_x = 2 ** (-b / (1 + b))
    x = lower_x + (upper_x - lower_x) * (1 - u) ** 2
    y = x ** (-1 / b) - x
    real_p = (1 + x * x - y * y) / 2
    imag_p = np.sqrt(np.maximum(x * x - real_p * real_p, 0))
    if np.any(imag_p == 0):
        raise ValueError("Arc endpoint cancellation in float64; use a coarser mesh.")
    p = real_p + 1j * imag_p
    z = 1 / (p * (1 - p))
    first_half = phi < np.pi
    z = np.where(first_half, z.conj(), z)

    dy_dx = -x ** (-1 / b - 1) / b - 1
    dreal_dx = x - y * dy_dx
    dimag_dx = (x - real_p * dreal_dx) / imag_p
    dp_dx = dreal_dx + 1j * dimag_dx
    dz_dx = -(1 - 2 * p) * dp_dx / (p * (1 - p)) ** 2
    dz_dx = np.where(first_half, dz_dx.conj(), dz_dx)
    dx_du = -2 * (upper_x - lower_x) * (1 - u)
    du_dphi = np.where(first_half, 1 / np.pi, -1 / np.pi)
    dz = dz_dx * dx_du * du_dphi * grading_derivative
    return z, dz


def square_boundary(n: int, order: int = 4) -> tuple[np.ndarray, np.ndarray]:
    """Boundary of [-1,1]^2, graded separately at all four corners."""
    if n % 4:
        raise ValueError("Square validation requires a multiple of four nodes.")
    theta = midpoint_angles(n)
    side_parameter = 4 * theta / (2 * np.pi)
    side = np.floor(side_parameter).astype(int)
    graded, derivative = grade_parameter(side_parameter - side, order)
    vertices = np.array([1 + 1j, -1 + 1j, -1 - 1j, 1 - 1j])
    edge = vertices[(side + 1) % 4] - vertices[side]
    return vertices[side] + graded * edge, edge * derivative * 4 / (2 * np.pi)


def validation(n: int, order: int) -> dict[str, dict[str, float]]:
    theta = midpoint_angles(n)
    geometries = {
        "disk_radius_2": (2 * np.exp(1j * theta), 2j * np.exp(1j * theta), 2.0),
        "ellipse_semiaxes_2_and_1": (
            2 * np.cos(theta) + 1j * np.sin(theta),
            -2 * np.sin(theta) + 1j * np.cos(theta),
            1.5,
        ),
        "square_side_2": (
            *square_boundary(n, order),
            float(gamma(0.25) ** 2 / (2 * np.pi**1.5)),
        ),
    }
    result = {}
    for name, (z, dz, exact) in geometries.items():
        estimate = capacity_from_boundary(z, dz)
        estimate["exact_capacity_evaluated_in_float64"] = exact
        estimate["absolute_error"] = abs(estimate["capacity"] - exact)
        result[name] = estimate
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--meshes", type=int, nargs="+", default=[128, 256, 512, 1024])
    parser.add_argument("--grade", type=int, default=4, help="Beta-CDF grading order")
    parser.add_argument("--bracket", type=float, nargs=2, default=[0.375, 0.380])
    parser.add_argument("--output", type=Path, help="Also write the JSON report to this path")
    args = parser.parse_args()
    if any(n < 8 or n % 4 for n in args.meshes):
        parser.error("Every mesh must be a multiple of four and at least eight.")
    if args.grade < 2:
        parser.error("The grading order must be at least two.")
    if not 0 < args.bracket[0] < args.bracket[1] < 1:
        parser.error("The root-search bracket must satisfy 0 < left < right < 1.")

    report = {
        "status": "exploratory_floating_point_not_a_certificate",
        "method": "augmented Symm equation, Fourier product integration, beta-CDF grading",
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "grading_order": args.grade,
        "mesh_size_convention": "total number of nodes on the full boundary",
        "root_search_bracket": args.bracket,
        "convergence": [],
    }
    for n in args.meshes:
        def log_capacity(b: float) -> float:
            return capacity_from_boundary(*affine_boundary(b, n, args.grade))["log_capacity"]

        root = brentq(log_capacity, *args.bracket, xtol=5e-15)
        row = {
            "nodes": n,
            "b_estimate": float(root),
            "C_estimate": float(1 + root),
            "at_estimated_root": capacity_from_boundary(*affine_boundary(root, n, args.grade)),
            "validation": validation(n, args.grade),
        }
        report["convergence"].append(row)
        print(f"N={n:5d}: b={root:.15f}, C={1 + root:.15f}", file=sys.stderr, flush=True)

    finest = max(args.meshes)
    report["endpoint_capacity_estimates"] = [
        {"b": b, "nodes": finest, **capacity_from_boundary(*affine_boundary(b, finest, args.grade))}
        for b in args.bracket
    ]
    serialized = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(serialized, encoding="utf-8")
    sys.stdout.write(serialized)


if __name__ == "__main__":
    main()
