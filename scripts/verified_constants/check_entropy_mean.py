"""Enclose J at the two endpoints of the critical-slope interval."""
from fractions import Fraction
from pathlib import Path

from sage.all import QQ

from capacity import verify_boundary_data
from entropy_pslq import BOUNDS


def main():
    if not __debug__:
        raise RuntimeError("Run the verifier with Python assertions enabled.")
    lo, hi = [QQ(Fraction(value)) for value in BOUNDS["J"]]
    witnesses = Path(__file__).resolve().parent / "witnesses"
    for name, b in zip(("mean-lower", "mean-upper"), BOUNDS["b"]):
        h0, error, panels, nodes = verify_boundary_data(
            witnesses / (name + ".json"), b, "Omega",
            log_sum=True, tolerance=QQ(1) / 10**41,
        )
        enclosure = h0 + h0.parent()(-1, 1) * error
        assert lo < enclosure and enclosure < hi
        print(b, enclosure, panels, nodes, flush=True)
    print("The two endpoint means lie in the stated interval.")


if __name__ == "__main__":
    main()
