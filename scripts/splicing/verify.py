"""Run the critical splicing certificates with Python 3 and GNU C++17."""

from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from subprocess import PIPE, run
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
CHECKS = (
    "positive.cpp", "projected.cpp", "w13.cpp", "check_late_tail.py",
    "check_residue.py", "check_digits.py", "w04.py", "check_gaussian.py",
    "startup4.py", "finite_balance.py", "startup32.py",
)


def check(filename):
    """Compile each C++ check in isolation and collect output in a fixed order."""
    with TemporaryDirectory() as tmp:
        if filename.endswith(".py"):
            command = [sys.executable, "-B", filename]
        else:
            exe = Path(tmp) / "check"
            run(
                ["g++", "-std=c++17", "-O3", "-ftrapv", "-fsanitize=undefined",
                 "-fno-sanitize-recover=all", filename, "-o", str(exe)],
                cwd=HERE, check=True,
            )
            command = [str(exe)]
        return run(command, cwd=HERE, check=True, stdout=PIPE, text=True).stdout


def exp_neg_upper(x):
    """Truncate the positive Taylor series of exp(x) before inversion."""
    assert x >= 0
    return 1 / sum(x**i / factorial(i) for i in range(51))


def exp_upper(x):
    """Bound the remaining positive Taylor terms by a geometric series."""
    assert 0 <= x < 1
    first_omitted = x**21 / factorial(21)
    return sum(x**i / factorial(i) for i in range(21)) + first_omitted / (1 - x / 22)


def constants():
    rho = F(".99999")
    assert 8 * exp_neg_upper(rho**2 / (2 * F(".035") * F("1.5")**2)) < F(".015")
    assert 2 * F(".0204") * F("24.46") < F(".999")**2
    assert (F(".0201") + F(".00025") + F("2e-12")) * F("1.000001") < F(".0204")
    assert F("1.65") * (1 - F(".4") * (F(".83")**2 + F(".125"))) > 1

    # The prescribed digits multiply the initial potential by at most 3/2.
    # Check both sides of the split at x = 0.9 in the proof.
    a = F("1.403")
    assert exp_upper((a**2 - 1) * F(".9")**2 / 2) < F("1.5")
    assert exp_upper(a**2 / 2) * (1 + exp_neg_upper(F("1.8") * a)) / 2 < F("1.5")
    affine = sum(map(F, (".015", ".290", ".010", ".002")))
    uniform = sum(map(F, (".004", ".150", ".010", ".010", ".002")))
    assert F("1.5") * max(affine, uniform) < F(".7")


def main():
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    for name in ("capacity_threshold_pass.py", "check_capacity_bracket.py"):
        if not (HERE.parent / name).is_file():
            raise SystemExit(f"Missing repository dependency: {HERE.parent / name}")
    constants()
    with ThreadPoolExecutor(max_workers=4) as pool:
        for name, output in zip(CHECKS, pool.map(check, CHECKS)):
            print(name, flush=True)
            print(output, flush=True)
    print("All splice certificates passed.")


if __name__ == "__main__":
    main()
