"""Verify both capacity thresholds, the area crossing, and arithmetic exclusions."""

from pathlib import Path
import runpy

from capacity import check

if not __debug__:
    raise RuntimeError("Run the verifier with Python assertions enabled.")

root = Path(__file__).resolve().parent
tests = [
    ("slope-lower", "0.3775246297516415785858472570018700196221", "Omega", 1),
    ("slope-upper", "0.3775246297516415785858472570018700196222", "Omega", -1),
    ("groups-lower", "0.44852830062458345088972473983209719", "K", -1),
    ("groups-upper", "0.44852830062458345088972473983209720", "K", 1),
]
for name, b, domain, sign in tests:
    assert check(root / "witnesses" / (name + ".json"), b, domain) == sign
runpy.run_path(str(root / "area.py"), run_name="__main__")
runpy.run_path(str(root / "algebraic.py"), run_name="__main__")
print("All checks passed.")
