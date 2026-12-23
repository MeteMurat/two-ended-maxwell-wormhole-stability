"""Recompute the three synthetic tables in an isolated temporary directory."""
from pathlib import Path
import csv
import hashlib
import math
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
SIZES = {"radial_predictions.csv": 4, "two_receivers.csv": 2, "timing_curves.csv": 1124}


def verify_files():
    for line in (ROOT / "SHA256SUMS.txt").read_text(encoding="ascii").splitlines():
        checksum, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != checksum:
            raise ValueError("Release file changed: " + name)


def rows(path):
    with path.open("r", newline="", encoding="ascii") as stream:
        return list(csv.reader(stream))


def compare(reference, regenerated, count):
    a, b = rows(reference), rows(regenerated)
    if len(a) != count + 1 or len(b) != len(a) or a[0] != b[0]:
        raise ValueError(f"Unexpected row count or header in {reference.name}")
    for i, (left, right) in enumerate(zip(a[1:], b[1:]), start=2):
        if len(left) != len(a[0]) or len(right) != len(left):
            raise ValueError(f"{reference.name}, row {i}: wrong number of columns")
        for j, (x, y) in enumerate(zip(left, right)):
            if a[0][j] in {"panel", "profile", "power"}:
                ok = x == y
            else:
                ok = math.isfinite(float(y)) and math.isclose(
                    float(x), float(y), rel_tol=1e-11, abs_tol=1e-12)
            if not ok:
                raise ValueError(f"{reference.name}, row {i}, {a[0][j]}: {x} vs {y}")
    print(f"{reference.name}: {count} rows match")


def main():
    verify_files()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        for script in ("predictions.py", "two_receivers.py"):
            shutil.copyfile(ROOT / script, path / script)
        env = dict(os.environ, MPLBACKEND="Agg", MPLCONFIGDIR=str(path / "mpl"))
        env.pop("PYTHONOPTIMIZE", None)
        for script in ("predictions.py", "two_receivers.py"):
            subprocess.run([sys.executable, "-B", script, "--figure"],
                           cwd=path, env=env, check=True)
        for name, size in SIZES.items():
            compare(ROOT / name, path / name, size)
        for name in ("Response.pdf", "Timing.pdf"):
            if not (path / name).read_bytes().startswith(b"%PDF-"):
                raise ValueError("Invalid plot: " + name)
    print("All tabulated values matched. Both PDF figures were generated.")


if __name__ == "__main__":
    main()
