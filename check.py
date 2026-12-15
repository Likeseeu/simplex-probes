"""Rebuild the five CSV tables in a temporary directory using only Python."""
import csv
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
SCRIPTS = ("examples.py", "verify001b.py", "verify.py", "check_table.py",
           "accuracy.py", "frontier.py", "cross.py", "audit.py", "packing.py")
TABLES = ("bounds.csv", "schedule.csv", "frontier.csv", "optimal21.csv", "packing.csv")


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as src:
        return list(csv.reader(src))


def compare_table(path):
    expected = read_csv(ROOT / path.name)
    observed = read_csv(path)
    if len(observed) != len(expected) or observed[0] != expected[0]:
        raise ValueError(f"{path.name} has an unexpected length or header")
    for line, (a, b) in enumerate(zip(expected[1:], observed[1:]), 2):
        if len(a) != len(b) or len(a) != len(expected[0]):
            raise ValueError(f"{path.name} row {line} has an unexpected length")
        for field, x, y in zip(expected[0], a, b):
            if x == y:
                continue
            if 'approx' in field and math.isclose(float(x), float(y), rel_tol=1e-12):
                continue
            raise ValueError(f"{path.name} row {line}, {field} expected {x}, got {y}")
    print(f"Matched {path.name} ({len(expected)-1} records)", flush=True)


def main():
    if not __debug__ or sys.version_info < (3, 10):
        raise SystemExit("Use Python 3.10+ without -O.")
    with tempfile.TemporaryDirectory() as name:
        work = Path(name)
        for file in SCRIPTS + ("certificates.json", "frontier.json"):
            shutil.copyfile(ROOT / file, work / file)
        for file in SCRIPTS:
            print(f"Running {file}", flush=True)
            subprocess.run([sys.executable, "-B", "-S", "-X", "utf8", file], cwd=work, check=True)
        for file in TABLES:
            compare_table(work / file)
    print("All nine standard-library checks passed.")


if __name__ == "__main__":
    main()
