"""Run the 17 finite checks for the effective existence bound (Chapter 85).

Use Python 3.10+ without -O. Each program runs separately so sibling helper
modules, global precision settings and local names cannot leak across checks.
These calculations do not establish the underlying analytic lemmas.
"""
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
CHECKS = (
    "checks/verify81.py",
    "checks/verify82.py",
    "checks/verify83.py",
    "checks/verify84.py",
    "checks/verify85.py",
    "tensor/verify_line81.py",
    "analytic/fixed1004_check.py",
    "referee/sparse22.py",
    "structural/check176.py",
    "structural/check171.py",
    "referee/review82.py",
    "referee/review8485.py",
    "analytic/marks100_check.py",
    "analytic/sieve100_check.py",
    "analytic/budget120_check.py",
    "analytic/scaling82_check.py",
    "tensor/verify_apply82.py",
)


def main():
    if sys.version_info < (3, 10):
        raise SystemExit("Python 3.10 or newer is required")
    if not __debug__:
        raise SystemExit("Assertions must be enabled. Remove -O and PYTHONOPTIMIZE.")
    for i, rel in enumerate(CHECKS, 1):
        print(f"[{i:02}/{len(CHECKS)}] {rel}", flush=True)
        result = subprocess.run(
            [sys.executable, "-B", "-X", "utf8", str(HERE / rel)],
            cwd=HERE, check=False,
        )
        if result.returncode:
            raise SystemExit(f"FAILED {rel} (exit {result.returncode})")
    print(f"PASS: {len(CHECKS)} finite checks. Analytic inputs require separate review.")


if __name__ == "__main__":
    main()
