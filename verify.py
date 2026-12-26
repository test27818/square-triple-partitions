"""Run the finite regression checks. Add --certificates DIR for the v1.0.0 release assets."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = (
    "absorb/verify_absorb.py",
    "absorb/verify_roots.py",
    "analytic/verify.py",
    "analytic/verify_minor.py",
    "analytic/verify_large_center.py",
    "bulk/operator_checks.py",
    "bulk/path_checks.py",
    "referee/check_final.py",
    "referee/check_repair.py",
    "referee/check_rows.py",
    "referee/check_external.py",
    "tensor/verify_coverage7.py",
    "tensor/verify_moment.py",
    "tensor/verify_parity.py",
    "tensor/verify_r1local.py",
    "structural/audit.py",
    "tensor/verify_factor_array.py",
    "referee/check.py",
    "bulk/excess_bound.py",
    "referee/stress.py",
)


def verify_assets(folder):
    for line in (ROOT / "finite" / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        expected, name = line.split()
        path = folder / name
        if not path.is_file():
            raise SystemExit(f"Missing {path}. See finite/README.md for the release assets.")
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
        if digest.hexdigest() != expected:
            raise SystemExit(f"SHA-256 mismatch for {name}")
        print(f"SHA-256 OK  {name}", flush=True)


def run(script, *args):
    print(f"\n>>> {script}", flush=True)
    subprocess.run([sys.executable, "-IB", str(ROOT / script), *map(str, args)],
                   cwd=ROOT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificates", type=Path, metavar="DIR",
                        help="folder containing the three release files, still compressed")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Do not use -O for these checks.")
    for path in CHECKS:
        run(path)
    print(f"\n{len(CHECKS)} finite regression scripts passed.", flush=True)
    if args.certificates is not None:
        folder = args.certificates.resolve()
        verify_assets(folder)
        run("finite/verify_ranges.py", folder / "part_2_20000.gz",
            folder / "part_20001_50000.gz")
        run("tensor/verify_balanced.py", folder / "balanced-140-1000.txt.gz")
        print("All certificate checks passed.")


if __name__ == "__main__":
    main()
