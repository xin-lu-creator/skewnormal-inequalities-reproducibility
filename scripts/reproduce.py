# File: reproduce.py
# Author: Xin Lu
# Date: 2026-11-28
# Description: Rerun release programs and compare stdout with immutable frozen outputs.

from pathlib import Path
import argparse
import difflib
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent
RUNS = (
    ("src.ivnormal", "ivnormal.txt"),
    ("verification.k1", "k1.txt"),
    ("src.tps", "tps.txt"),
    ("verification.smallalpha", "smallalpha.txt"),
    ("verification.certify", "certify.txt"),
    ("verification.curvature_iv", "curvature_iv.txt"),
    ("verification.certify_k2", "certify_k2.txt"),
    ("verification.crosscheck_derivative", "crosscheck_derivative.txt"),
    ("verification.independent_decimal", "independent_decimal.txt"),
    ("experiments.snk", "snk.txt"),
    ("experiments.ais_example", "ais_example.txt"),
)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-ais", action="store_true", help="run ten public-input-only checks")
    args = parser.parse_args()
    if not args.skip_ais and not (ROOT / "data" / "ais.csv").exists():
        raise SystemExit("AIS data missing. Run Rscript scripts/get_ais_data.R or pass --skip-ais")
    out = ROOT / "reproduced"
    out.mkdir(exist_ok=True)
    checks = RUNS[:-1] if args.skip_ais else RUNS
    for module, filename in checks:
        result = subprocess.run(
            [sys.executable, "-m", module], cwd=ROOT,
            check=True, capture_output=True, text=True, encoding="utf-8")
        (out / filename).write_text(result.stdout, encoding="utf-8")
        expected = (ROOT / "results" / filename).read_text(encoding="utf-8")
        if result.stdout != expected:
            print("DIFF: " + module, flush=True)
            print("".join(difflib.unified_diff(
                expected.splitlines(True), result.stdout.splitlines(True),
                fromfile="frozen", tofile="reproduced"))[:2000])
            raise SystemExit("Reproduction differs for " + module)
        print("PASS: " + module, flush=True)
    print(f"VERIFIED: all {len(checks)} selected program outputs match")


if __name__ == "__main__":
    main()
