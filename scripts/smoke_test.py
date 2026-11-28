# File: smoke_test.py
# Author: Xin Lu
# Date: 2026-11-19
# Description: Run quick symbolic, normal-CDF, and numerical coverage checks.

from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent


def main():
    for module in ("src.ivnormal", "verification.k1", "experiments.snk"):
        subprocess.run([sys.executable, "-m", module], cwd=ROOT, check=True, capture_output=True, text=True)
        print("PASS:", module)


if __name__ == "__main__":
    main()
