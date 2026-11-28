# File: verify_release.py
# Author: Xin Lu
# Date: 2026-11-28
# Description: Check source and frozen results plus optional locally obtained AIS observations.

from pathlib import Path
import argparse
import csv
import decimal
import hashlib

ROOT = Path(__file__).resolve().parent.parent


def ais_fingerprint(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 202 or not rows or set(rows[0]) != {"pcBfat", "sex"}:
        raise ValueError("Expected 202 AIS records and only pcBfat,sex columns")
    values = []
    for row in rows:
        sex = row["sex"].strip()
        v = decimal.Decimal(row["pcBfat"].strip())
        if not v.is_finite() or v < 0 or sex not in {"f", "m"}:
            raise ValueError("Invalid AIS observation")
        values.append(f'{format(v.normalize(), "f")},{sex}')
    if sum(row["sex"].strip() == "f" for row in rows) != 100:
        raise ValueError("AIS sex counts do not match the published source")
    return hashlib.sha256(("\n".join(values) + "\n").encode()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--require-ais", action="store_true", help="require the locally downloaded AIS dataset")
    args = parser.parse_args()
    manifest = ROOT / "SHA256SUMS.txt"
    records = [line.split("  ", 1) for line in manifest.read_text().splitlines() if line]
    if not records or any(len(item) != 2 for item in records):
        raise ValueError("Malformed SHA256SUMS.txt")
    for expected, relative in records:
        path = ROOT / relative
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Release checksum failed: {relative}")
    data_path = ROOT / "data" / "ais.csv"
    if data_path.exists():
        expected = (ROOT / "data" / "EXPECTED_AIS_VALUES.sha256").read_text().strip()
        if ais_fingerprint(data_path) != expected:
            raise ValueError("AIS numeric content differs from frozen manuscript input")
        print("AIS local data verified: 202 observations")
    elif args.require_ais:
        raise FileNotFoundError("AIS data not found; see data/README.md and run Rscript scripts/get_ais_data.R")
    else:
        print("AIS source data intentionally excluded from public archive; local acquisition optional")
    print(f"VERIFIED: {len(records)} public file checksums")


if __name__ == "__main__":
    main()
