# Reproducibility code for skew-normal location and coverage inequalities

**Author:** Xin Lu (Iwate University)
**Source snapshot:** 2026-11-28
**Software version:** 1.0.0-submission
**Software license:** MIT (original software only)

This repository provides source code and frozen numerical outputs supporting the manuscript *Location Inequalities and the Empirical Rule for the Skew-Normal Distribution* by Xin Lu. It reproduces computer-assisted interval certificates, symbolic checks, coverage calculations, and an exploratory Australian Institute of Sport (AIS) example. It does not include the article manuscript or redistribute the third-party AIS measurements.

## Requirements

Python 3.11+ and the packages listed in `requirements.txt`. The preparation environment used Python 3.13.5. For the optional AIS example, R and the `DAAG` package are also required.

```bash
python -m pip install -r requirements.txt
python scripts/verify_release.py
python scripts/smoke_test.py
```

## Files

| Location | Purpose |
| --- | --- |
| `src/` | Normal-CDF interval enclosures and Taylor-series utilities |
| `verification/` | Certified derivative signs, strict concavity, the two-standard-deviation counterexample, and independent arithmetic and numerical checks |
| `experiments/` | Coverage calculations and the AIS diagnostic |
| `results/` | Frozen text outputs for all 11 research programs |
| `scripts/` | Reproduction, integrity checks, quick tests, and optional AIS data acquisition |
| `data/` | AIS source information and a numerical fingerprint; no raw observations |
| `docs/PAPER_TO_CODE_MAP.md` | Program-to-paper and output correspondence |
| `MANIFEST.tsv`, `SHA256SUMS.txt` | Release inventory and file integrity checks |

## Reproduce the analysis

Run the ten checks that do not require third-party AIS data:

```bash
python scripts/reproduce.py --skip-ais
```

To reproduce all eleven programs, first obtain the AIS data from the official R package:

```bash
Rscript scripts/get_ais_data.R
python scripts/verify_release.py --require-ais
python scripts/reproduce.py
```

Generated outputs are placed in `reproduced/` and compared with the frozen files in `results/`. The original frozen files are not overwritten. See `data/README.md` for the AIS source and data-use notes.

## Data and interpretation

The AIS example uses 202 observations, 20 nonnegative shape values, 40,000 Monte Carlo repetitions per shape value, and 20,000 bootstrap resamples. Negative-shape tail frequencies are obtained by reflection. The reported finite-grid frequencies do not constitute a uniformly calibrated composite-null test.

The `independent_decimal.py` implementation checks arithmetic independently but uses substantially the same analytical formulas as the main interval implementation. The Owen's T cross-check is numerical, not an interval certificate. Grid extrema for the two- and three-standard-deviation cases are not claimed as certified global extrema; the reported two-standard-deviation counterexample is separately certified.

## Citation and license

Use `CITATION.cff` when citing this software. After the GitHub Release has been archived by Zenodo, cite its version-specific DOI. No DOI has been assigned to this release at the time of preparation.

The original software is licensed under the MIT License (`LICENSE`). Third-party AIS observations are obtained locally and are not distributed under that software license.
