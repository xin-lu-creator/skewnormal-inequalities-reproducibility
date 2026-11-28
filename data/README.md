# Australian Institute of Sport (AIS) input data

The AIS measurements are third-party data collected at the Australian Institute of Sport.
They are **not redistributed** in this public source repository because the original measurements' redistribution terms have not been independently confirmed. The MIT license applies only to the original software.

The manuscript uses exactly two fields, in the original row order: `pcBfat` (percentage body fat) and `sex` (`f` / `m`). There are 202 records (100 female and 102 male). The verified version during preparation was DAAG 1.25.7.

Original package: https://cran.r-project.org/package=DAAG
Dataset documentation: https://rdrr.io/cran/DAAG/man/ais.html
Published underlying study: Telford and Cunningham (1991); see the manuscript references.
The R package is GPL-3, which must **not** be misrepresented as a specific permission to relicense the originally collected measurements.

## Obtain the source data locally

Install R and install the `DAAG` package (version 1.25.7 was used for preparation), then run from this repository's root directory:

```bash
Rscript scripts/get_ais_data.R
python scripts/verify_release.py --require-ais
python -m experiments.ais_example
```

`data/ais.csv` is generated on the user's computer and is excluded from Git. The integrity checker compares a canonical numeric-data SHA-256 fingerprint against `data/EXPECTED_AIS_VALUES.sha256`. It rejects a changed row order or values. The local CSV is also required for the eleven-script full reproduction.

The original software experiment output is stored at `results/ais_example.txt` and does not expose the full set of individual measurements.
