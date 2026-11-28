# Reproducibility code for skew-normal location and coverage inequalities

**Author:** Xin Lu, Iwate University  
**Paper:** *Location Inequalities and the Empirical Rule for the Skew-Normal Distribution*  
**Corresponding manuscript:** v1.6 (2026-11-28)  
**Public software release:** `v1.0.0-submission`  
**License:** MIT for original software only

This minimal repository reproduces or checks the computer-assisted interval certificates, symbolic identities, numerical coverage table, and exploratory AIS example reported in the manuscript and its Supplementary Material. It contains no manuscript PDF, internal review files, historical experiments, or pre-assigned DOI.

## Setup

Use Python 3.11 or newer. The tested environment was Python 3.13.5 with versions pinned in `requirements.txt`. From the repository root:

```bash
python -m pip install -r requirements.txt
python scripts/verify_release.py
python scripts/smoke_test.py
```

## Paper-to-code correspondence

The complete one-to-one map of all **11 research programs** to the paper and frozen outputs is in [`docs/PAPER_TO_CODE_MAP.md`](docs/PAPER_TO_CODE_MAP.md). The repository also contains `scripts/get_ais_data.R`, which obtains third-party source data locally; it is not a separate research experiment.

## Full reproducibility

For all **ten self-contained mathematical and numerical checks**, without the third-party AIS data:

```bash
python scripts/reproduce.py --skip-ais
```

For **all eleven** research programs, first acquire the AIS data using its official R package, then run:

```bash
Rscript scripts/get_ais_data.R
python scripts/verify_release.py --require-ais
python scripts/reproduce.py
```

The source data remain local and are not committed or included in the GitHub/Zenodo archive. See [`data/README.md`](data/README.md) for source, rights, and input fingerprint.

All generated stdout is placed in the untracked `reproduced/` directory and compared with the 11 frozen outputs in `results/`. Running the checker does **not** overwrite `results/`.

## Scope of computational certification

The certificates support the derivative signs, local strict concavity, and the certified two-standard-deviation counterexample. `verification/independent_decimal.py` uses a second implementation of directed arithmetic but largely the **same analytic formulas** as the interval package, so this is arithmetic cross-validation rather than proof of mathematical independence. `verification/crosscheck_derivative.py` supplies an independent numerical evaluation via Owen's T representation; it is not an interval proof. The `k=2,3` extrema reported from a discrete grid are numerical observations, not certified global extrema.

The AIS simulation uses 20,000 bootstrap resamples and 40,000 Monte Carlo repetitions at each of 20 nonnegative shape values. Negative-shape tail frequencies are obtained by reflection. These finite-grid frequencies are **not** a uniformly calibrated composite-null hypothesis test.

## Verification and publication

- `SHA256SUMS.txt` checks all included release files except itself.
- `MANIFEST.tsv` records sizes, hashes, categories and paper mappings.
- `VERSION` identifies this precise software version.
- The frozen Git commit and Zenodo DOI are recorded **after** online publication. Never enter another project's DOI or rewrite the initial release tag.
- This release uses GitHub's automatically generated source archives with Zenodo's GitHub integration. Do not attach a duplicate code ZIP to the Release.

## Citation

Use `CITATION.cff` and cite the **version-specific Zenodo DOI** once the first release has been archived. A DOI has not yet been assigned.
