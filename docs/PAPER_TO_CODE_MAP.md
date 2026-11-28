# Paper-to-code mapping for the submission release

Every retained research program has a specific role in the manuscript or Supplementary Material. `src/` modules are imported by several certificates and can be run independently.

| Paper or supplementary claim | Code entrypoint | Required input | Frozen output | Verification type |
| --- | --- | --- | --- | --- |
| Certified standard-normal CDF enclosure | `python -m src.ivnormal` | Mathematical constants | `results/ivnormal.txt` | Interval enclosure |
| Small-shape Taylor coefficient bounds | `python -m src.tps` | None | `results/tps.txt` | Interval series |
| Exact Taylor coefficient identities | `python -m verification.k1` | None | `results/k1.txt` | Symbolic identity |
| Positive derivative for small shape values | `python -m verification.smallalpha` | `src/tps.py` | `results/smallalpha.txt` | Certified bound |
| Positive/negative derivative on compact ranges; large-shape constants | `python -m verification.certify` | `src/ivnormal.py` | `results/certify.txt` | Interval certification |
| Strict concavity and unique positive maximizer | `python -m verification.curvature_iv` | `src/ivnormal.py`, `verification/certify.py` | `results/curvature_iv.txt` | Interval certification |
| Independent directed-decimal check | `python -m verification.independent_decimal` | Mathematical constants | `results/independent_decimal.txt` | Arithmetic cross-check |
| Strict two-standard-deviation counterexample | `python -m verification.certify_k2` | `src/ivnormal.py` | `results/certify_k2.txt` | Certified interval counterexample |
| Owen's T cross-check of analytic derivative | `python -m verification.crosscheck_derivative` | Mathematical constants | `results/crosscheck_derivative.txt` | Numerical cross-check, not proof |
| Coverage table for k=1, 2, 3 | `python -m experiments.snk` | Shape grid specified in code | `results/snk.txt` | Numerical grid |
| Exploratory AIS example and bootstrap/grid simulation | `python -m experiments.ais_example` | Local `data/ais.csv`, generated from `DAAG::ais` | `results/ais_example.txt` | Monte Carlo, descriptive |

The 11 paper-linked scientific programs and their frozen outputs are preserved byte-for-byte from the v1.6 public candidate. Release verification and reproduction wrappers have been updated; a local third-party data acquisition helper has been added. These do not change any mathematical claims.
