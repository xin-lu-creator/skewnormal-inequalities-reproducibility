# Source and archival provenance

Software version: `1.0.0-submission`  
Corresponding manuscript: `v1.6`  
Local preparation date: `2026-11-28`

`COMMIT` is not included in this pre-publication Git source archive. The 40-character commit hash must be recorded from the actual online release tag, not invented, and must not be written into the same commit that it describes.

Prior to release, verify the clean working tree, commit hash, tag, installed dependencies, frozen outputs, and file-level SHA-256. Use Zenodo's GitHub integration and enable the repository **before publishing the GitHub Release**. After publication, record version DOI and concept DOI externally. Do not move the frozen tag when updating README or CITATION.cff on the main branch with a real DOI.

The chosen release mode is **GitHub auto-generated Source code archive** plus the file-level manifest in the repository. Do not attach an additional duplicate ZIP to GitHub Release.

Raw AIS observations are not included. The generated `data/ais.csv` stays local, untracked, and is verified via its canonical numeric fingerprint.
