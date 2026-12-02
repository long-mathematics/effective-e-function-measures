# Hexagon release candidate — 2 December 2026

**Prepared and internally audited; not deposited on Hexagon.**

**Title:** Effective sharp linear independence measures for selected values
of rational E-functions.

**Author:** Christopher D. Long.

## Release files

| File | Use |
| --- | --- |
| [effective-measures.pdf](../output/pdf/effective-measures.pdf) | Final reading copy |
| [effective-measures-source.zip](effective-measures-source.zip) | TeX-only upload, with `effective-measures.tex` at its root |
| [effective-measures-reproducibility.zip](effective-measures-reproducibility.zip) | Separate code, certificates, manuscript, and audit bundle |
| [submission-metadata.json](submission-metadata.json) | Title, abstract, classification, and transparent AI-provenance text |
| [release-manifest.json](release-manifest.json) | SHA-256 hashes, archive contents, and byte counts |
| [verification-results.json](verification-results.json) | Exact checks and 84 regenerated JSON comparisons |
| [pdf-verification.json](pdf-verification.json) | Final build, isolated source-archive build, and visual-review record |
| [Integrated release audit](../notes/release-audit-2026-12-02.md) | Mathematical review scope, resolutions, and limitations |

The TeX archive is the submission artifact. The reproducibility archive is
a separate research supplement: it is not bundled into the Hexagon upload.
The source archive contains no Python, PDF, build log, or third-party paper.
All manuscript references are included in the main TeX file.

## Mathematical and computational status

Three fresh adversarial AI-assisted reviews examined the structural and
algebraic arguments, the local multiplicity routine, and the quantitative
construction and exponential examples. The release coordinator also
checked the parameter appendix and Bessel interfaces. No unresolved
release-blocking mathematical defect was found in these reviews.

Six clarifications were incorporated: intersection saturation, local
pairing germs, polynomial coefficients in desingularization, the exact
Taylor truncation convention, rational rank of the projected exponential
jets, and the successive-parameter growth inequality. The theorem and
numerical constants were unchanged. The parameter and gamma–zeta material
now forms an appendix; its missing uniform transfer estimate is explicit.

All 39 unit tests and five example programs passed. The 84 regenerated JSON
objects matched the stored records, apart from the documented elapsed-time
field. The optimized exponential certificate checks 239 proper-rank pairs
in 240 residue classes. The PDF was compiled and visually reviewed; the
TeX-only archive was also extracted and compiled independently.

The complete general algorithm is a mathematical construction, not a
finished implementation. The implemented multiplicity and numerical
endgame stages are identified precisely. Four numerical packets remain
conditional on supplied module bounds; the Bessel and moving-family
scans remain finite-height certificates. The new proofs have not received
external peer review or proof-assistant verification.

## Deposition fields for the author

[Hexagon's current guidance](https://hexagonmath.org/about), checked on
2 December 2026, requires TeX source, ORCID-linked contributors, and a
distribution-license choice. It does not accept code as part of a
submission. Its ZIP limit is 100 MiB, with at most 250 MiB for the ZIP plus
expanded files. This source archive is well below both limits.

The author should supply the contributor/ORCID account information and
choose the license at deposition. No ORCID, affiliation, contact address,
or license has been invented. Any declaration about the author's personal
understanding of the proofs must be answered by the author; an AI audit
cannot supply that self-assessment. The manuscript and metadata include
the assistance and verification disclosure.

The project repository was private when checked during preparation. This
release does not change its visibility. A public reproducibility location
can be chosen separately; all proofs and source references needed to read
the paper are contained in the manuscript. No claim that the code is
already publicly accessible is made.

## Rebuild the packages

From the repository root, run the checks and `make pdf` using an ordinary
LaTeX installation. Then:

```sh
python3 scripts/prepare_release.py --source-only
python3 scripts/prepare_release.py
```

The first command prepares the independent TeX upload. The second packages
the recorded successful verification, the final PDF, code, and audit notes,
and writes the release manifest. It uses sorted paths, fixed ZIP timestamps,
and a restricted file list; it does not rerun or replace the mathematical
audit. The final Git commit records the authoritative released file bytes.
