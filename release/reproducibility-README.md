# Reproducibility archive: effective E-function measures

Prepared 2 December 2026 for the manuscript by Christopher D. Long,
*Effective sharp linear independence measures for selected values of
rational E-functions*.

This archive is separate from the TeX-only Hexagon submission. It contains
the manuscript, exact programs, recorded certificates, and internal audit
notes. It does not contain third-party source PDFs, credentials, Git
metadata, or a copy of a private conversation. It does not represent a
Hexagon deposit or external peer review.

## Run the exact checks

Use Python 3.11 or later without `-O` or `-OO`. The release checks used
Python 3.12.16 and SymPy 1.14.0. Install the one external Python dependency
in your preferred environment:

```sh
python3 -m pip install -r requirements-reproducibility.txt
make examples
make multiplicity-check
make optimization-check
```

These commands regenerate results under `tmp/checks/`. They run 39 unit
tests, five example programs, and the selected exponential checker's
57,360 proper-rank/residue checks. Compare the generated JSON objects with
`examples/*_results.json`, `multiplicity/certificates/`,
`multiplicity/optimized_certificates/`, and `quantitative/certificates/`.
Only the example programs' top-level `elapsed_seconds` field should be
ignored. All other fields matched in the recorded release run.

For the PDF, install a normal LaTeX distribution with the packages named
in `paper/effective-measures.tex`, then run `make pdf`. No Python program,
network connection, custom font, or external bibliography database is
needed to compile the manuscript. The included PDF is in
`output/pdf/effective-measures.pdf`.

## What is and is not implemented

The multiplicity packages take exact rational differential matrices and
return checkable permissible constants. The quantitative package takes
certified fixed-module numerical bounds and returns exact thresholds and
endgame constants. Its four stored packets are conditional on their
supplied numerical bounds. The full canonical-module selection and all
upstream analytic certificates are proved computable but are not
implemented as a complete pipeline.

The exponential examples include written all-height proofs. The Bessel
and moving-family programs certify only the finite boxes stated in their
outputs. A finite scan is never used to infer a universal lower bound.

Read the program guides in `multiplicity/README.md`,
`quantitative/README.md`, and `examples/README.md` for input formats and
the mathematical scope of each certificate. The integrated release audit
is `notes/release-audit-2026-12-02.md`; it links the three fresh reviews and
the earlier source/dependency records.

`REPRODUCIBILITY-MANIFEST.json` gives SHA-256 hashes for every other file
inside this archive. The outer release manifest also hashes the ZIP itself.
The manifest verifies file identity, not mathematical correctness.

No license selection has been made on the author's behalf. Publication
and software-licensing choices remain with the author.
