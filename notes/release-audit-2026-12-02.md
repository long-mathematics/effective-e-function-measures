# Integrated release audit — 2 December 2026

## Outcome and exact scope

A release candidate has been prepared for *Effective sharp linear
independence measures for selected values of rational E-functions*, by
Christopher D. Long. It is not deposited on Hexagon. This audit found no
unresolved release-blocking mathematical or implementation defect in the
reviewed arguments. It is an internal AI-assisted review, not external
peer review, proof-assistant verification, or a statement that a human
specialist has checked every proof.

The starting repository commit was
`dd5f092717e4e9b44c4246c8830791a1b01224fb`, with tree
`a4065526b3e1bfe5f914011f22e5e21a2729cf51`. Its 130 tracked files were
restored and checked against their Git blob hashes before the release
edits. The private repository's visibility was preserved. The final
release manifest records the exact deliverable and archive-member bytes.

The release makes editorial and proof-clarification changes. It changes
neither the theorem conclusions nor any numerical constant or executable
mathematical routine. Earlier audit records remain historical records;
the resolutions below describe the prepared release.

## Fresh reviews

Three separate adversarial review passes revisited the proofs and source
interfaces instead of treating earlier favorable reports as evidence.
Their detailed records are:

| Review | Scope |
| --- | --- |
| [Structural and algebraic](release-structural-audit.md) | Input model, ordinary fibres, canonical module, Galois descent, bounded charts, exact rank strata, termination, and target-rank transfer |
| [Multiplicity](release-multiplicity-audit.md) | Full zero-remainder space, local formal orders, BCY constants, denominator/minor budgets, optimized candidates, and exact rational-matrix code |
| [Quantitative](release-quantitative-audit.md) | Arithmetic propagation, desingularization, auxiliary forms, explicit thresholds, determinant endgame, exponential proofs, and numerical code |

The release coordinator additionally read the parameter-tracking,
polyexponential, gamma-transfer, and Bessel sections. Their statements
were checked against the finite-certificate outputs, the dependency
ledger, and the stated limitations. The fresh structural and quantitative
reviewers subsequently checked the integrated clarification diffs.

### Structural and algebraic argument

The ordinary-point proof uses the characteristic-zero connection on the
saturation defect; it does not assume that arbitrary sums of saturated
modules are saturated. Exact fibres justify modularity of rank and
submodularity of remainder rank. The maximal-slope locus is closed under
sum, so its largest-rank element is unique.

Galois descent uses linear disjointness of rational E-values from the
algebraic numbers, including passage to the fraction field. Uniqueness
alone would not make an unverified numerical rank condition rational.
The algorithm uses only algebraic chart points, not arbitrary complex
parameters. Normalized graph matrices and exact rational rank strata
make the selected canonical module rational and computable.

The Bostan–Rivoal–Salvy degree convention was checked directly in version
4. It already bounds a common denominator and simultaneous cleared
numerators. The earlier supplied objection requesting an extra factor
of the rank does not apply to this version. The existing chart bound
`d*g + d^2*B_fac` is retained.

The target-rank proof retains the full obstruction rank. The qualitative
slope–fibre argument uses a fixed rational submodule and a fixed target
space; its determinant limit does not introduce a new quantitative
threshold. The improved quantitative argument uses the fixed ambient
multiplicity constant and the smaller direct rank condition. It does
not silently switch to a constant depending on the auxiliary polynomial.

### Explicit multiplicity routine

The review checked the map from an exact rational matrix to a permissible
integer constant, including every local-bound branch and the fallback.
The full zero-remainder solution space, rather than only its Nilsson
sector, supplies the dimension `rho`. The proof handles an empty selected
remainder family and does not impose an unstated upper bound on `tau`.

The original BCY paper was visually checked at the pages containing the
height definition, the all-coordinate generalized-order bound, and the
scalar-to-system correction. Substituting its rank and degree variables
gives a bound dominated by the manuscript's explicit enlarged expression.
This removes reliance on a bare assertion that a cited constant is
computable.

The optimized routine preserves signed trace and denominator orders.
Its simple-pole estimate rounds an integer order budget, rather than
rounding an arbitrary real order sum down. The inverse-gauge argument
for higher-pole regular singular presentations and the explicit diagonal
irregular shortcut were checked separately. The verifier checks exact
identities, root enclosures, compressed integers, and the selected bounds.
The constant is permissible; global optimality is not claimed.

### Quantitative construction and examples

Arithmetic bounds are propagated through rational rescaling, polynomial
linear combinations, products, derivatives, and division by an apparent
singularity polynomial with nonzero constant term. The nonzero-minor
search, interval lower bound, and analytic radius all have stated
termination arguments.

The final constant includes the least-parameter case, so there is no
unidentified exceptional finite height interval. Rational output uses
integer ceilings in the relevant exponents. The separate height/error
margins, independent step margin, and cofactor bounds agree between the
proof and numerical implementation.

The exponential proofs retain the baseline closed example
`c = 1/16019107872768` and the optimized selected-value bound

```math
|h_0+h_1(e+e^2)+h_2e^3|
\ge 2^{-(2+354596\,2^{173179})} H^{-5/2}
>2^{-2^{173198}}H^{-5/2}.
```

The optimized checker verifies affine/quadratic continuation identities
over all 240 residue classes; it does not extrapolate empirically from
sampled values of the auxiliary parameter. Its proper-rank count and
floor-period checks are recorded below.

### Parameter appendix and Bessel input

The appendix tracks rational rescaling, arithmetic bounds, ambient and
selected ranks, derivative/monomial degree, the epsilon margin, and the
output bit bound. Its effective auxiliary-degree cap follows from the
Hilbert-function argument. The rank-seven polyexponential input and
rank-five Bessel input satisfy the stated arithmetic and differential
requirements.

The gamma–zeta identities and explicit tail estimates are separated from
the uniform lower-bound requirement. Pointwise computability does not
imply that the lower bound beats the approximation tail. The manuscript
does not claim the missing uniform estimate, a new independence result
for zeta(3) and zeta(5), or a final numerical all-height Bessel constant.
The Bessel discussion identifies existing sharper special-case work;
it is an applicability benchmark for the general construction.

## Clarifications incorporated

| Location | Clarification | Effect |
| --- | --- | --- |
| Ordinary-fibre proof | An intersection of saturated submodules is saturated | Makes the exact-fibre argument's hypotheses explicit |
| General annihilator algorithm | Pairings are solution germs at the ordinary point; local uniqueness and continuation are used | Avoids an unnecessary global-holomorphicity assumption |
| Desingularization | The required combinations have coefficients in Q[z] | States precisely the operations covered by the arithmetic lemma |
| Taylor remainder estimate | Truncation is through degree N | Matches the displayed factorial-tail bound |
| Selected exponential jets | Complex rank three passes to rational rank three because the projected entries are rational | Makes the coefficient-field step explicit |
| Successive parameter growth | The logarithmic increment ratio is at most 4/(M−1), for M at least 3 | Supplies the elementary sufficient threshold used in the endgame |

All six changes were reviewed after integration. The paper now has an
author/title front matter, a focused abstract, an explicit roadmap,
subject classifications, a parameter appendix, a reproducibility section,
and an AI-assistance/verification disclosure. Appendix references were
updated. The AI systems are acknowledged as assistance, not listed as
contributors.

## Executed verification

Environment: Python 3.12.16, SymPy 1.14.0, Linux. Commands ran without
Python optimization flags:

```sh
make examples
make multiplicity-check
make optimization-check
```

| Check | Result |
| --- | --- |
| Baseline multiplicity unit tests | 14 passed; 13 systems |
| Optimized multiplicity unit tests | 13 passed; 21 systems |
| Numerical threshold/endgame unit tests | 12 passed; four conditional packets |
| Example programs | Five completed successfully |
| Optimized selected exponential certificate | 239 proper-rank pairs, 240 residue classes, 57,360 pair/residue checks |
| Stored baseline JSON objects | 27 regenerated and matched exactly |
| Stored optimized multiplicity JSON objects | 43 regenerated and matched exactly |
| Stored quantitative JSON objects | Nine regenerated and matched exactly |
| Stored example JSON objects | Five matched after removing only top-level elapsed_seconds |

In total, 39 unit tests passed and 84 regenerated JSON objects matched.
The machine-readable summary is
[verification-results.json](../release/verification-results.json).
Numerical tests support the implementations and explicit certificates;
they are not substitutes for the universal mathematical proofs.

## PDF and source-package checks

The manuscript was built through repeated pdfLaTeX passes until all
references stabilized. The final log was checked for undefined references,
warnings, missing glyphs, and overfull/underfull boxes. All pages were
rendered and assigned to visual review, including the title, long displays,
tables, appendix, disclosure, and bibliography.

The TeX-only ZIP was extracted into a separate directory and compiled
there without the repository, Python programs, prior auxiliary files,
or downloaded source papers. Its final page text was compared with the
repository PDF. Archive membership, CRCs, uncompressed size, and SHA-256
hashes were checked. Final counts and results are in
[pdf-verification.json](../release/pdf-verification.json) and
[release-manifest.json](../release/release-manifest.json).

The local runtime required a regenerated pdfLaTeX format and an installed-
font map because of its incomplete default TeX configuration. These are
environment files, not manuscript dependencies, and are not packaged.
An ordinary LaTeX installation uses the standard `make pdf` command.

## Primary-source and submission interfaces

The detailed [dependency ledger](dependencies.md) records precise theorem
numbers and versions. The principal release checks used:

- [CFR, Hexagon version 1](https://hexagonmath.org/2612.00136v1), including
  its selected-value theorem, auxiliary construction, and rank interface.
- [FRapprox, arXiv version 2](https://arxiv.org/pdf/2312.12043v2),
  Proposition 2, Theorem A, and Remark 1.
- [BRS, arXiv version 4](https://arxiv.org/pdf/1906.05529v4), the degree
  definition and Theorem 1.
- [FRalg, author's final version](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/iaeff.pdf),
  the exact relation algorithms and effective desingularization.
- [FRvalues](https://doi.org/10.5802/jep.249), Theorem 2 on linear
  disjointness.
- [BCY original paper](https://www.numdam.org/item/AFST_2004_6_13_2_241_0.pdf),
  printed pages 246, 252, and 259; and
  [Fischler 2018](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/caract.pdf),
  Section 3.1 on local formal solution transfer.
- [DLMF Bessel equations](https://dlmf.nist.gov/10.2) and
  [DLMF log-gamma expansion](https://dlmf.nist.gov/5.7.E3) for the example
  and limiting-family identities.

[Hexagon's guidance](https://hexagonmath.org/about) was checked on the
release date. The TeX upload is separate from code; contributor ORCID and
license choices remain author-supplied deposition fields. No deposition,
public repository visibility change, or license grant was made by this
preparation step.

## Remaining limitations

The complete canonical-module and analytic-certificate pipeline is not
implemented. Four numerical test packets are conditional on their
supplied bounds. The moving-family and Bessel scans cover finite ranges
only. No complexity estimate, globally optimal constants, epsilon-zero
claim, or uniform gamma–zeta transfer theorem is asserted. The new
arguments remain subject to external mathematical review.

These boundaries are stated in the manuscript, the release metadata,
and the program guides. None is concealed by the phrase “effective
algorithm” or by successful finite tests.
