# Multiplicity routine: implementation audit

This records the baseline checkpoint at
`bb8de63d3bab925bfe5eb65592100690ebf30c64`. Its implementation, certificates,
and historical check counts are retained unchanged. The subsequent
[optimization audit](multiplicity-optimization-audit.md) records the improved
routine and its separate certificates.

December 2, 2026. This extraction follows the selected Bessel example
at commit `856557262245eefd5b759a510e76049579a95c8d`.

## Scope

The [written proof](multiplicity-proof-audit.md) and the manuscript's
subsection "An explicit multiplicity routine" specify a constant for every
square rational differential matrix. The implementation in
[constant.py](../multiplicity/constant.py) computes the intermediate data
and an exact certificate. It is one subroutine of the selected-value
algorithm; the canonical module and final Diophantine constant are not
implemented by this extraction.

The proof received separate internal mathematical reviews. The code
received a separate read-only review of exact input handling, local
branches, rational identities, height conventions, index conventions,
and the optional integer materializer. These are internal checks, not
external peer review or proof-assistant verification.

## Reproduction

The repository-level command

```sh
make multiplicity-check
```

passed all **14 test methods**, covering **13 differential matrices**, with
SymPy **1.14.0**. It regenerated 13 input files, 13 certificates, and a
summary under `tmp/checks/multiplicity/`. All **27 JSON files matched the
committed counterparts exactly**, without removing any fields.

The command-line compute, verify, and materialize interface was also
checked on the Bessel input. It returns the integer `26` and verifies
the certificate against the separately supplied matrix.

## Mathematical checks exercised by the tests

The tests include examples computed independently of the certificate
generator:

- A degree-five Padé vector for `diag(0,1,2)` has a remainder of order
  11, full zero-remainder dimension `rho=1`, `tau=1`, and a derivative
  minor at one equal to 1. The routine returns `c_mult=4`.
- For `A=4/z` and `p=z^2(z-1)^3`, the first nonzero evaluated jet at
  one has zero-based index 3 and equals 6. This checks positive residue
  and the derivative-index convention, without an upper bound on `tau`.
- An ordinary rank-two system with a positive zero-remainder dimension
  is checked at the ordinary point two.
- A higher-pole triangular system detects the complementary-minor
  order loss. A diagonal irregular system detects the additional
  derivative loss from its exponential slope.
- The connection
  `A=[[0,z^3],[z^-5,-3/z]]` has scalar equation
  `f''-z^-2 f=0`, indicial polynomial `X^2-X-1`, inverse-gauge pole
  order 3, and returned constant 22. It is regular singular at zero.
  Omitting the inverse-gauge pole
  correction gives a false local bound for this example.
- The irregular input `1/(6z^2)+1/(10z)` uses the joint coefficient
  denominator 30. Taking only the maximum individual denominator
  would give the wrong height input.

The fixture summary records small constants 26 for the displayed
rank-five Bessel system and 57 for the rank-seven polyexponential
systems at `T=1` and `T=64`. These are multiplicity constants for those
base matrices, not final selected-value lower-bound constants.

## Verification and resource handling

The verifier checks the input matrix, denominator normalization,
polynomial degree bounds, trace residue, local order and slope data,
and final arithmetic expression. For the cyclic branch it checks
the supplied derivative columns, ordinary fiber, scalar annihilator,
inverse gauge, differential gauge identity, Fuchs inequalities,
indicial polynomial, and inverse-gauge pole correction.

Altered constants, gauges, scalar operators, height data, local bounds,
and gauge-pole corrections are rejected. An optional input argument pins
verification to a matrix supplied separately from the certificate.

Exact rational input includes arbitrarily long decimal integers; a
5,001-digit coefficient exercises that path. The BCY fallback stores
its enormous integer as an exact arithmetic expression. Optional
materialization checks multiplication and squaring against the bit
budget before allocating oversized products. The tests exercise both
paths. Resource refusal leaves the exact expression unchanged.

The verifier relies on the proved minors argument and the published
BCY local-order theorem. Its exact checks verify that their specified
hypotheses and numerical substitutions match the certificate; they do
not re-prove those theorems computationally.

## Document checks

The integrated manuscript built to **47 pages**, with no LaTeX warnings,
unresolved references, or overfull or underfull boxes. All 47 rendered
pages were visually inspected. Relative links in the updated guides,
proof and implementation audits, dependency ledger, effectivity audit,
and Bessel audit resolved. `git diff --check` passed.
