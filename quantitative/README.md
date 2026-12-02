# Exact numerical thresholds and final constants

This package implements the **numerical stage after a fixed module and all
its bounds have been certified**. It computes the parameter threshold and
the determinant-endgame constant. It does not construct the canonical
module, prove E-function membership, or supply the upstream bounds.

The mathematical proof is in the manuscript's effectivity section and the
[threshold optimization audit](../notes/constant-threshold-optimization.md).
All four stored examples are explicitly conditional numerical packets.

## Compute and verify

Only Python's standard library is required. From the repository root:

```sh
python3 -m quantitative.threshold compute \
  quantitative/certificates/conditional_n2_delta_1_24.input.json \
  --output tmp/conditional-threshold.json

python3 -m quantitative.threshold verify \
  tmp/conditional-threshold.json \
  --input quantitative/certificates/conditional_n2_delta_1_24.input.json

python3 -m quantitative.tests \
  --write-certificates tmp/checks/quantitative
```

The first example selects `Q=55` and returns a 3,065-bit threshold.
Its previous sufficient threshold had 20,881 bits. This is a comparison of
the numerical formulas for the same supplied packet, not a computed
constant for a particular tuple of E-values.

## Input

The JSON object contains a `parameters` object and an optional finite
`Q_candidates` list. Parameters are exact integers or literal rational
strings, never floats or executable expressions.

| Parameter | Meaning |
| --- | --- |
| `n` | Selected tuple has `n+1` coordinates |
| `r,e` | Fixed module rank and remainder rank |
| `c1,c2` | Certified multiplicity constant and order loss |
| `C0,C1,A1,A2` | Certified coefficient and error bounds in the forms lemma |
| `d_B,d_beta` | Denominators for the connection and coefficient projection |
| `r0` | Certified analytic disk radius, strictly between zero and one |
| `epsilon` | Positive rational exponent margin |
| `delta` | Optional normalization tolerance; a rational interior default is supplied |
| `eta` | Optional independent successive-parameter margin |
| `s` | Optional ambient rank, used only for the baseline comparison |

These data must satisfy the mathematical fixed-module interface. Passing
the numerical validation does not certify that interface for an arbitrary
claimed module. In particular, the slope must be large enough to admit
the required normalization and endgame margins.

## What is checked

For each proposed `Q`, the routine forms the separate positive margins
`sigma_H,sigma_E` and exact rational factors `G_H,G_E`. It finds the
least integers satisfying

$$
M^{\sigma_H}\ge G_H,\qquad M^{\sigma_E}\ge G_E.
$$

If `sigma=u/v` and `G=a/b` are reduced positive rationals, the test is
exactly `M^u b^v >= a^v`. Integer roots compute the cutoffs; the verifier
checks each asserted boundary and its predecessor without repeating the
search. It also checks the linear rank cutoff, the Siegel condition, and
the order and derivative-index bounds.

The guaranteed candidate `ceil(2(e+1)/delta)` is included automatically.
Among admissible supplied candidates and this canonical one, the routine
chooses the smallest `M_star`. It does not claim a global optimum over
all `Q,delta,eta`.

Writing `a=1-(n+1)delta`, `b=n(1+delta)` and
`gamma=(1+eta)b/a`, the returned rational is

```math
c=\min\left\{
\frac{1}{2J_nM_*^{\lceil M_*b\rceil}},
\frac{1}{2J_n(2nJ_n)^{\lceil\gamma\rceil}}
\right\},
```

where `J_n` is the proved integer cofactor bound. The denominator is an
exact `int/mul/pow/max` expression tree; it is not a decimal approximation.
The ceiling applies to the whole product `M_star*b`.

## Stored checks and practical limits

The suite has 12 test methods and four input/certificate pairs, with a
summary in [certificates](certificates). It covers rational-power and step
boundaries, the two endgame branches, sharper cofactor bounds, rejected
alterations, inadmissible margins, and direct comparison with the original
factorial estimates for the small packet at `M=83,...,105`.

Every search has a termination argument, but exact powers can be too large
to calculate practically for extreme inputs. Neither the routine nor the
certificate asserts a complexity bound. The missing upstream computation
remains separate from this implemented numerical stage.
