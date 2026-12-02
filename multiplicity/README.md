# Explicit multiplicity constants

This directory implements a specified map

$$
A\in M_q(\mathbb Q(z))\longmapsto c_{\mathrm{mult}}(A)\in\mathbb Z_{\ge2}.
$$

The [manuscript](../output/pdf/effective-measures.pdf), subsections
"An explicit multiplicity routine" and "Sharper multiplicity constants",
and the [baseline proof audit](../notes/multiplicity-proof-audit.md) and
[optimization audit](../notes/multiplicity-optimization-audit.md) prove its
uniform multiplicity and derivative-rank properties. The proof retains the
**full** zero-remainder space, including positive dimension.

This is one implemented subroutine of the E-function measure algorithm.
It does not compute the canonical module or the final all-height
Diophantine constant.

## Run and verify

Requirements are Python 3 and SymPy; the recorded checks use SymPy 1.14.0.
From the repository root:

```sh
mkdir -p tmp

python3 -m multiplicity.optimized compute \
  multiplicity/optimized_certificates/bessel_rank5.input.json \
  --output tmp/bessel-multiplicity.json

python3 -m multiplicity.optimized verify \
  tmp/bessel-multiplicity.json \
  --input multiplicity/optimized_certificates/bessel_rank5.input.json

python3 -m multiplicity.optimized materialize \
  tmp/bessel-multiplicity.json --max-bits 4096
```

The last command returns `11`. The optional `--input` argument pins
verification to a separately supplied system, rather than only to the
input embedded in the certificate.

Run the branch, symbolic-identity, and altered-certificate checks with

```sh
python3 -m multiplicity.optimization_tests \
  --write-certificates tmp/checks/optimized-multiplicity
```

This regenerates input/certificate pairs and a summary under
`tmp/checks/optimized-multiplicity/`. Committed counterparts are in
[optimized_certificates](optimized_certificates): 21 systems, with 43 JSON
files including the summary. The original commands remain available through
`multiplicity.constant`, and `make multiplicity-check` reproduces the
unchanged baseline suite.

## Exact input

The input has a single `matrix` field. Every rational-function entry is
an object with `numerator` and `denominator` coefficient arrays in
ascending powers of `z`. Coefficients are integers or literal rational
strings. For example, the scalar system `y'=(4/z)y` is

```json
{
  "matrix": [[{
    "numerator": ["4"],
    "denominator": ["0", "1"]
  }]]
}
```

The parser accepts no symbolic expressions or Python code. It cancels
rational functions exactly and rejects zero denominators and nonsquare
matrices. No function values, initial conditions, numerical tolerances,
or supplied multiplicity constants are required.

## Optimized returned data

Every optimized certificate embeds and verifies the original baseline
certificate. It records all applicable candidates and selects the smallest
materialized integer, or a proved smaller compressed fallback expression.
The selected result is never larger than the baseline.

For `v=ord_0(D)`, `c_tr=res_0(tr A)`, and `h=q(q-1)/2`, the retained-data
candidate is

```math
\max\left(2,1+dh,\,
1+\left\lfloor(q-1)R+c_{\rm tr}+(d+\kappa+1-v)h\right\rfloor\right).
```

At a genuinely singular simple pole, exact rational root enclosures for the
residue eigenvalues give a rational upper bound `V_bar` for
`sum(max(0,Re(lambda_i)))`. The spectral candidate is

$$
\max(2,1+dh+\lfloor\overline V\rfloor).
$$

Root isolation uses square-free decomposition and rational rectangles.
Positive real-part upper bounds are summed before rounding. Neither floating
eigenvalues nor a search for the exact floor of an algebraic sum is used.
The floor is justified for an **integer lower bound on the order sum** and
for the integer derivative-rank cutoff. It does not give the same rounded
bound for an arbitrary real order sum.

For higher-pole presentations of regular singular systems, the inverse
gauge is weighted by `diag(1,z^-1,...,z^(-(q-1)))` before its valuation
is taken. Exact indicial root enclosures sharpen the scalar lower bound.
Both the original and weighted local bounds are retained as candidates.

For explicitly diagonal matrices, scalar formal solutions give the needed
exterior orders directly. The number of nonzero Nilsson remainders is
bounded by the number of diagonal entries having no irregular principal
part. In particular a genuinely irregular scalar equation returns `2`.
The nondiagonal irregular fallback remains available for every rational
matrix and is represented exactly without expanding its enormous integer.

The verifier checks the embedded baseline identities, root enclosures,
Euler-scaled inverse-gauge identity, candidate arithmetic, and comparison.
It does not repeat the cyclic-vector construction.

## Retained baseline data and local routine

Let `D` be the monic least common denominator of the reduced entries
of `A` and put `P=D*A`. The certificate records

```math
d=\max(0,\deg D-1,\max\deg P_{ij}),\qquad
C=\max\left(0,\left\lceil\mathrm{res}_0\,\mathrm{tr}\,A\right\rceil\right),
```

and verified local bounds `R,kappa`: every formal solution coordinate
has generalized order at least `-R` and exponential slope at most
`kappa`. The original baseline output is

$$
\boxed{c_{\mathrm{mult}}(A)
=\max\left(2,1+qR+C+(d+\kappa+1)\binom q2\right).}
$$

The local routine has four branches:

1. **Ordinary at zero:** `R=kappa=0`.
2. **At most a simple pole:** `kappa=0`; `R` is the integer ceiling
   of the maximum absolute row sum of the residue matrix.
3. **Higher poles, regular singularity:** a deterministic cyclic vector
   supplies a scalar Fuchs test, indicial polynomial, integer Cauchy
   root bound `B`, and inverse-gauge pole bound `g`. It returns
   `R=B+q-1+g` and `kappa=0`.
4. **Irregular fallback:** the certificate uses the explicit
   Bertrand–Chirskii–Yebbou local-order bound with the monic-denominator,
   common-coefficient-denominator height convention. If
   `a=2(d_BCY+1)q`, it returns
   `R=(2H)^(a^(a^(8q)))+5(d_BCY+1)q^2`.

The column-cyclic convention in the JSON stores
`G=(u,nabla u,...,nabla^(q-1)u)` and the inverse solution gauge
`G^(-t)`. This is the transpose of the row convention in the
manuscript. The scalar differential and inverse-gauge identities are
checked explicitly.

All searches are bounded: the ordinary point is chosen from
`1,...,deg(D)+1` and the cyclic vector uses exactly `q` jet stages.
The remaining operations are rational polynomial arithmetic, exact
gcd/lcm, valuations, residues, integer ceilings, and integer powers.
There is no search over candidate constants and no formal-factor
algorithm hidden in the fallback.

## Exact compressed integers

The generic BCY bound can be too large to expand. The fields `R` and
`constant_expression` use a finite arithmetic tree with nonnegative
integer leaves and `add`, `mul`, `pow`, and `max` nodes.
This tree denotes an exact integer. It is not a decimal approximation.
For small branches, `constant_integer` also supplies its full value.

For the scalar input `A=1/z^2` the retained baseline value simplifies to

```math
c_{\mathrm{mult}}=2^{\,6^{\,6^8}}+16.
```

The optimized output for this input is `2`. The baseline verifier checks
the displayed expression without expanding its digits.
The optional materializer refuses values exceeding the specified bit
budget; refusal never changes the certificate to an approximation.
Unrestricted evaluation is finite in the mathematical sense but
is not claimed to be practical.

## Checked systems

The values below use the exact input bases in the corresponding JSON
fixtures. A rational change of basis can change the returned bound.

| System | Baseline | Optimized |
| --- | ---: | ---: |
| Zero system of size 2 | 2 | 2 |
| `diag(0,1,2)` | 4 | 4 |
| Scalar `1000000/z` | 2,000,001 | 1,000,001 |
| Scalar `-1000000/z` | 1,000,001 | 2 |
| Bessel system `(1,u,u',v,v')` | 26 | 11 |
| Polyexponential system, `T=1` and `T=64` | 57 | 22 |
| `[[0,-1/z^2],[0,0]]` | 9 | 2 |
| `[[0,-2/z^3],[0,0]]` | 12 | 3 |
| `[[0,z^3],[z^-5,-3/z]]` | 22 | 9 |
| Scalar `1/z^2` | Exact expression above | 2 |
| `diag(0,1/z^2)` | Exact expression in certificate | 2 |
| Scalar `1/(6z^2)+1/(10z)` | Exact expression in certificate | 2 |

The symbolic tests separately check a Padé example with `rho=1`,
the derivative-index boundary, a necessary complementary-minor loss,
a necessary inverse-gauge pole loss, and an irregular derivative loss.
They also check that altered constants, gauges, scalar operators,
local bounds, and height data are rejected.

Eight additional optimized fixtures cover nonintegral residues, irrational
and complex spectra, repeated roots, a nontrivial nondiagonal BCY fallback,
and a diagonal system with no Nilsson sector. Thirteen test methods include
modified-certificate rejection and the ordinary-point counterexample that
prevents using the singular spectral formula at an ordinary origin.

The verifier does not re-prove BCY's local-order theorem or the general
minors argument. Those are mathematical dependencies recorded in the
manuscript and source ledger. The tests establish finite software and
symbolic checks, while the uniform assertion comes from the written proof.
