# An effective form of the Chudnovsky–Fischler–Rivoal theorem on values of E-functions

The manuscript gives algorithms for computing the constants in all seven numbered
results of Chudnovsky, Fischler and Rivoal, given certified strict E-function
data. These include linear independence measures for selected rational
E-values and irrationality measures for real values at algebraic arguments,
even when the function has coefficients in a number field.
[Original paper](https://hexagonmath.org/2612.00136v1)

Hexagon received **2612.00250v2** on December 2, 2026 at 22:35 UTC.
The 58-page revision makes Proposition 3 and Corollaries 4–5 effective in §7
and strengthens the all-height exponential bound in §8.3. The manuscript and
mathematical audit are entirely AI-generated. The contributor reports no
human understanding of the mathematics.
[Submission receipt](https://github.com/long-mathematics/effective-e-function-measures/blob/d40ec9305185a9af2a1bc2557f9922c4f42b91d0/hexagon-deposit-v2/receipt.json) · [Versioned Hexagon record, available after publication](https://hexagonmath.org/abs/2612.00250v2)

The v2 deposit includes a termination proof, a rational-matrix multiplicity
routine, numerical thresholds from certified fixed-module bounds, and worked
examples. The working tree adds a general implementation and an Apéry example.

## Normalized polyexponentials · December 7, 2026

The [new proof and calculations](notes/normalized-polyexponentials.md)
show that $e^\alpha,Z_1(\alpha),\ldots,Z_M(\alpha)$ are algebraically
independent for every nonzero algebraic $\alpha$ and every $M\ge1$.
In particular $1,Z_3(-T),Z_5(-T)$ are linearly independent for **every
positive integer** $T$. The proof uses the full polyexponential system
before specialization. A separate [18-function system](examples/normalized_packet.json)
suffices for the selected pair.

An [independent exact check](examples/check_zeta_transfer.py) identifies
$(5,-24,23)$ up to sign as the unique minimizer of
$|h_0+h_1\zeta(3)+h_2\zeta(5)|$ through height 100.
Transferring the E-value measure to zeta values at arbitrary heights
still requires a uniform lower bound as $T$ grows.
This research addendum awaits independent review and leaves
the v2 submission unchanged.

The [gamma and ratio applications](notes/gamma-and-ratio-applications.md)
cover selected derivatives of the lower incomplete gamma function,
polynomial approximation of two Euler–Gompertz combinations, and an
irrationality exponent at most 3 for each of the raw and normalized
ratios at fixed nonzero rational arguments.

## General implementation and cubic Apéry example

The [general command](general/README.md) accepts certified scalar equations
and computes bounds for linear forms, polynomials, real irrational roots,
and evaluations in a number field. Its canonical mode computes the module
and analytic inputs to the threshold calculation. The default uses a new
[a priori majorant](general/majorant.md) to return an explicit all-height
constant even when the direct calculation is too large. This extension
awaits independent mathematical review.

The [worked Apéry calculation](examples/apery_cubic.md) gives the rational
system, cubic characteristic polynomial, and an all-denominator bound at
the real cube root of two. A separate exact continued-fraction computation
gives a much larger constant through denominator $10^{100}$. Run
`make general-check` to reproduce the checks.

## Exact v2 submission

The links below pin the files to commit `d40ec9305185`. Hexagon received the
TeX archive. The audited PDF was compiled from those same sources. The
verification archive includes the code, recorded results, and a SHA-256 manifest.

| File | Purpose |
| --- | --- |
| [Audited v2 PDF](https://github.com/long-mathematics/effective-e-function-measures/blob/d40ec9305185a9af2a1bc2557f9922c4f42b91d0/hexagon-deposit-v2/effective-measures.pdf) | Read the 58-page manuscript |
| [Submitted TeX archive](https://github.com/long-mathematics/effective-e-function-measures/blob/d40ec9305185a9af2a1bc2557f9922c4f42b91d0/hexagon-deposit-v2/effective-measures-source.zip) · [Browse the 15 TeX files](https://github.com/long-mathematics/effective-e-function-measures/tree/d40ec9305185a9af2a1bc2557f9922c4f42b91d0/paper) | Exact source uploaded to Hexagon |
| [Verification archive](https://github.com/long-mathematics/effective-e-function-measures/blob/d40ec9305185a9af2a1bc2557f9922c4f42b91d0/hexagon-deposit-v2/verification-files.zip) | Reproduce the example and regression checks |
| [Examples](https://github.com/long-mathematics/effective-e-function-measures/tree/d40ec9305185a9af2a1bc2557f9922c4f42b91d0/examples) · [Multiplicity code](https://github.com/long-mathematics/effective-e-function-measures/tree/d40ec9305185a9af2a1bc2557f9922c4f42b91d0/multiplicity) · [Threshold code](https://github.com/long-mathematics/effective-e-function-measures/tree/d40ec9305185a9af2a1bc2557f9922c4f42b91d0/quantitative) | Browse the code used in the audit |
| [V2 proof and citation audit](https://github.com/long-mathematics/effective-e-function-measures/blob/d40ec9305185a9af2a1bc2557f9922c4f42b91d0/hexagon-deposit-v2/audit.md) | Review the proof checks, references, and reproduction results |
| [Submission metadata](https://github.com/long-mathematics/effective-e-function-measures/blob/d40ec9305185a9af2a1bc2557f9922c4f42b91d0/hexagon-deposit-v2/metadata.json) · [Receipt](https://github.com/long-mathematics/effective-e-function-measures/blob/d40ec9305185a9af2a1bc2557f9922c4f42b91d0/hexagon-deposit-v2/receipt.json) | Verify the title, AI disclosure, license, and version identifier |

The uploaded ZIP has SHA-256
`7115203649c5e66b40a3eaf733e53e2eef533efe618c48044f6afc8fed010cf8`.
Hexagon separately records the expanded source tree in the receipt.

## Background and earlier audits

| File | Purpose |
| --- | --- |
| [Published v1](https://hexagonmath.org/abs/2612.00250v1) | First deposited manuscript |
| [Original release package](release/README.md) | Historical pre-deposit snapshot with archives, metadata, and hashes |
| [Original release audit](notes/release-audit-2026-12-02.md) | Initial proof reviews, clarifications, regression run, and PDF checks |
| [Audit record](notes/audit-2026-12-02.md) | Review scope, verification performed, and remaining limitations |
| [Dependency ledger](notes/dependencies.md) | Primary sources and the exact results used |
| [Structural audit](notes/structural-audit.md) | Canonical module, descent, and the modified rank argument |
| [Algorithm audit](notes/algorithm-audit.md) | Bounded charts, exact rank strata, and termination |
| [Effectivity audit](notes/effectivity-audit.md) | Arithmetic input, analytic constants, and all-height estimates |
| [Parameter and transfer audit](notes/parameter-transfer-audit.md) | Rescaling, a uniform auxiliary-degree bound, and the exact gamma–zeta comparison |
| [Review resolution](notes/review-resolution-2026-12-02.md) | Source-checked responses to the supplied Claude and Gemini reports |
| [Bessel example audit](notes/bessel-example-audit.md) | A rank-five Bessel input, its three selected values, and the finite certificate |
| [Multiplicity proof audit](notes/multiplicity-proof-audit.md) | Explicit constant, zero-remainder spaces, local bounds, and termination |
| [Multiplicity guide](multiplicity/README.md) | Input format, commands, intermediate bounds, and exact compressed integers |
| [Optimized multiplicity routine](multiplicity/optimized.py) | Exact rational input, local spectra, intermediate certificates, and verification |
| [Multiplicity optimization audit](notes/multiplicity-optimization-audit.md) | Retained denominator orders, exterior minors, integer budgets, and special cases |
| [Threshold guide](quantitative/README.md) | Exact optimization from certified numerical module bounds |
| [Threshold optimization audit](notes/constant-threshold-optimization.md) | Smaller rank condition, separate absorption margins, and determinant endgame |
| [Selected exponential optimization](notes/selected-exponential-optimization.md) | Stronger all-height constant and its exact arithmetic certificate |
| [Examples guide](examples/README.md) | Executable certificates, commands, and their precise scope |

## The theorem

Let

$$
\theta=(1,g_1(1),\ldots,g_n(1))
$$

be linearly independent over the rationals, where the `g_i` are strict
E-functions with rational Taylor coefficients. Given certified input data
and a positive rational `epsilon`, the manuscript gives a terminating
algorithm returning a positive rational `c` such that

```math
\left|h_0+\sum_{i=1}^n h_i g_i(1)\right|
\ge c H^{-n-\varepsilon},
\qquad
H=\max_i|h_i|,
\quad h\in\mathbb Z^{n+1}\setminus\{0\}.
```

The selected functions need not form a differential system. A corollary gives
an effective polynomial measure with exponent `t - 1 + epsilon`, where `t`
is the rational dimension of the chosen monomial values.

### Irrationality measures in the revision

For a monic polynomial of degree $d$ with rational E-values as coefficients, let
$t$ be the dimension of the rational span of all coefficients, including the
leading 1. Given rational $\varepsilon>0$, §7 computes one rational $c>0$ such
that every real irrational root $\lambda$ satisfies

$$
\left|\lambda-\frac{p}{q}\right|\ge c q^{-dt-\varepsilon}
\qquad(p\in\mathbb Z,\ q\in\mathbb Z_{\ge 1}).
$$

The proof removes common rational polynomial factors before applying the
linear-form bound. For a strict E-function $F$ over $K$ and nonzero algebraic
$\alpha$, it uses rational multiplication matrices for the field $K(\alpha)$ to form a
characteristic polynomial with rational E-values as coefficients. If
$F(\alpha)$ is real and irrational and $\delta=[K(\alpha):\mathbb Q]$, the
algorithm gives exponent $\delta t+\varepsilon$, hence
$\delta(\delta+1)+\varepsilon$. Here $t$ is the rational rank of the
characteristic polynomial's coefficients at one. For number-field inputs the
coefficient bound covers every embedding and the common denominator clears
the Taylor coefficients to algebraic integers.

### Certified input matters

For each function, the input consists of its rational differential equation,
enough rational initial Taylor coefficients, and proved constants `C,D` for

```math
g(z)=\sum_{m\ge0}a_m\frac{z^m}{m!},\qquad
|a_m|\le C^{m+1},\qquad
\mathrm{den}(a_0,\ldots,a_m)\le D^{m+1}.
```

The algorithm operates on valid inputs. It does not decide the arithmetic
E-function conditions or extract these bounds from a bare E-function
membership promise. The manuscript proves that supplied bounds can be
propagated through the necessary operations and desingularization.

## What changes in the proof

The starting paper is [CFR, version 1](https://hexagonmath.org/2612.00136v1).
It identifies a non-explicit differential submodule as the source of
ineffectiveness. This manuscript replaces the minimal-rank slope maximizer
with the **unique largest maximal-slope module**.

Four steps connect the module construction to the final constant.

1. Ordinary-point fiber exactness makes rank modular and remainder rank
   submodular. This proves the canonical module's uniqueness.
2. A right-factor degree bound gives finitely many bounded algebraic charts.
   E-value relation algorithms make the remainder-rank strata decidable.
   Selection over the algebraic numbers, followed by Galois descent, computes
   the rational canonical module.
3. A slope–fiber inequality and a multiplicity argument retaining nonzero
   obstruction rank prove full target rank for this new choice. The old
   inference that the obstruction rank is zero is not reused.
4. Certified analytic and arithmetic estimates give an explicit parameter
   threshold and a positive rational constant at every height. The least
   parameter case is handled directly, with no unidentified exceptional
   finite range.

The audit notes record the hypotheses and interfaces for each step. In
particular, optimization is over algebraic-coefficient modules; substituting
arbitrary complex-coefficient modules would give a different problem.

The follow-up review adds an explicit pairing–fiber lemma, the rational
cyclic-closure description of `N_P`, a numbered multiplicity interface,
and a notation guide. The subsequent extraction replaces the opaque
multiplicity call by the explicit routine below. Direct source checks
confirm that the Bostan–Rivoal–Salvy degree bound already uses a simultaneous
common denominator, so the chart bound requires no additional factor of
the rank. The review record distinguishes these clarifications from alleged
typos that were already correct in the committed source.

## Implemented multiplicity optimization

For every exact rational differential matrix `A` of size `q`, the optimized
routine returns a permissible integer no larger than the retained baseline.
Let `D` be the minimal monic common denominator, `v=ord_0(D)`,
`c_tr=res_0(tr A)`, and `h=q(q-1)/2`. Given certified local order and
slope bounds `R,kappa`, one improved candidate is

```math
c_{\rm ret}
=\max\left(2,\;1+dh,\;
1+\left\lfloor(q-1)R+c_{\rm tr}+(d+\kappa+1-v)h\right\rfloor\right).
```

For a genuine simple pole, a sharper candidate uses the residue eigenvalues:

```math
c_{\rm sp}=\max\left(2,\;1+dh+
\left\lfloor\overline{\sum_i\max(0,\Re\lambda_i)}\right\rfloor\right).
```

The bar denotes a certified rational upper bound, obtained by exact root
isolation. The proof rounds the **integer order budget**; it does not round
an arbitrary real sum of orders down. Higher-order presentations of regular
singular systems use an improved weighted inverse gauge. Explicit diagonal
irregular systems bypass the universal local bound. The general irregular
fallback retains the explicit Bertrand–Chirskii–Yebbou expression.

| Exact input system | Baseline | Optimized |
| --- | ---: | ---: |
| `diag(0,1,2)` | 4 | 4 |
| Scalar `1000000/z` | 2,000,001 | 1,000,001 |
| Scalar `-1000000/z` | 1,000,001 | 2 |
| Rank-five Bessel system | 26 | 11 |
| Rank-seven polyexponential system, `T=1,64` | 57 | 22 |
| `[[0,-1/z^2],[0,0]]` | 9 | 2 |
| `[[0,-2/z^3],[0,0]]` | 12 | 3 |
| Scalar `1/z^2` | `2^(6^(6^8))+16` | 2 |

These are multiplicity constants for the specified systems, not their final
Diophantine constants. The full zero-remainder space is retained, and the
rank conclusion remains `q-rho` without an upper restriction on `tau`.
The verifier checks rational identities, exact root enclosures, and every
candidate bound. The baseline implementation and its 13 fixtures are
unchanged; the optimized suite has 21 systems.

## Implemented numerical threshold and endgame

The quantitative rank argument now needs only

$$
K\ge n(M-1)+c_2+c_1.
$$

This removes the ambient-rank factor from the numerical rank threshold.
The coefficient and error bounds have separate positive absorption margins;
the routine finds their least integer cutoffs by exact integer-root
calculations. An independent successive-parameter margin, sharper cofactor
bounds, and rounding only the final exponent improve the determinant
endgame as well.

The [numerical routine](quantitative/threshold.py) returns an exact rational
constant expression from a certified fixed-module packet. Its four test
packets are **conditional numerical examples**: they test this stage without
claiming that the input bounds have been obtained for a particular E-function
tuple. For one packet, the sufficient parameter shrinks from a 20,881-bit
integer to a 3,065-bit integer. The working-tree canonical mode supplies the
upstream module and analytic data starting from a certified function input.

## Parameter dependence and gamma–zeta tests

The manuscript now tracks rational rescaling, derivative order, polynomial
degree, coefficient and denominator certificates, ambient rank, and epsilon.
It also gives an explicit upper bound on the auxiliary degree search. Thus
the degree and auxiliary ranks can be bounded independently of the evaluation
parameter for a fixed-size family and fixed epsilon.

For

$$
\mathcal E_s(z)=\sum_{n\ge1}\frac{z^n}{n!n^s},
$$

the family `(1, E_3(-T), E_5(-T))` has a proved uniform algorithm for its
all-height constant. At positive integer `T`, the containing system has
exact rank 7 and simultaneous input bounds `C=T`, `D=1024`. This is a
uniform computability statement; no asymptotic rate for the output constant
has been proved or computed.

Rational polynomial cumulants also give E-functions `Z_3,Z_5` converging to
`zeta(3),zeta(5)` with explicit exponential tails. The
[addendum](notes/normalized-polyexponentials.md) proves their independence
at each fixed nonzero algebraic argument and gives simultaneous input
bounds `C=max(31,5T)` and `D=1024` for the 18 functions at positive integer
`T`. The exact example program tests both families at `T=1,2,4,8,16,32,64`, through height 100. At
`T=32,64`, its normalized tail comparison certifies the finite statement

$$
|h_0+h_1\zeta(3)+h_2\zeta(5)|>27/10^6
\qquad(0<\max_i|h_i|\le100).
$$

The missing all-height transfer estimate is stated precisely in the
[parameter audit](notes/parameter-transfer-audit.md). These computations
do not establish that estimate or a new all-height independence result
for the limiting constants.

## Examples

The manuscript includes all-height proofs of

$$
|h_0+h_1e+h_2e^2|
\ge\frac{1}{16019107872768}H^{-3}
$$

and

```math
|h_0+h_1(e+e^2)+h_2e^3|
\ge 2^{-(2+177492\,2^{86686})}H^{-5/2}
\gt 2^{-2^{86704}}H^{-5/2}.
```

The second tuple has three selected coordinates inside a differential
closure of rank four. For the same height exponent $5/2$, v1 gave
$2^{-2^{173198}}$. Counting the vanishing equations separately at each
derivative order improves the constant to $2^{-2^{86704}}$ in the revision.
The checker verifies 239 possible proper rank pairs in 240 residue classes.
The all-height conclusion also uses the written Wronskian and determinant proofs.

An exact finite scan separately proves

$$
|h_0+h_1(e+e^2)+h_2e^3|H^{5/2}>73/100
\quad (1\le H\le1000).
$$

That finite-range constant is not asserted beyond height 1000. The programs
use exact integer and rational arithmetic and do not implement or formally
verify the general theorem.

### A non-elementary Bessel benchmark

For

$$
\Lambda_{\rm Bes}(h)=h_0+h_1J_0(1)+h_2J_0(2),
$$

an exact scan certifies

$$
|\Lambda_{\rm Bes}(h)|>\frac{10911}{10^6}H^{-5/2}
\qquad(1\le H\le1000).
$$

The scaled minimum in this box is exactly
`1-J_0(1)-J_0(2)`, approximately `0.0109115343007977805`,
uniquely attained up to sign by `(-1,1,1)`.
The certificate covers all `8,012,006,000` nonzero triples through
`2,002,000` exact nearest-integer decisions and the height-one checks.
An independent full enumeration through height ten recovers both the
absolute and scaled minima and their uniqueness.

The containing system `(1,u,u',v,v')`, with `u(z)=J_0(z)` and
`v(z)=J_0(2z)`, has exact rank five and simultaneous arithmetic
certificates `C=D=2`. The manuscript proves functional independence by
coefficient comparison and invokes Beukers at the ordinary point one.
Thus the main theorem applies with selected exponent `2+epsilon`.
Its all-height numerical constant has not been computed for this input;
the displayed rational constant is certified only through height 1000.
The optimized multiplicity constant of the displayed base system is
`11`, improved from `26`. This does not compute the constant for the
larger canonical auxiliary system needed by the general algorithm.
Zudilin's 1996 theorem already covers near-optimal measures for these
particular Bessel values, so this is a classical benchmark for the framework.

## Reproduce

Use Python 3.11 or later with assertions enabled. From the repository
root, run the current checks and then replay both historical archives.

```sh
python -m pip install -r requirements-reproducibility.txt
make PYTHON=python check
make PYTHON=python archive-check
```

`make check` runs 57 regression tests, verifies 38 stored certificate
pairs, and compares 84 regenerated JSON records, ignoring only example
timings. It also checks both cubic Apéry records and runs
`make normalized-check` for the symbolic system and independent finite
scans. Four threshold certificates assume their numerical inputs.
These checks do not formally verify the mathematical proofs.

`make archive-check` verifies the pinned release-candidate and v2 archives,
matches each TeX tree and manifest, then runs the original 39 tests and
84 record comparisons in each isolated snapshot. The release-candidate
PDF is checked inside its historical bundle. The loose PDF in `output/pdf`
now corresponds to v2. See the [verification script](scripts/verify_records.py).

For the original v2 commands alone, use a separate fresh clone.

```sh
git switch --detach d40ec9305185a9af2a1bc2557f9922c4f42b91d0
python -m pip install -r requirements-reproducibility.txt
make PYTHON=python examples multiplicity-check optimization-check
```

The targets write regenerated certificates under `tmp/checks/`. In the
revision audit, all 39 regression tests passed. The five numerical example
records, 27 baseline multiplicity records, 43 optimized multiplicity records,
and nine endgame records reproduced. The separate symbolic checks recover
the quartic characteristic polynomial both by a determinant and by traces.

The [multiplicity guide](multiplicity/README.md) and
[threshold guide](quantitative/README.md) give individual compute/verify
commands and describe the scope of each certificate.
The [implementation audit](notes/multiplicity-implementation-audit.md)
records the checked inputs and exact reproduction results.

To rebuild the PDF, use a working TeX Live or MiKTeX installation with
`pdflatex`, Latin Modern, and the packages listed in the manuscript preamble:

```sh
make pdf
```

The Makefile runs LaTeX three times to resolve the table of contents and
cross-references. The committed PDF is included for convenient review.
Environment-specific TeX format/font-cache repairs used during preparation
are not part of the mathematical source or required on a normal installation.

## Review priorities

The next mathematical review should concentrate on the slope–fiber argument,
the explicit multiplicity proof and its certificate verifier, and the exact
algebraic rank-stratum computation and descent.
The working-tree implementation and its new analytic and size estimates
also require independent review.
