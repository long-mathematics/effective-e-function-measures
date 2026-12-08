# Exact E-function examples

These programs reproduce exact arithmetic certificates for the following tuples and families:

| Program | Tuple | What the computation checks |
|---|---|---|
| `effective_e_triple.py` | $(1,e,e^2)$ | Constants in an all-height Hermite integral proof, a finite structural rank example, and an independent finite height scan. |
| `partial_e_triple_finite_scan.py` | $(1,e+e^2,e^3)$ | A finite height certificate, one exact Padé example, and arithmetic associated with separately proved analytic estimates. |
| `partial_e_triple_optimized.py` | $(1,e+e^2,e^3)$ | Exact arithmetic, all floor classes, and proper-rank exclusions for the improved all-height proof. |
| `polyexponential_family.py` | $(1,E_3(-T),E_5(-T))$ and the cumulant normalization | Finite height certificates at seven parameters and exact gamma–zeta tail comparisons. |
| `bessel_selected_values.py` | $(1,J_0(1),J_0(2))$ | A finite height certificate with an independent direct-factorial, full-box verification. |

The mathematical proofs are in the manuscript, including its [exponential examples](../paper/sections/examples.tex) and [Bessel example](../paper/sections/bessel-example.tex). The general effectivity theorem also uses the structural, algebraic, and quantitative arguments in the other manuscript sections. These programs do not implement the general submodule-selection algorithm or provide a formal verification of that theorem.

## Normalized polyexponential checks

Run `make normalized-check` from the repository root with the pinned
SymPy dependency installed. [The symbolic program](normalized_packet.py)
checks the [rank-18 system](normalized_packet.json) against polynomial
expansions. [A separate standard-library program](check_zeta_transfer.py)
checks all 14 raw and normalized scans and the limiting height-100 box
using rational intervals. The [research addendum](../notes/normalized-polyexponentials.md)
gives the proofs and distinguishes multiplicity from an all-height bound.
The current family record updates only the ambient independence and rank
metadata from v2. Its finite calculations use neither fact.

## Requirements and commands

Use Python 3.11 or later. The five programs in the table use only the Python standard library. The verification recorded below used Python 3.12.16.

Run these commands from this `examples` directory to regenerate the recorded JSON files:

```bash
python3 effective_e_triple.py --height 1000 --output effective_e_triple_results.json
python3 partial_e_triple_finite_scan.py --prefixes 10 100 1000 --taylor-order 35 --output partial_e_triple_finite_scan_results.json
python3 partial_e_triple_optimized.py --output partial_e_triple_optimized_results.json
python3 polyexponential_family.py --parameters 1 2 4 8 16 32 64 --height 100 --digits 70 --output polyexponential_family_results.json
python3 bessel_selected_values.py --prefixes 10 100 1000 --digits 70 --check-height 10 --output bessel_selected_values_results.json
```

For the first program, `--height 1000` automatically includes prefix summaries at 10, 100, and 1000. The partial-tuple finite scan and Bessel program take those prefixes explicitly. All print a compact summary and write the complete certificate to the requested JSON file.

Run the suite without Python's `-O` or `-OO` options because the earlier programs use assertions. The Bessel program uses explicit checks that remain active under optimization. A successful run exits with code zero. Insufficient precision or a failed certificate raises an exception; the code does not silently accept an unresolved sign or nearest-integer decision.

To reproduce the checks without replacing the recorded JSON, use temporary output files:

```bash
python3 effective_e_triple.py --height 1000 --output /tmp/effective_e_triple_recheck.json
python3 partial_e_triple_finite_scan.py --prefixes 10 100 1000 --taylor-order 35 --output /tmp/partial_e_triple_finite_scan_recheck.json
python3 polyexponential_family.py --output /tmp/polyexponential_family_recheck.json
python3 bessel_selected_values.py --output /tmp/bessel_selected_values_recheck.json
```

The only nondeterministic JSON field is the top-level `elapsed_seconds`. The following comparison ignores precisely that field and checks every other value, including all exact integer endpoints:

```python
import json
from pathlib import Path

pairs = [
    ("effective_e_triple_results.json", "/tmp/effective_e_triple_recheck.json"),
    ("partial_e_triple_finite_scan_results.json", "/tmp/partial_e_triple_finite_scan_recheck.json"),
    ("polyexponential_family_results.json", "/tmp/polyexponential_family_recheck.json"),
    ("bessel_selected_values_results.json", "/tmp/bessel_selected_values_recheck.json"),
]
for recorded_path, fresh_path in pairs:
    recorded = json.loads(Path(recorded_path).read_text())
    fresh = json.loads(Path(fresh_path).read_text())
    recorded.pop("elapsed_seconds")
    fresh.pop("elapsed_seconds")
    assert recorded == fresh, recorded_path
    print("PASS:", recorded_path)
```

## Closed tuple: $(1,e,e^2)$

Write

$$
L(h)=h_0+h_1e+h_2e^2,
\qquad H=\max(|h_0|,|h_1|,|h_2|).
$$

### Constants valid at every height

The Hermite integral argument in the source-file docstring and manuscript applies to every nonzero integer triple. The program checks the exact integer comparisons selecting these constants:

| Exponent $p$ | Minimizing auxiliary index $m$ | Certified constant $c$ in $\lvert L(h)\rvert\ge cH^{-p}$ |
|---|---:|---:|
| $3$ | 6 | $1/16019107872768$, with dyadic weakening $2^{-44}$ |
| $5/2$ | 29 | $2^{-59}$ |
| $9/4$ | 1050 | $2^{-431}$ |

The all-height argument proves nonsingularity of the Hermite matrix for every auxiliary index using an integral with an integrand of constant sign. It then minimizes an explicit sequence whose consecutive ratio is strictly increasing. The program uses exact integer powers for the minimizing-index and dyadic-constant comparisons. Decimal logarithms in the output are presentation data and do not decide these inequalities.

As additional finite checks, the code constructs the integral Hermite matrices at $m=1,2,4,6,7,12$, verifies integrality and the required size bounds, and verifies the determinant values $2(-4)^m$ at those indices. These finite determinant checks are separate from the proof of nonsingularity for all $m$.

### Structural example

The program checks the degree-three datum with canonical module rank 6, pairing rank 2, and slope 3. Its diagonal connection is

$$
\mathrm{diag}(-4,-3,-2,-5,-4,-3).
$$

The vector $(3+z,4z,z-3,0,0,0)$ has a Padé remainder of exact order 5, with first nonzero Taylor coefficient $1/30$. Its first three projected derivative rows at one are

```math
\begin{pmatrix}
4&4&-2\\[0pt]
-15&-8&5\\[0pt]
56&12&-12
\end{pmatrix},
\qquad \det=8.
```

Thus this example has zero-remainder dimension $\rho=3$ inside the rank-six module, while the target rank is three. It is an exact finite test of the rank mechanism. The underlying tuple is a closed differential system, so this example alone does not test the gain for a selected tuple of smaller size than its differential closure.

### Independent finite scan

The scan encloses $e$ and $e^2$ using exact rational Taylor bounds and a fixed-point denominator $10^{80}$. It examines 2,002,000 pairs after sign symmetry and 541,883 candidate triples individually. The coverage argument includes all other triples: for each pair, only integers surrounding the negative linear combination can produce absolute remainder below one; pure nonzero integer forms are immediate.

The following decimal numbers summarize certified intervals stored in the JSON:

| Prefix bound $B$ | Nonzero triples covered | Unique minimizer of $\lvert L\rvert$, up to sign | Minimum $\lvert L\rvert$, approximately |
|---:|---:|---|---:|
| 10 | 9,260 | $(5,-10,3)$ | 0.01564998779850167191 |
| 100 | 8,120,600 | $(-33,-83,35)$ | 0.0004282995279965818389 |
| 1000 | 8,012,006,000 | $(562,-378,63)$ | 0.000003075111865349328266 |

For all three prefixes, the unique minimizer up to sign of $H^3\lvert L\rvert$ is $(-2,-2,1)$, with value approximately

$$
0.3800604638995219479211798570.
$$

Exact integer endpoints certify the minima and their uniqueness. The first program also rounds the displayed decimal interval endpoints outward. The finite scan is an independent check; the integral proof is what establishes the stated constants at every height.

## Selected tuple: $(1,e+e^2,e^3)$

Write

$$
\Lambda(h)=h_0+h_1(e+e^2)+h_2e^3,
\qquad H=\max(|h_0|,|h_1|,|h_2|).
$$

### The finite certificate

At the documented settings, the program proves

$$
|\Lambda(h)|H^{5/2}>\frac{73}{100}
\qquad(1\le H\le1000).
$$

It uses the exact enclosure

$$
\sum_{k=0}^{35}\frac1{k!}
\lt e<
\sum_{k=0}^{35}\frac1{k!}+\frac1{35\cdot35!}.
$$

The stored lower and upper numerators differ by one, with denominator $35\cdot35!$. Cubing and multiplying rational intervals gives enclosures for the target values. Comparisons of scaled values use $\lvert \Lambda\rvert^2H^5$, so no floating-point square root decides a certificate.

There are 2,002,000 certified nearest-integer decisions and zero ambiguous decisions. For fixed $(h_1,h_2)$, every non-nearest $h_0$ gives $\lvert \Lambda\rvert>1/2$. At height at least two its scaled value exceeds $2\sqrt2>1$, and the recorded scaled minimum is below one. All 13 sign-normalized triples of height one are checked separately. This covers the full cube, including pairs for which the nearest integer lies outside the cube.

| Prefix bound $B$ | Candidates checked individually | Unique minimizer of $\lvert \Lambda\rvert$, up to sign | Minimum $\lvert \Lambda\rvert$, approximately |
|---:|---:|---|---:|
| 10 | 27 | $(-10,-1,1)$ | 0.02180100420202772166 |
| 100 | 1,018 | $(32,-29,13)$ | 0.0008198928614877830598 |
| 1000 | 99,683 | $(-209,-496,260)$ | 0.00001195649533680357690 |

The candidate counts include the 13 height-one checks. The full cube at $B=1000$ contains 8,012,006,000 nonzero triples.

For all three prefixes, the unique scaled minimizer up to sign is $(0,-2,1)$, of height two, with

```math
|e^3-2e^2-2e|\,2^{5/2}
\approx0.730520113949545080418752867730064434.
```

The exact JSON numerators and denominators certify the value's strict separation from $73/100$ and from the other candidates. Decimal strings in this second program are rounded presentation approximations; only the exact rational endpoints drive its decisions.

### Exact finite Padé example

The program verifies the polynomials

```math
\begin{aligned}
A&=(12z+32,\;3z+11,\;3z+5),\\[0pt]
B&=(27z-27,\;27z+27),\\[0pt]
C&=(3z-5,\;3z-11,\;12z-32),
\end{aligned}
```

with $B_0=B_3=0$, in

$$
R_j=A_j+e^zB_j+e^{2z}B_{j-1}+e^{3z}C_j,
\qquad j=1,2,3.
$$

Their exact vanishing orders are $(5,7,5)$, and the first nonzero Taylor coefficients are $(9/10,3/140,9/10)$. The first three coefficient jets at one are

```math
\begin{pmatrix}
66&54&-30\\[0pt]
-78&0&6\\[0pt]
118&0&2
\end{pmatrix},
\qquad \det=46656.
```

This computation establishes the stated finite symbolic example. It does not establish estimates for every auxiliary degree or parameter.

### Separate all-height analytic proof

The JSON retains a separately labeled metadata block for the analytic inputs

$$
M_0=2^{10000000},\qquad
A\le(M^M)^{201/200},\qquad
E\le(M^M)^{-91/50}
\quad(M\ge M_0).
$$

The program checks the rational arithmetic

$$
\frac{91}{50}-\frac{201}{200}=\frac{163}{200},
\qquad
\frac{2(201/200)^2}{163/200}
=\frac{40401}{16300}<\frac52,
$$

whose positive margin is $349/16300$. It records the proposed all-height constant $2^{-2^{10000025}}$, but it does not verify the analytic estimates or infer that conclusion from the scan. Its field `all_height_proof_verified_by_finite_scan` is explicitly `false`.

The written proof of that baseline all-height selected-tuple bound is in the manuscript, Proposition `prop:partial-example`, in [examples.tex](../paper/sections/examples.tex). The metadata's reference to estimates established separately in chat records its provenance; it is not a substitute for the mathematical proof. In particular, the much larger constant $73/100$ is asserted only through height 1000.

## Optimized all-height selected-tuple proof

The new [proof subsection](../paper/sections/selected-exponential-optimization.tex)
gives, for every nonzero integer triple,

```math
|h_0+h_1(e+e^2)+h_2e^3|
\ge 2^{-(2+177492\,2^{86686})}H^{-5/2}
>2^{-2^{86704}}H^{-5/2}.
```

It replaces the preceding baseline constant without changing the exponent.
The construction uses 15 remainders and 44 polynomial components, with
`K=floor(703M/240)`. Keeping the positive row sums in the vanishing
equations, the precise Wronskian derivative loss, and the height and error
budgets separately reduces the starting exponent to `86686`.

The new program checks 239 possible proper rank pairs, 57,360
rank-pair/residue combinations, and all 240 simultaneous floor/ceiling
classes. Exact affine and quadratic continuation checks extend those
arithmetic inequalities to all later periods. The JSON records the constant
as an exact expression; it does not attempt to construct the auxiliary
polynomials at the enormous starting parameter.

The written proof supplies the pigeonhole, Wronskian, tail, and determinant
arguments. The program verifies their finite arithmetic conditions; it is
neither a formal proof of the analytic arguments nor an extrapolation of the
finite-height scan. See the [optimization note](../notes/selected-exponential-optimization.md).

## Reproduction record

Both documented temporary-output commands were executed on December 2, 2026, with Python 3.12.16 and exited with code zero. The resulting JSON objects were compared with the recorded files after removing only `elapsed_seconds`.

| Recorded output | Comparison | Observed program runtime |
|---|---|---:|
| `effective_e_triple_results.json` | Exact match except runtime | 2.035 seconds |
| `partial_e_triple_finite_scan_results.json` | Exact match except runtime | 2.635 seconds |

These times describe the verification run and are not performance guarantees. No certificate values or source programs were changed by the reproduction check.

## Moving polyexponential parameters

[polyexponential_family.py](polyexponential_family.py) and its recorded output
[polyexponential_family_results.json](polyexponential_family_results.json) study

$$
E_s(z)=\sum_{n\ge1}\frac{z^n}{n!n^s},\qquad
(1,E_3(-T),E_5(-T)),\qquad (1,Z_3(-T),Z_5(-T)),
$$

where the rational polynomial normalization is

$$
Z_r(z)=r[u^r]\log\left(1-\sum_{j\ge1}E_j(z)u^j\right).
$$

Only the finitely many terms needed for the indicated coefficient are used.
For example, $Z_3=-3E_3-3E_1E_2-E_1^3$. The program uses the Python standard
library and requires no numerical or symbolic mathematics package. From this
directory, reproduce the recorded parameters and precision with

```sh
python3 polyexponential_family.py --parameters 1 2 4 8 16 32 64 --height 100 --digits 70 --output /tmp/polyexponential_family_recheck.json
```

These parameter, height, and precision arguments are also the defaults. Run
without `-O` or `-OO`, because certificate checks use assertions. The comparison
procedure above applies after removing only `elapsed_seconds`.

### Exact finite certificates

For each positive integer $T$, the alternating series for $E_s(-T)$ is summed
with exact fractions until the first omitted term is at most
$10^{-(\mathrm{digits}+20)}$ and the truncation index is at least $T$.
The ratio of successive term magnitudes is
$Tn^s/(n+1)^{s+1}<1$ in this range. Consequently, the partial sum and the
partial sum plus the first omitted term are rigorous endpoints. Rational
interval arithmetic propagates these enclosures through $Z_3$ and $Z_5$.
Outward rounding onto a denominator $10^{70}$ then allows all scan decisions
to use integers. Decimal strings are presentation approximations.

For either pair $(a,b)$, write $H(h)=\max_i|h_i|$ and

```math
c_{100}(a,b)=\min_{0\lt H(h)\le100}
  |h_0+h_1a+h_2b|\,H(h)^{5/2}.
```

Each scan covers all $201^3-1=8{,}120{,}600$ nonzero integer triples in this
box. It examines $20{,}200$ sign-normalized pairs $(h_1,h_2)$, certifies the
nearest integer choice of $h_0$, and clamps it to the allowed interval when
necessary. Every omitted non-nearest integer has absolute error greater than
$1/2$. At height at least two its scaled error exceeds one, while $(1,0,0)$
gives one; all 13 sign-normalized height-one triples are checked separately.
The computed absolute minimum is also certified below $1/2$. Strict interval
separation proves the recorded absolute and scaled minimizers unique up to
sign. Comparisons of scaled values use their squares, so no floating-point
square root enters a decision.

The JSON stores exact rational absolute enclosures, squared scaled enclosures,
and a positive rational `certified_finite_scaled_lower_bound`. That last
quantity is a valid constant in the stated box. The following rounded numbers
describe the minima; the JSON fractions carry the certificates.

| $T$ | Raw $c_{100}$ | Normalized $c_{100}$ | Raw gamma-polynomial transfer | Normalized zeta transfer |
|---:|---:|---:|:---:|:---:|
| 1 | 0.0149773199010 | 0.0805916398790 | No | No |
| 2 | 0.151659977717 | 0.0333424065855 | No | No |
| 4 | 0.0932248782022 | 0.0359805356276 | No | No |
| 8 | 0.530615077827 | 0.0370166316466 | Yes | No |
| 16 | 1 | 0.0369278307027 | Yes | No |
| 32 | 1 | 0.0369277551434 | Yes | Yes |
| 64 | 0.712306610047 | 0.0369277551434 | Yes | Yes |

### What the tail comparisons establish

The raw quantities satisfy $E_r(-T)=-A_r(T)+R_r(T)$, where

$$
A_r(T)=[u^r]T^u\Gamma(1-u),\qquad
|R_r(T)|\le e^{-T}T^{-r}.
$$

Thus the raw scan transfers to $(1,-A_3(T),-A_5(T))$, which contains
polynomials in $\log T$, Euler's constant, and zeta values. The normalized
quantities instead tend to $\zeta(3)$ and $\zeta(5)$. These are distinct
transfers, as explained in the manuscript's gamma-transfer section.

The code makes both tail tests rational. Put
$q=\sum_{k=0}^{12}1/k!\lt e$ and
$`L_T=(T-1).\mathrm{bit\_length}()+5\ge\log T+5`$. It uses the pair-error
upper bounds

$$
\widehat\Delta_{\rm raw}(T)=q^{-T}(T^{-3}+T^{-5}),\qquad
\widehat\Delta_{\rm norm}(T)=
  (36L_T^2+400L_T^4)\frac{q^{-T}}{T}.
$$

If $m$ is the certified rational lower endpoint for the absolute minimum in
the box, the test is exactly $m>100\widehat\Delta(T)$. A successful test
certifies the positive lower bound $m-100\widehat\Delta(T)$ for **every**
nonzero target form of height at most 100. A failed test says only that this
particular error bound did not establish a transfer. At $T=64$, for example,
the normalized calculation certifies a lower bound approximately
$2.73075327545\times10^{-5}$ for all such forms in
$(1,\zeta(3),\zeta(5))$.

An independent full enumeration at height seven for $T=1,4,32$ agreed with
the optimized scan in all six raw and normalized cases. This is a check of
the finite enumeration reduction. The program neither assumes independence
of the normalized values nor proves it at unrestricted height. Its output
explicitly records `all_height_constants_computed: false`: no general
all-height $c(T)$ or asymptotic bound for that constant is computed here.

## Selected Bessel values: $(1,J_0(1),J_0(2))$

[bessel_selected_values.py](bessel_selected_values.py) and
[bessel_selected_values_results.json](bessel_selected_values_results.json)
give a finite certificate for

$$
\Lambda(h)=h_0+h_1J_0(1)+h_2J_0(2),\qquad
H(h)=\max_i|h_i|.
$$

At the recorded settings the program proves

$$
|\Lambda(h)|H(h)^{5/2}>\frac{10911}{10^6}>\frac1{100}
\qquad(1\le H(h)\le1000).
$$

In all three prefix boxes $B=10,100,1000$, the minimum of the scaled
quantity is exactly

$$
1-J_0(1)-J_0(2)
\approx0.0109115343007977804984550192473881533,
$$

uniquely attained up to sign by $(-1,1,1)$. The absolute minima differ:

| Height bound $B$ | Absolute minimizer, up to sign | Its actual height | Minimum $\lvert\Lambda\rvert$, approximately |
| ---: | --- | ---: | ---: |
| 10 | $(5,-8,5)$ | 8 | $0.00212759675755407134$ |
| 100 | $(-60,67,39)$ | 67 | $0.0000146141080499988477$ |
| 1000 | $(366,-684,703)$ | 703 | $0.000000130639553448827913$ |

### Enclosures and exhaustive coverage

The program uses

$$
J_0(x)=\sum_{k\ge0}\frac{(-1)^k(x^2/4)^k}{(k!)^2},
\qquad x=1,2.
$$

Consecutive partial sums are rational lower and upper bounds because
the term ratio in absolute value is $x^2/[4(k+1)^2]$ and the terms
decrease to zero. With `--digits 70 --guard-digits 20`, the last
included indices are 31 for $J_0(1)$ and 38 for $J_0(2)$. The first
omitted term is at most $10^{-90}$. Outward rounding to a common
denominator $10^{70}$ turns subsequent comparisons into integer
arithmetic. The exact series intervals and rounded intervals are both
stored in the output.

These enclosures certify that both values are positive and their sum
is below one. For every sign-normalized pair $(h_1,h_2)$ the unique
nearest integer to $-h_1J_0(1)-h_2J_0(2)$ therefore lies in the box of
height $\max(|h_1|,|h_2|)$. A strict half-integer interval test verifies
each nearest choice. Every other $h_0$ gives $|\Lambda|>1/2$. At height
at least two its squared scaled value is greater than eight, while the
recorded scaled minimum is below one. All thirteen height-one sign
classes are checked separately.

At $B=1000$ there are $2,002,000$ certified nearest-integer decisions,
zero ambiguities, and $2,002,009$ distinct evaluated candidates. This
reduction covers all $8,012,006,000$ nonzero triples in the full cube.
The streaming minimum tracker compares the best upper endpoint with
the two smallest lower endpoints, proving strict separation from every
other candidate and uniqueness up to sign.

The comparison objective is $|\Lambda|^2H^5$, so floating-point square
roots never decide a result. Exact integer square roots also produce
rational endpoints for the unsquared scaled value. Inside
`scaled_minimum`, `minimum_interval` is explicitly marked
`interval_is_squared_scaled_value: true`; the unsquared interval is
`witness.scaled_value_interval`. Decimal strings are presentation
approximations, while the rational fields carry the certificate.

### Independent verification and theorem applicability

The default independent check enumerates all $9,260$ nonzero triples
through height ten, using direct factorial and power summation through
index 80. It uses neither sign symmetry nor nearest-integer reduction.
Its tighter enclosures recover both different minimizing sign classes,
their values, and their uniqueness.

The [written Bessel proof](../paper/sections/bessel-example.tex) supplies
the rank-five system, simultaneous bounds $C=D=2$, functional
independence by coefficient comparison, and Beukers specialization at
one. Thus the main theorem applies with exponent $2+\varepsilon$.
These mathematical prerequisites are independently established; the
finite scan does not assume independence and certifies its finite box
directly.

The output records `all_height_constant_computed: false` and
`general_effectivity_algorithm_implemented: false`. The rational
constant above is certified only for $H\le1000$. Near-optimal measures
for these particular Bessel values already fall under Zudilin's 1996
Theorem III, as documented in the manuscript and the
[Bessel audit](../notes/bessel-example-audit.md).

## Irrational roots and number-field arithmetic

Run `python examples/root_measure_checks.py` for the exact common-factor examples,
the degree-four characteristic polynomial over Q(i,√2), its independent
reconstruction from traces, and a denominator check for a nonmaximal order.
These checks use SymPy 1.14.
