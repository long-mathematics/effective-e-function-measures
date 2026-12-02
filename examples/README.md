# Exact exponential examples

These programs reproduce exact arithmetic certificates for two different tuples:

| Program | Tuple | What the computation checks |
|---|---|---|
| `effective_e_triple.py` | $(1,e,e^2)$ | Constants in an all-height Hermite integral proof, a finite structural rank example, and an independent finite height scan. |
| `partial_e_triple_finite_scan.py` | $(1,e+e^2,e^3)$ | A finite height certificate, one exact Padé example, and arithmetic associated with separately proved analytic estimates. |

The mathematical proofs are in [the manuscript's examples section](../paper/sections/examples.tex). The general effectivity theorem also uses the structural, algebraic, and quantitative arguments in the other manuscript sections. Neither program implements the general submodule-selection algorithm or provides a formal verification of that theorem.

## Requirements and commands

Use Python 3.11 or later. Both programs use only the Python standard library; no third-party package, SymPy, numerical mathematics library, or network connection is required. The verification recorded below used Python 3.12.16.

Run these commands from this `examples` directory to regenerate the recorded JSON files:

```bash
python3 effective_e_triple.py --height 1000 --output effective_e_triple_results.json
python3 partial_e_triple_finite_scan.py --prefixes 10 100 1000 --taylor-order 35 --output partial_e_triple_finite_scan_results.json
```

For the first program, `--height 1000` automatically includes prefix summaries at 10, 100, and 1000. The second program takes those prefixes explicitly. Both print a compact summary and write the complete certificate to the requested JSON file.

Run without Python's `-O` or `-OO` options: the certificates use assertions. A successful run exits with code zero. Insufficient precision or a failed certificate raises an exception; the code does not silently accept an unresolved sign or nearest-integer decision.

To reproduce the checks without replacing the recorded JSON, use temporary output files:

```bash
python3 effective_e_triple.py --height 1000 --output /tmp/effective_e_triple_recheck.json
python3 partial_e_triple_finite_scan.py --prefixes 10 100 1000 --taylor-order 35 --output /tmp/partial_e_triple_finite_scan_recheck.json
```

The only nondeterministic JSON field is the top-level `elapsed_seconds`. The following comparison ignores precisely that field and checks every other value, including all exact integer endpoints:

```python
import json
from pathlib import Path

pairs = [
    ("effective_e_triple_results.json", "/tmp/effective_e_triple_recheck.json"),
    ("partial_e_triple_finite_scan_results.json", "/tmp/partial_e_triple_finite_scan_recheck.json"),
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
\operatorname{diag}(-4,-3,-2,-5,-4,-3).
$$

The vector $(3+z,4z,z-3,0,0,0)$ has a Padé remainder of exact order 5, with first nonzero Taylor coefficient $1/30$. Its first three projected derivative rows at one are

$$
\begin{pmatrix}
4&4&-2\\
-15&-8&5\\
56&12&-12
\end{pmatrix},
\qquad \det=8.
$$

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
<e<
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

$$
|e^3-2e^2-2e|\,2^{5/2}
\approx0.730520113949545080418752867730064434.
$$

The exact JSON numerators and denominators certify the value's strict separation from $73/100$ and from the other candidates. Decimal strings in this second program are rounded presentation approximations; only the exact rational endpoints drive its decisions.

### Exact finite Padé example

The program verifies the polynomials

$$
\begin{aligned}
A&=(12z+32,\;3z+11,\;3z+5),\\
B&=(27z-27,\;27z+27),\\
C&=(3z-5,\;3z-11,\;12z-32),
\end{aligned}
$$

with $B_0=B_3=0$, in

$$
R_j=A_j+e^zB_j+e^{2z}B_{j-1}+e^{3z}C_j,
\qquad j=1,2,3.
$$

Their exact vanishing orders are $(5,7,5)$, and the first nonzero Taylor coefficients are $(9/10,3/140,9/10)$. The first three coefficient jets at one are

$$
\begin{pmatrix}
66&54&-30\\
-78&0&6\\
118&0&2
\end{pmatrix},
\qquad \det=46656.
$$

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

The written proof of that all-height selected-tuple bound is now in the manuscript, Proposition `prop:partial-example`, in [examples.tex](../paper/sections/examples.tex). The metadata's reference to estimates established separately in chat records its provenance; it is not a substitute for the mathematical proof. In particular, the much larger constant $73/100$ is asserted only through height 1000.

## Reproduction record

Both documented temporary-output commands were executed on December 2, 2026, with Python 3.12.16 and exited with code zero. The resulting JSON objects were compared with the recorded files after removing only `elapsed_seconds`.

| Recorded output | Comparison | Observed program runtime |
|---|---|---:|
| `effective_e_triple_results.json` | Exact match except runtime | 2.035 seconds |
| `partial_e_triple_finite_scan_results.json` | Exact match except runtime | 2.635 seconds |

These times describe the verification run and are not performance guarantees. No certificate values or source programs were changed by the reproduction check.
