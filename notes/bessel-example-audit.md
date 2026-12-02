# Selected Bessel values: applicability and finite certificates

December 2, 2026. This example follows the review-resolution commit
`453f4a1d8cb10f6e3c30cba5be3904c973e67e83`.

The chosen tuple is `(1,J_0(1),J_0(2))`, with coefficient height
`H=max(|h_0|,|h_1|,|h_2|)` and linear form
`Lambda=h_0+h_1 J_0(1)+h_2 J_0(2)`.

## Why this is a different test

The functions are classical Bessel functions. The three selected functions
`1,J_0(z),J_0(2z)` have differential closure of exact rank five, so this
example exercises selection of a smaller tuple in a non-elementary
differential system. The selected-value exponent is `2+epsilon`; applying
the measure to the whole five-value system gives `4+epsilon`.

The manuscript proves that all hypotheses of its effectiveness theorem
hold. The finite computation separately returns exact rational enclosures
and a certified constant over its specified height box. The subsequent
[multiplicity extraction](multiplicity-proof-audit.md) computed
`c_mult=26` for the rank-five base system displayed below. The
[optimized routine](multiplicity-optimization-audit.md) improves this to
`c_mult=11` by its simple-pole spectral bound. The
canonical-module computation, the multiplicity constant for its resulting
system, and the final all-height Diophantine constant remain uncomputed
for this Bessel input.

## Certified arithmetic input

Use the basis
`f=(1,u,u',v,v')`, where `u(z)=J_0(z)` and `v(z)=J_0(2z)`.
It satisfies `z f'=S(z)f`, with

```text
S(z) = [[0,  0,  0,    0,  0],
        [0,  0,  z,    0,  0],
        [0, -z, -1,    0,  0],
        [0,  0,  0,    0,  z],
        [0,  0,  0, -4*z, -1]].
```

The only finite singularity is zero, where the system is regular singular.
Evaluation at one is ordinary. Exact power-series data specify the
holomorphic solution with `f(0)=(1,1,0,1,0)`.

Write `u(z)=sum a_n z^n/n!`. Its coefficients are
`a_(2m)=(-1)^m binomial(2m,m)/4^m`, `a_(2m+1)=0`.
The five divided-power coefficient sequences are

```text
1_(n=0), a_n, a_(n+1), 2^n a_n, 2^(n+1) a_(n+1).
```

Every coefficient at index `n` has modulus at most `2^(n+1)`, and the
single integer `2^(N+1)` clears every coefficient of every sequence
through index `N`. The simultaneous certificate is therefore `C=D=2`.

## Independence proof checked

The written proof is in
[bessel-example.tex](../paper/sections/bessel-example.tex). Clear denominators
in a proposed rational-function relation and switch temporarily to
`1,f_1,theta f_1,f_2,theta f_2`, where `f_a(z)=J_0(a z)` and
`theta=z d/dz`. Separate even and odd polynomial coefficients.

After dividing the coefficient of the appropriate parity by the
scale-one Bessel coefficient, the relation becomes
`A(n)+4^n B(n)=0` for all sufficiently large integers `n`.
Here `A,B` are polynomials, so both vanish. Within each scale block, the
shifted coefficients are constant multiples of
`(n falling k)^2` and `2(n-k)(n falling k)^2`, of respective degrees
`2k` and `2k+1`. Their degrees are pairwise distinct. Thus every
coefficient of the proposed relation vanishes.

This proves functional linear independence over `C(z)`. The change from
ordinary derivatives to `theta` is an invertible rational diagonal gauge
and equals the identity at one. Beukers, Corollary 1.4, then proves linear
independence of all five values over the algebraic numbers. Differentiating
the selected functions produces the two missing coordinates, so the
containing rank five is minimal.

Separate internal checks covered the coefficient calculation, both
parities, simultaneous denominators, the ordinary-point hypothesis, and
the use of the main theorem. This is not external peer review or formal
verification.

## Classical comparison

Zudilin's 1996 Theorem III already applies to these Bessel values, with
one order parameter `lambda=0`, arguments `1,2`, and polynomial degree
one. Its lower bound implies exponent `2+epsilon` beyond a threshold
depending on its constants. This example is a classical benchmark for
our framework; it makes no new independence or first sharp-measure claim.
We have not extracted numerical constants from Zudilin's proof.

Primary sources and their exact uses are listed in the
[dependency ledger](dependencies.md#bessel-example-and-classical-comparison).

## Exact finite result

The [program](../examples/bessel_selected_values.py) and its
[recorded output](../examples/bessel_selected_values_results.json) certify

$$
|\Lambda(h)|H(h)^{5/2}>\frac{10911}{10^6}
\qquad(1\le H(h)\le1000).
$$

For each prefix bound 10, 100, and 1000, the exact scaled minimum is
`1-J_0(1)-J_0(2)`, uniquely attained up to sign by `(-1,1,1)`.
It is approximately `0.0109115343007977804984550192474`.
The absolute minimizers are respectively `(5,-8,5)`, `(-60,67,39)`,
and `(366,-684,703)`.

The certificate uses exact alternating-series intervals, outward rounding
to denominator `10^70`, and integer comparison of `|Lambda|^2 H^5`.
There are `2,002,000` nearest-integer decisions with no ambiguities.
Thirteen height-one sign classes are checked separately; the resulting
union contains `2,002,009` distinct candidates and covers all
`8,012,006,000` nonzero triples in the cube.

The independent check enumerates every one of the `9,260` nonzero triples
of height at most ten, with no sign or nearest-integer reduction. It
uses direct factorial summation and tighter series enclosures, and
recovers the different absolute/scaled minimizers and uniqueness.
The small-box check therefore exercises both objectives with different
witnesses.

Internal code review checked the alternating remainder, interval signs,
strict nearest-integer conditions, height coverage, candidate counts,
streaming uniqueness certificate, exact square-root brackets, and the
independent enumeration. The stored JSON explicitly labels squared
scaled intervals and explicitly states that no all-height constant or
general effectivity algorithm was computed.

## Checks at the Bessel-example checkpoint

The following checks describe commit `8565572`, before the multiplicity
extraction. Current multiplicity and document checks are recorded in
[the baseline implementation audit](multiplicity-implementation-audit.md)
and [optimization audit](multiplicity-optimization-audit.md).

The complete `make examples` target passed under Python 3.12.16. Fresh
outputs for all four programs matched the four recorded JSON certificates
exactly after removing only the top-level `elapsed_seconds` field.
The separate read-only audit of the new program found no substantive issue
in the finite certificate; it did not claim to verify an implementation
of the general all-height algorithm.

The updated manuscript built to 43 pages with no undefined references,
LaTeX warnings, or overfull or underfull boxes. Every rendered page was
visually inspected. All 25 relative links in the two README files, this
audit note, and the dependency ledger resolved, and `git diff --check`
passed.
