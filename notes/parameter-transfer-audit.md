# Parameter dependence and gamma–zeta transfer audit

> **Update of December 7.** The [new proof](normalized-polyexponentials.md)
> settles the fixed-argument independence question and gives a smaller
> system. The reproduction notes below describe the December 2 snapshot.

December 2, 2026. This addendum responds to the request to retain dependence
on rational rescaling, arithmetic certificates, selected versus ambient
dimension, derivative order, polynomial degree, and the exponent margin.
Its arguments are in Section 7 of the manuscript. This remains an
AI-assisted internal mathematical audit; no external peer review or formal
verification is asserted.

## Three distinct conclusions

1. **Uniform computability:** the theorem supplies one terminating procedure
   for every valid certified input. A uniformly certified rational family
   therefore has one algorithm taking its parameter and epsilon as inputs.
2. **Explicit parameter accounting:** the manuscript now records formulas
   for elementary operations and a computed chain of dependencies ending
   in a dyadic constant `2^(-B(input,epsilon))`.
3. **A quantitative family rate:** a proved bound on `B(T,epsilon)` as `T`
   grows, strong enough for a specified application, is an additional
   conclusion. It is not established by either of the first two.

The new executable program computes finite-box minima and tail comparisons.
It does not implement the general all-height algorithm, evaluate its
constant, or estimate the growth of that constant from samples.

## Input transformations checked

For certified coefficient/denominator bounds `(C,D)` and reduced rational
`T=p/q`, the rescaling `F(Tz)` has safe bounds

$$
C_T=C\max(1,\lceil|T|\rceil),\qquad D_T=Dq.
$$

The differential system changes from `A(z)` to `T A(Tz)`. An integer
scalar operator of order `r`, polynomial degree `d`, and coefficient
height `H_L` can be rescaled with height at most
`H_L max(|p|,q)^(r+d)`. The audit separately checks derivatives before and
after rescaling, including their chain-rule factor; polynomial
multipliers; simultaneous denominators for products; and the rational
basis changes needed for polynomial measures.

The selected dimension determines the exponent. The ambient differential
rank determines part of the auxiliary size and constant. These dimensions
are not interchangeable, especially after nonlinear normalization.

## A further explicit degree bound

Let `k` be the containing system rank, `n+1` the number of selected
independent values, `v=nk`, and `eta_H=delta/n`. The first auxiliary degree
with

$$
H(D-1)\ge(1-\eta_H)H(D)
$$

occurs by

$$
D_{\max}=\left\lceil\frac{8(v+1)^2}{\eta_H^2}\right\rceil.
$$

The proof uses `1 <= H(j) <= (j+1)^v`: if every preceding ratio failed,
the Hilbert function would grow exponentially faster than that bound.
All inequalities in the displayed cap were independently rederived.

For the proposed family, `n=2,k=7`, so
`D <= ceil(7200/delta^2)`, independently of `T`. At epsilon `1/2`, the
manuscript's current default `delta=1/38` gives the coarse cap
`10,396,800`. The earlier admissible choice `delta=1/29` gave
`6,055,200`; it is retained here as a historical comparison, not the
current default. These are finite bounds, not efficient recommended degrees.
The Hilbert tolerance `eta_H` is distinct from the independent endgame
step margin `eta`.

Thus the degree search need not be listed as an uncontrolled source of
parameter growth. The heights of quotient bases, module coordinates,
value-relation data, and nonzero minors still require quantitative
analysis. The certified separation of the chosen minor is particularly
important because its reciprocal enters the analytic norms.

## The proposed raw family is fully admissible

Fix

$$
\mathcal E_s(z)=\sum_{n\ge1}\frac{z^n}{n!n^s},\qquad
\mathcal E_0(z)=e^z-1.
$$

The packet `(1,exp(-Tz),E_1(-Tz),...,E_5(-Tz))` satisfies the explicit
rank-seven system in the manuscript and needs no desingularization.
Its residue at zero is nilpotent. At positive integer `T`, simultaneous
certificates are

$$
C=T,\qquad D=4^5=1024.
$$

For reduced rational `T=a/b`, use `C=max(1,ceil|T|)`, `D=1024b`.
The denominator proof includes an elementary proof of
`lcm(1,...,N) <= 4^N`.

The full packet is functionally independent over `C(z)`: comparing
divided-power coefficients in a polynomial relation produces a rational
function of the coefficient index, whose poles successively eliminate
all coefficients of the polyexponentials. Beukers' linear lifting theorem
then gives value independence at every nonzero algebraic evaluation point.
For rational `T`, the main theorem therefore provides a single algorithm
returning `c(T,epsilon)>0` for the selected triple with exponent
`2+epsilon`, although its differential closure has rank seven.

## Exact gamma identity and the height factor

The generating function proves, for `T>0`,

```math
\mathcal E_r(-T)
=-[u^r](T^u\Gamma(1-u))+R_r(T),\qquad
R_r(T)=\frac{(-1)^r}{r!}\int_T^\infty e^{-t}\log(t/T)^r\,dt.
```

In particular `|R_r(T)| <= exp(-T) T^(-r)`. The gamma coefficient
expansion is checked against [NIST DLMF 5.7.3](https://dlmf.nist.gov/5.7.E3).
The formulas for orders three and five were independently expanded; the
order-five coefficient of `pi^4(log T+gamma_E)` is `1/160`.

A raw lower bound `c(T) H^(-2-epsilon)` transfers with at least half its
size when

$$
2H^{3+\varepsilon}e^{-T}(T^{-3}+T^{-5})\le c(T).
$$

The extra power of `H` is necessary for this uniform triangle-inequality
comparison. The resulting target still contains logarithms, Euler's
constant, and mixed zeta terms. It is not yet a linear form in
`1,zeta(3),zeta(5)`.

## A rational normalization that retains the zeta constants

Define the finite polynomial

$$
K_r(X)=[u^r]\log\left(1+\sum_{j=1}^rX_j u^j\right),\qquad
\mathcal Z_r(z)=rK_r(-\mathcal E_1(z),\ldots,-\mathcal E_r(z)).
$$

The logarithm here is formal coefficient extraction. Each `Z_r` is a
rational E-function. The manuscript gives the complete `K_3,K_5`
polynomials and proves

$$
|\mathcal Z_3(-T)-\zeta(3)|+|\mathcal Z_5(-T)-\zeta(5)|
\le \Delta(T)
=\bigl(36(\log T+5)^2+400(\log T+5)^4\bigr)\frac{e^{-T}}T.
$$

For integer `T`, the normalized pair has certificates
`C=max(31,5T)`, `D=1024`. The latter follows from weighted degree, not
from treating every product as five factors with denominator bound 1024.
The original containing symmetric power has 462 coordinates.
The [December 7 argument](normalized-polyexponentials.md) proves
independence before specialization, applies Siegel–Shidlovskii to the
full system with no finite pole outside zero, and constructs an explicit
18-function system for the normalized pair. Thus independence holds at
every nonzero algebraic argument. The fixed-argument measure still
requires its own constant, distinct from the raw triple's.

If a normalized constant `c_norm(T)` is available, a sufficient half-bound
condition is `2 H^(3+epsilon) Delta(T) <= c_norm(T)`. For this comparison
to cover arbitrary heights, the ratio `c_norm(T)/Delta(T)` must be
unbounded along admissible parameters. Pointwise computability supplies
no such rate. If an integer relation of height `H_*` among the limiting
constants existed, every such constant would necessarily satisfy

$$
c_{\rm norm}(T)\le H_*^{3+\varepsilon}\Delta(T).
$$

Therefore proving the required unboundedness would already exclude all
those relations. This is additional arithmetic work, not merely a
consequence of writing the finite E-value theorem effectively.

The current generic threshold also explains why a crude envelope may be
insufficient. It uses the separate exact comparisons
`M^sigma_H >= G_H` and `M^sigma_E >= G_E`, together with the linear cutoff,
followed by a loss of size roughly `M_* log M_*` in the logarithm of the
reciprocal constant. Even with fixed positive margins, linear upper bounds
for `log G_H(T)` and `log G_E(T)` would allow an exponential threshold in
`T`; they would not by themselves give the rate needed to dominate an
`exp(-T)` tail. The earlier common bound `G^ceil(8/delta)` is retained only
as a baseline comparison in the threshold audit and executable certificates.
These observations concern the guaranteed output of this construction,
not an upper limit on the best possible constant. See
[the threshold optimization audit](constant-threshold-optimization.md)
for the current formulas and their exact verification.

## Computations and independent checks

The new program [polyexponential_family.py](../examples/polyexponential_family.py)
was executed for `T=1,2,4,8,16,32,64`, height bound 100, and 70 decimal
places of fixed-point resolution. Every certificate decision uses exact
fractions or integers. All 14 raw/normalized scans passed, each covering
8,120,600 nonzero integer triples by an exact nearest-integer reduction.
The full outputs are in
[polyexponential_family_results.json](../examples/polyexponential_family_results.json).

An independent calculation used direct 200-term rational sums, computed
the cumulants by a different recurrence, and enumerated all 3374 nonzero
triples at height at most 7 for `T=1,4,32`. All six raw/normalized minima
and uniqueness checks agreed. Independent 125-digit evaluations from the
gamma integral also lie within the stored intervals at `T=32,64`; these
are numerical sanity checks, whereas the certificates use rational bounds.

The raw gamma-polynomial comparison succeeds at `T=8,16,32,64` in the
height-100 box. The normalized zeta comparison succeeds at `T=32,64`.
For the latter, subtracting 100 times the rigorous pair-tail bound from
the normalized absolute minimum yields certified lower bounds exceeding
`0.0000271490881394` and `0.0000273075327545`, respectively. In particular,

$$
|h_0+h_1\zeta(3)+h_2\zeta(5)|>27/10^6
\quad(0<\max_i|h_i|\le100).
$$

This finite statement requires no unproved independence assumption for
the normalized E-values and makes no assertion for larger heights. The
finite scaled minima in the manuscript are not estimates of the general
all-height constants or their growth.

## Review status

The arithmetic transformations, degree cap, dyadic encoding, raw-family
independence argument, gamma identities, normalized tails, and finite
program each received a separate internal check. This adds explicit
dependency tracking and a verified finite application while leaving the
unproved all-height transfer rate visible.

## Reproduction and document verification

`make examples` completed successfully after the final edits. All three
generated JSON objects matched their recorded counterparts after removing
only `elapsed_seconds`, including the new exact comparisons with `27/10^6`.
The manuscript was rebuilt through three LaTeX passes. The resulting PDF
has 38 pages, no unresolved references, and no LaTeX warning or box-overflow
messages. All 38 rendered pages were inspected for layout. Relative
documentation links and the staged whitespace checks passed.
