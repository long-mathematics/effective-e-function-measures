# Resolution of the supplied Claude and Gemini reviews

December 2, 2026. The reviewed repository baseline was commit
`46f25a9a901f74bbd4e27d2a3cbcf003cb199cff`.

The user supplied two detailed AI-generated reviews. This note records
which claims were supported by the actual sources, which clarifications
were incorporated, and what remains outside the verification performed.
The reports and this response are internal mathematical review, not
external peer review or proof-assistant certification.

## Disposition of the reported issues

| Reported issue | Finding against the baseline | Action |
| --- | --- | --- |
| BRS bounds individual reduced fractions only, requiring an extra rank factor | Incorrect for the cited v4. BRS defines degree using one minimal common denominator and its cleared numerators. | Retain the valid chart bound; add the exact definition, page/equation citation, and derivative-degree calculation. |
| Multiplicity constant `c1` is effective only by citation | The external dependency is real and its computability is explicitly asserted by FRapprox, Theorem A plus Remark 1. | State a numbered effective-multiplicity interface and include that routine explicitly in the computation list. |
| Unstated pairing/fibre lemma | Valid request for a complete local statement and proof. | Add `lem:fibre-pairings`, including differential compatibility, initial-value duality, and the annihilator-fibre identity. |
| Rationality of `N_P` needs to be explicit | Valid clarification. | Type the auxiliary vector over `Q[z]` and identify `N_P` with its rational saturated cyclic closure. |
| Missing ceiling on the first branch of the final constant | The ceiling was already present in the baseline TeX. | Retain it and record the source check. |
| Missing factor `e` in the slope-contradiction inequality | The baseline already had `ee' kappa` on the left. | Show the intermediate multiplication by `e` explicitly. |
| Missing zero in `2^10000000` | The baseline TeX already had `10000000`. | Retain the correct exponent and record the source check. |
| Row/column transpose convention | Valid clarification. | Display `A=z^(-i0) B^t` and the compatible pairing equation. |
| Symbol collisions | Valid presentation concern. | Add a notation table and distinguish the main roles throughout the TeX. |
| Largest-rank choice versus the rank argument | Correct structural observation. | State that own-submodule maximality suffices for the rank argument; largest rank supplies the canonical choice for descent/computation. |

The three alleged source typos were not present in the reviewed commit.
They may reflect PDF extraction or a version mismatch; no cause is assumed.
The theorem statement, optimal exponent with epsilon, and displayed
all-height example constants are unchanged.

## 1. The BRS degree definition resolves the substantive disagreement

In [Bostan–Rivoal–Salvy v4](https://arxiv.org/pdf/1906.05529v4), printed
page 1 and Section 2 immediately after equation (5), printed page 5, a
monic operator is written

$$
M=\sum_{j=0}^{m}\frac{U_j(z)}{D_0(z)}\partial^j,
\qquad U_m=D_0,
$$

with one denominator of least degree. The degree used in Theorem 1 is

$$
\deg_z M=\max(\deg D_0,\deg U_0,\ldots,\deg U_{m-1}).
$$

This is exactly the simultaneous bound needed in our proof. In the two
examples supplied in the review, this degree is respectively 3 and 8,
rather than 1 and 5. Those examples correctly distinguish two notions of
degree, but the cited theorem uses the stronger, simultaneous notion.

With our notation `B_fac`, differentiating a coefficient `ell` times
gives denominator `D_0^(ell+1)` and numerator degree at most
`(ell+1) B_fac - ell`. The operator Leibniz rule then bounds the common
numerator/denominator degrees of `partial^k M` by `(k+1) B_fac`.
After the cyclic gauge of degree bound `g`, the polynomial Pluecker
coordinates have degree at most

$$
rg+\frac{r(r+1)}2B_{\mathrm{fac}}
\le dg+d^2B_{\mathrm{fac}}.
$$

There is no need for an additional factor of `d`. Primitive Pluecker
coordinates and normalization at the ordinary point remain essential.

## 2. The exact status of the multiplicity constant

**Subsequent extraction:** the paragraphs below record the resolution at
the time of this review. The implementation boundary they describe has
now been removed for the multiplicity subroutine: see the
[explicit proof audit](multiplicity-proof-audit.md) and
[executable routine](../multiplicity/constant.py). The new proof supplies
the actual formula and local-data algorithm, while still citing BCY's
published local-order estimate for the general irregular case.

The immediate external input is
[FRapprox v2, Section 3.1, Theorem A and Remark 1](https://arxiv.org/pdf/2312.12043v2).
The remark expressly asserts computability from the differential matrix;
effectivity is not inferred from qualitative dependence alone.

The new numbered lemma takes an exact rational matrix `A` and returns a
permissible integer `c_mult(A) >= 2`. The constant is uniform over later
polynomial vectors, their degrees, solution families, and zero-remainder
spaces. We invoke it once with the solution-column system matrix
`A=z^(-i0) B` in `y'=Ay` for the fixed computed module. This is the
transpose of the coefficient-column connection matrix used in Section 4.
Taking the source polynomial degree to be `M-1`, and replacing its
derivative index `k` by `k-1`, gives the exact zero-based inequalities
used in the structural proof. The rank conclusion retains `r-rho`.

The follow-up source-chain check covers the functional estimate in
[Fischler 2018, Section 3.1](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/caract.pdf),
the propagation through minors in
[Fischler–Rivoal, Section 5.3](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/pade_fns.pdf),
and the effective local estimates/cyclic-vector reduction in
[Bertrand–Chirskii–Yebbou, Theorem 1.2 and Section 3](https://www.numdam.org/item/AFST_2004_6_13_2_241_0.pdf).
The dependency ledger records their separate roles.

No extra input hypothesis supplying `c1` is required. The mathematical
algorithm composes an established effective subroutine with the other
steps. The repository does not implement that subroutine, extract a
complete numerical formula for its output, or re-prove every local
formal-classification estimate used by its sources. BCY's classical
constant is not numerically identified with the later generalized one.
This boundary is now explicit in the manuscript rather than left to the
reader to infer from the citation.

## 3. The pairing and rationality details now proved locally

The new lemma states

$$
Y(\mathscr D a)=z^{i_0}(Y(a))'.
$$

At the ordinary point, initial values identify the full pairing space
with the fibre dual. For any stable polynomial submodule, a pairing with
zero initial restriction satisfies an ordinary homogeneous system with
zero initial data, and therefore vanishes identically. This proves the
annihilator-fibre identity and supplies a numbered reference for each use.

For the auxiliary polynomial vector `p in Q[z]^r`, the generated module
is explicitly

$$
N_P=\operatorname{sat}_{\mathcal W}
\left(\mathcal T+\sum_{j\ge0}\mathbb Q[z]\mathscr D^jP\right).
$$

The span is finitely generated, rational, and stable. Pairing compatibility
and the double-annihilator property prove its equality with the earlier
definition. The quotient pairing spaces then give `rho=r-r(N_P)`.
The recurrence also explicitly proves
`Y(Q_k)=z^(k i0)(Y(P))^(k)`, identifying the fibre projections with the
derivative rows used in the forms package.

The rank argument requires only maximal slope among a module's own
nonzero admissible submodules. The largest-rank choice is used to obtain
a unique object for descent and computation. The resemblance to a
Harder–Narasimhan step is noted as an analogy; no additional filtration
theorem is asserted.

## 4. Notation changes

| Role | Current notation |
| --- | --- |
| Module derivation / numerical tolerance | Script `D` / `delta` |
| Hilbert function / coefficient height | `mathsf h(j)` / `H` |
| Polynomial basis / numerical constants | `mathcal C_i` / `C_0,C_1` |
| Connection / factor degree / chart degree | `B` / `B_fac` / `B_*` |
| Qualitative minimum-rank maximizer | `N_min` |
| Linear forms / target dimension / minor separation | Script `L_i` / `ell` / `ell_0` |
| Remainder rank / Euler's number | Italic `e` / upright `e=exp(1)` |

The row/column convention is now displayed explicitly: coefficient
columns have connection `partial + z^(-i0) B^t`; pairing rows satisfy
`b'=bA`. These are compatible because `(bv)'=b(partial+A)v`.

## 5. Executed checks and scope

`make examples` completed with Python 3.12.16 and no optimization flags.
All three generated JSON objects matched their recorded counterparts
after removing only `elapsed_seconds`. The example source programs and
recorded result files were not changed by this review response.

The closed exponential example retains its exact Hermite constants.
The selected tuple retains its determinant `46656` and finite bound
`|Lambda| H^(5/2) > 73/100` through height 1000. The moving-family program
retains all fourteen finite scans and both successful height-100 zeta
transfers. These executable checks do not claim to verify the general
module-selection algorithm or the separate all-height analytic proofs.

The new pairing proof, rational cyclic-closure argument, degree
calculation, effective-multiplicity interface, derivative indexing, and
notation changes received separate internal checks. The final PDF builds
to 40 pages with no LaTeX warnings, unresolved references, or overfull or
underfull boxes. Every rendered page was visually inspected. Relative
Markdown links and `git diff --check` also passed.
