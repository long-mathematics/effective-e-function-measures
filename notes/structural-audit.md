# Structural audit of the canonical maximal-slope replacement

## Scope and status

The new arguments are written in `paper/sections/structural.tex`. They apply to the concrete graded datum of CFR, for rational strict E-functions and a Q-linearly independent target tuple `(1, g_1(1), ..., g_n(1))`. The proof does not extrapolate from the two exponential examples.

The structural claims are proved. They are distinct from the algorithmic claim that all relevant differential submodules can be parameterized effectively in bounded degree. That claim belongs to the algorithm section and must have its own proof and source audit. Likewise, the extraction of all analytic and arithmetic constants belongs to the effectivity section.

## Lemmas and dependencies

- `lem:fibre-pairings`: the full pairing space is identified with the ordinary fibre dual. The differential compatibility `Y(D a) = z^i0 (Y(a))'` is stated and proved, where `D` denotes the manuscript's script derivation. On any stable polynomial submodule, zero initial values imply zero remainders by uniqueness for an ordinary linear system. This also proves the annihilator-fibre identity used throughout the argument.
- `lem:ordinary-fibre`: saturated differential submodules have exact sums and intersections in the fibre at the ordinary point 1. A polynomial sum must be saturated globally; it need not be globally saturated as written. Locally at 1, its torsion defect has a connection, and its annihilator would be a nonzero proper differentiation-stable ideal of a characteristic-zero DVR. Such an ideal does not exist.
- `lem:admissible-stable`: in the concrete CFR datum, optimizing over all saturated differential submodules is equivalent to optimizing over CFR's admissible annihilator class. The proof uses the complete fibre dual supplied by monomial evaluation pairings, the fibre lemma, and saturation. This identification must not be presumed for an arbitrary abstract frame without the complete-pairing hypothesis.
- `prop:canonical-maximal-slope`: rank is modular and remainder rank is submodular. Therefore sums of maximal-slope modules have maximal slope. A maximal-rank such module contains every other one and is unique.
- `cor:canonical-descent`: positivity of remainder rank over Qbar and Galois invariance require more than uniqueness. FRvalues Theorem 2 gives Qbar-linear independence of the rational E-value target and linear disjointness of the rational E-value field from Qbar. The fixed remainder-rank matrix has entries in that E-value field, so ranks are Galois invariant. The unique module descends to Q(z). This removes a rational-point selection problem; it does not itself supply an effective bounded parameterization.
- `lem:module-pade-package`: CFR's E-coordinate reduction, Siegel construction, analytic bounds, and denominator clearing work for any fixed rational admissible module. Their proofs use no global maximality. The lemma deliberately makes no derivative-rank assertion.
- `prop:maximal-slope-rank`: the original high-order slope argument forces the cyclic module `N_P` to have the same slope as the fixed module. The A2 rank argument then works with nonzero `rho`, using the same ambient system and its same multiplicity constant.
- `prop:slope-fibre`: for every rational admissible `A`, `r(A)/e(A) <= dim_Q V(A)`. This is proved using a local maximal-slope/minimal-rank submodule inside A, the auxiliary package, and the elementary determinant estimate. It does not use CFR's final linear-independence theorem.
- `prop:effective-forms-interface` (alias `cor:maximal-slope-forms`): if the fixed module is semistable in the stated slope sense and has slope greater than n, then the Siegel condition together with `K >= n(M-1)+c2+c1` produces integer rows of full target rank, with the original fixed-module height and error bounds. Here `c1` satisfies the unrestricted rank and integer-budget interfaces; the smaller optimized multiplicity constants are allowed. The quantitative proof does not require equality of cyclic and ambient slopes.

## Current quantitative rank transfer and retained qualitative argument

The earlier replacement retained CFR's high-order equality-of-slopes argument
and its original three numerical inequalities. That argument remains valid
and is retained for the qualitative slope-fibre proof. The sharper quantitative
interface now uses the following weaker requirements; the original route is
a historical sufficient baseline, not a requirement of the current algorithm.

1. Replace maximal slope followed by **minimal** rank with maximal slope followed by **maximal** rank for the module that the algorithm constructs.
2. Put `kappa=K-c2`, `r'=r(N_P)`, and `e'=e(N_P)`. The integer-budget estimate `e' kappa <= (M-1)r'+c1-1`, combined with `K >= n(M-1)+c2+c1`, excludes `r'/e' <= n`. Equality with the ambient slope is unnecessary.
3. Retain `rho = r-r'`; do not infer `rho = 0`. The original inference used the minimal-rank tie-break and is generally false for the new one; the `(1,e,e^2)` example exhibits the distinction.
4. Apply the unrestricted ordinary-point rank estimate to the **same fixed ambient differential system**. For `tau=Mr-e kappa >= 0`, maximality of the ambient slope and `e' <= e` give `Mr'-e' kappa <= (e'/e) tau <= tau`. No upper restriction on `tau` is needed.
5. Prove that the derivative rows span the entire `N_P` fibre. Membership follows from the derivative recursion and differential stability; the matching rank follows from A2. Saturation ensures specialization injects this fibre into the ambient one.
6. Apply the slope-fibre inequality to `N_P`. A slope strictly greater than n forces `V(N_P) = Q^(n+1)`.
7. The target rows consequently have full rank for **every** parameter triple satisfying the Siegel condition and the new rank threshold. No bound involving the auxiliary ambient rank `s`, and no appeal to the qualitative proper-target-subspace cutoff in CFR Lemma 7.2, is needed.

The order budget in step 2 concerns the integer lower bound `e' kappa`.
If an optimized constant uses the floor of a real order budget, this does not
assert the same rounded upper bound for an arbitrary real sum of orders.
The detailed threshold derivation is in
[the constant-threshold optimization audit](constant-threshold-optimization.md).

## Quantitative check in the slope-fibre proof

For a fixed local maximal-slope/minimal-rank module N_min, write `lambda = r/e`, `ell = dim V(N_min)`, and take `K = floor((lambda - 1/Q) M)` with Q fixed before M tends to infinity. Then the derivative budget is `L = e M/Q + O(1)`, and the CFR bounds give

```
log H <= (1 + e/Q + o(1)) M log M,
log E <= (1 - lambda + (e+1)/Q + o(1)) M log M.
```

Coordinate projection identifies the fixed rational space V(N_min) with Q^ell, preserving integrality and height. The restricted target functional is nonzero by Q-linear independence. The integer determinant estimate therefore gives a fixed positive lower bound for `E H^(ell-1)`. Its logarithmic leading coefficient is

```
ell - lambda + (e ell + 1)/Q.
```

If `lambda > ell`, a sufficiently large fixed Q makes this negative, a contradiction. The unknown choices and constants used in this qualitative contradiction are not inputs to the later algorithm. The output is a universal finite-dimensional inequality.

## Risks explicitly avoided

- Do not claim arbitrary polynomial sums preserve fibres after saturation without the ordinary-point argument.
- Do not optimize over algebraic-coefficient modules while using only Q-independence to establish positivity of e. FRvalues is needed for this extension.
- Do not invoke the slope-fibre inequality for an arbitrary abstract frame: its proof uses the rational-E-function Padé package and rational beta-fibre map of the concrete CFR datum.
- Do not apply a new zero-estimate constant to the changing modules `N_P`. All A2 applications in the modified package use the one fixed ambient matrix B.
- Do not identify the span of derivative rows merely from a lower rank bound. Their membership in the `N_P` fibre and saturation of the inclusion are also required.
- Do not claim the largest maximal-slope module is algorithmically available merely because it is unique. An effective finite parameterization and exact rank-stratum computation remain necessary.
- Do not silently infer certified E2/E3 majorants from finite numerical coefficient checks. The input model and their effective propagation must be specified in the effectivity section.

## Source checks

The follow-up revision makes `N_P` explicitly equal to the rational
saturated cyclic closure of `T` and all derivation iterates of `P`.
The input vector is expressly in `Q[z]^r`. The zero-remainder dimension
is obtained from quotient pairing spaces, and the derivative recursion
is connected explicitly to the projected derivative rows at one.
The canonical largest-rank choice is needed for uniqueness, descent,
and computation. The rank propositions use only maximal slope among
the selected module's own nonzero submodules. The Harder–Narasimhan
comparison is an analogy, not a claimed filtration theorem.

The arguments were rechecked directly against CFR Sections 3--7, in particular Proposition 3.8, Lemmas 4.2--4.3, Lemma 5.1, Proposition 5.4, Lemmas 5.5--5.6, Proposition 6.4, and Lemma 7.1. The use of local instead of global maximality is valid because the only slope comparison in Proposition 3.8 is with `N_P`, which is contained in the chosen module. The subsequent coordinate reduction and bounds do not use maximality.

No repository other than this new project was changed. No remote publication or messages to external people were performed by this agent.
