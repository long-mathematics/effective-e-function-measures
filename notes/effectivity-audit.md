# Effectivity audit and scope

## Intended conclusion

The manuscript aims to give a terminating procedure which, from certified strict rational E-functions g1, …, gn with 1, g1(1), …, gn(1) rationally independent and a positive rational epsilon, returns a positive rational constant c such that

```math
 |h_0+h_1g_1(1)+\cdots+h_ng_n(1)|\geq
 c\max_i|h_i|^{-n-\varepsilon}
```

for every nonzero integer vector h. The output is an a priori all-height measure. It is not a finite numerical search certificate or a complexity claim.

## Input qualification

The input includes an annihilating differential equation, enough rational initial coefficients, and explicit proved exponential bounds for the divided-power coefficients and their common denominators. Equivalently, it may include the desingularized rational system in CFR input (A1), together with these bounds.

The conventional E-function input for qualitative relation algorithms includes a promise of E-function membership. The current proof does **not** prove that its needed arithmetic constants can be recovered from that promise alone. This distinction is part of the theorem statement, rather than an unmentioned implementation issue.

The entire-division lemma in the effectivity section propagates supplied arithmetic bounds through the effective Beukers gauge. The gauge therefore creates no additional arithmetic oracle.

## The new structural work

The following steps are additional to the cited CFR proof and require the proofs in this manuscript:

1. A unique maximal-rank member of the maximal-slope class exists by the sum/intersection argument.
2. Bounded rational-function charts cover all algebraic differential submodules; their defining stability equations and fiber rank conditions are effective.
3. Finite E-value relation data, combined with rational E-value linear disjointness, define the relevant rank strata over Q on algebraic parameter points.
4. Uniqueness gives rational descent of the selected maximal-rank module. One must descend the module, not an arbitrary redundant tuple of chart parameters.
5. The target-fiber estimate bounds a rational module's slope by the rational dimension of its coefficient image at one.
6. In the modified zero estimate, the generated submodule may have positive codimension. The same ambient multiplicity theorem gives rank r − rho, and saturation identifies the resulting fiber. The target-fiber estimate yields full rank in the selected target coordinates.

The smallest-rank maximal-slope module used by CFR is not assumed computable. The maximal-rank choice is not claimed to be identical to it. The proof must use the modified rank argument.

## Why the finite chart construction is enough

An adjoint-orbit relation space in fixed homogeneous degree is the largest differential submodule whose ordinary fiber at one lies in the kernel of evaluation at the specified rational point. This is a finite-dimensional computation once submodule degrees are bounded. The same observation computes the common kernel T.

It is unnecessary to compute an infinite-degree ideal or the entire differential Galois group. The search in the homogeneous degree terminates by the slow-growth lemma. A known termination proof is sufficient for an algorithm; a separate universal degree bound on the stopping index is not required for the claimed effectivity. The subsequent parameter section nevertheless supplies such a bound, as recorded in [the parameter audit](parameter-transfer-audit.md).

Polynomial lattices are saturated before fiber evaluation. Clearing denominators of an arbitrary basis without saturation could multiply a basis vector by z − 1 and lose the correct fiber. The ordinary point and the injectivity of the saturated fiber are used explicitly.

## Rank conditions and coefficient fields

The restriction rank e(N) is the rank at one of an explicit matrix whose entries are rational polynomial combinations of the fixed rational E-values. For fixed degree there are finitely many value monomials. The algorithm computes their rational linear relations once.

FRvalues implies that a rational basis of their span stays linearly independent over the algebraic numbers. Consequently a minor vanishes at algebraic module parameters exactly when each of its rational coefficient polynomials vanishes. These conditions need not describe the rank locus at arbitrary complex module parameters, and no such assertion is used.

The algebraic algorithms work over the algebraic numbers and use finite constructible-set emptiness decisions. Enumerating rational candidate modules alone would not certify that a larger slope is impossible.

## Constants after the module is computed

The effectivity section gives the following replacements for existential constants:

- **Multiplicity constant c1:** `multiplicity/optimized.py` returns a certified improvement of the retained baseline `max(2,1+qR+C+(d+kappa+1)q(q-1)/2)`. It retains denominator orders and the signed trace residue, uses exact residue spectra at simple poles, and improves the inverse-gauge estimate at regular singularities displayed with higher poles. Explicit diagonal irregular systems have a direct shortcut; the general BCY fallback remains. The [baseline proof audit](multiplicity-proof-audit.md) and [optimization audit](multiplicity-optimization-audit.md) include the full zero-remainder space and the integer-budget rounding needed downstream. These routines replace the earlier implementation dependency on FRapprox, Theorem A plus Remark 1.
- **Reduction minor:** exact E-value relations determine a nonzero minor at one; all its Taylor coefficients and arithmetic bounds are computable.
- **Order loss c2:** a cyclic scalar regular-singular equation and its indicial polynomial bound all adjoint orders at zero. The order of the reduction minor is found by a terminating Taylor search.
- **Nonvanishing radius:** certified approximation gives a positive rational lower bound at one; an explicit derivative majorant gives a rational disk on which the same minor stays away from zero.
- **Analytic norms:** the normalized adjoint equation at one, Gronwall's inequality, finite polynomial evaluations, and E-series majorants give rational upper bounds. No transcendental connection matrix or chosen basis of pairings is needed.
- **Arithmetic denominators:** exact common denominators of finite rational matrices and the factorial denominator of the auxiliary polynomial.
- **Auxiliary polynomial:** a finite integer linear system with an explicit coefficient bound and Siegel search box.
- **Threshold:** the smaller rank condition `K >= n(M-1)+c2+c1` and separate positive coefficient/error absorption margins give an exact integer threshold M1 valid for every later parameter. The implemented numerical routine checks the least rational-power boundaries; it does not infer a tail estimate from finitely many samples.
- **Final constant:** independent successive-parameter slack, sharper integer cofactor bounds, and the ceiling on the whole product `M_star*b` improve the rational determinant bound. Both the growing-parameter and boundary cases are covered. There are no unexamined small heights.

The qualitative proof of the slope–target-fiber estimate uses an auxiliary locally chosen minimal-rank module. Its existence is sufficient for that structural inequality: none of its bases or constants is passed into the numerical algorithm. This is not an ineffective constant hidden in the output.

The computation list in the proposition on effective constants explicitly
includes the implemented multiplicity routine alongside finite algebra and
certified approximation. The earlier source-chain check remains recorded
in [the review resolution](review-resolution-2026-12-02.md); its
implementation boundary is superseded by the explicit extraction.
The theorem does not add a supplied-multiplicity-constant hypothesis.

The [threshold routine](../quantitative/README.md) implements the numerical
stage from already certified fixed-module bounds. Its four checked packets
are conditional numerical experiments, not computations of upstream Bessel
or polyexponential constants. The separate
[selected-exponential optimization](selected-exponential-optimization.md)
does give a stronger concrete all-height constant, by a direct construction.

## What must not be claimed

- CFR's original Lean verification does not verify this repository's new structural or effective arguments.
- The general proof is not independently peer reviewed merely because its component arguments have been cross-checked during development.
- A small exact Padé example or a finite height scan does not establish the general algorithm or its all-height conclusion.
- In-principle effectivity does not imply that the constants are numerically useful or that every cited algorithm has a readily available implementation.
- The current theorem is stated for strict rational E-data. Algebraic coefficient fields and arbitrary algebraic evaluation points require their own explicit descent and height accounting. A uniformly certified rational family already has one uniform terminating algorithm; an asymptotic envelope or a useful uniform constant across that family is an additional quantitative claim. The parameter section makes this distinction explicit.
- An effective E-value lower bound alone does not make an asymptotic moment theorem effective: explicit remainder constants and a verified nonzero limiting coefficient are also needed.

## Repository scope

The general differential-module and E-value result belongs in this focused repository. The exponential-integral-theorem project can supply explicit input systems and applications without becoming the home of the general computation theorem. Cross-references should state the precise arithmetic input and independence assumptions used in each application.

## Status of this audit

The effectivity section is a written mathematical proof using the external results listed in `dependencies.md`. Its elementary constant propagation and all-height endgame are written out explicitly. The conclusion depends on the structural and bounded-module results proved in the other manuscript sections. The repository should retain the distinction between this written proof, implementations of particular computations, and any future formal proof.
