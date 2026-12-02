# Primary dependencies and exact uses

This ledger records the external mathematical inputs to the proposed effective refinement. Locations refer to the linked preprints unless a publication is explicitly identified. The present manuscript's new structural lemmas and algorithms are not covered by the formal verification reported in CFR.

## CFR

G. V. Chudnovsky, S. Fischler and T. Rivoal, Hexagon preprint 2612.00136v1.

- Paper: <https://hexagonmath.org/2612.00136v1>
- PDF: <https://hexagonmath.org/pdf/2612.00136v1>
- Theorem 1 is the qualitative optimal-exponent result for partial tuples of rational E-values.
- Section 2.4, input (A1), and Appendix A.3 describe the rational system, normalized adjoint fundamental matrix, and regular singularity at zero.
- Section 2.5, input (A2), and Appendix A.2 identify the multiplicity estimate used in the proof.
- Lemma 3.7 describes fibers, quotient systems, and the dimension of the space of zero remainders.
- Proposition 3.8 is the original maximal-slope, minimal-rank zero estimate. Step 1 forces equality of slopes and then uses minimal rank to force zero nullity; Step 2 applies (A2)(ii). The present manuscript replaces the zero-nullity conclusion by the slope–target-fiber estimate and retains nonzero nullity in (A2)(ii).
- Lemma 4.4 and Proposition 4.5 supply slow Hilbert growth and a slope approaching the number of selected coordinates.
- Lemma 5.1 gives the explicit polynomial quotient-coordinate functions chi; this is the source of the matrix whose value at one determines e(N).
- Proposition 5.4 gives the minor/adjugate identity used to reduce to e auxiliary remainders.
- Lemma 5.5 supplies a numerical Siegel bound and a factorial remainder bound.
- Lemma 5.6 and Proposition 6.4 contain the analytic and denominator constants. The effectivity section replaces their compactness arguments by computable norms.
- Lemmas 7.3–7.4 and Section 8 are the numerical and determinant endgame. The effectivity section gives explicit integer thresholds and a rational constant covering the least-parameter boundary case.
- The end of Section 8 explicitly identifies the non-explicit choice of N* as the reason its stated constant is ineffective.

The advertised Lean verification is a deduction from the two quoted inputs (A1) and (A2). It does not verify the new canonical-module computation, rational descent, modified rank argument, or quantitative algorithms in this repository.

## FRapprox

S. Fischler and T. Rivoal, *Rational approximations to values of E-functions*.

- Version used: arXiv v2, revised July 10, 2025; PDF dated July 14, 2025.
- PDF: <https://arxiv.org/pdf/2312.12043v2>
- Section 2.2, Proposition 2, printed pp. 7–8: Beukers desingularization retaining the coefficient field, the function 1, and regular singularity at zero. Its input vector starts with 1 and is linearly independent over C(z). The proof uses finitely many field-linear combinations and divisions by minimal polynomials of nonzero apparent singularities.
- Section 3.1, Theorem A, printed p. 9: a multiplicity/rank estimate allowing a nonzero zero-remainder space, with rank q − rho. It requires C-linear independence of the remainders, their Nilsson property at zero, and an ordinary nonzero evaluation point for the rank conclusion.
- Section 3.1, Remark 1, printed p. 9: c1 is effectively computable from the differential matrix, by the cited multiplicity proof and Bertrand–Chirskii–Yebbou's explicit estimates.
- Section 4.5, Proposition 4 and Remark 4, printed p. 21: the Nilsson order-loss constant is effective. Our manuscript instead computes it using a cyclic scalar equation, its indicial polynomial, and the inverse gauge.
- Introduction, printed p. 5: all intermediate constants are declared effective; the specific results above justify our uses.

Theorem A applies to the computed ambient system in the maximal-slope module. No constant depending on the particular auxiliary polynomial or its generated submodule is needed.

## FRvalues

S. Fischler and T. Rivoal, *Values of E-functions are not Liouville numbers*, Journal de l'École polytechnique 11 (2024), 1–18.

- Preprint: <https://arxiv.org/abs/2301.01158>
- PDF: <https://arxiv.org/pdf/2301.01158>
- Theorem 2: E_K and the algebraic numbers are linearly disjoint over K. Here E_K consists of values f(1) of E-functions with coefficients in K; 1 can be replaced by any nonzero point in K, not by an arbitrary algebraic point while keeping K fixed. We use K = Q.

Its precise use is that a rationally independent finite list of rational E-values remains linearly independent after extension of scalars to the algebraic numbers. It does not assert algebraic independence of those values. This makes determinant rank conditions polynomial conditions over Q when the module parameters are algebraic. No assertion is made about the same rank locus for arbitrary complex parameter values.

## BRS

A. Bostan, T. Rivoal and B. Salvy, *Explicit degree bounds for right factors of linear differential operators*.

- Version used: <https://arxiv.org/abs/1906.05529v4>
- PDF: <https://arxiv.org/pdf/1906.05529v4>
- Publication DOI: <https://doi.org/10.1112/blms.12396>
- Theorem 1, printed p. 2: an explicit degree bound for every monic right factor over C(z), including factors not defined over the original coefficient field. The degree is the maximum numerator/common-denominator degree when the common denominator has minimal degree.
- The definition appears on printed p. 1 and is repeated immediately after equation (5), Section 2, printed p. 5: write every coefficient as `U_j/V` with one denominator `V` of minimal degree, and take the maximum of the degrees of `V` and the `U_j`. The bound therefore controls simultaneous cleared numerators, including their contribution from infinity. It is not a bound only on individually reduced coefficient fractions.
- Equation (3), printed p. 3, bounds the required generalized exponents from the original operator's order, degree, height and coefficient-field degree. Together with Theorem 1 and the displayed bounds on slopes and singularities, it supplies a computable bound from rational input alone.

Combined with a computed cyclic vector, the bound gives a finite degree bound for the rational-function coordinates of every differential submodule of the fixed connection. This is a degree bound, not a bound on coefficient heights or number-field degrees; those extra bounds are unnecessary for algebraic constructible-set algorithms. The passage from factor degree bounds to finite graph charts, including regular fibers at one, is proved in the present manuscript and is not a quoted BRS theorem.

## FRalg

S. Fischler and T. Rivoal, *Effective algebraic independence of values of E-functions*, Mathematische Zeitschrift 305 (2023), article 48.

- Version used: the author's final PDF, dated September 20, 2023: <https://www.imo.universite-paris-saclay.fr/~stephane.fischler/iaeff.pdf>.
- Older June 2019 preprint: <https://arxiv.org/abs/1906.05589>. Its desingularization proposition has a different number; the locations below refer to the final version.
- Theorem 4(ii), printed p. 3: an algorithm computes the ideal of algebraic relations among finitely many specified E-values at an algebraic point.
- Lemma 1, Section 2, printed p. 6: computes rational-function linear relations among a specified vector of power series with algebraic coefficients solving a rational differential system. The functions need not be E-functions. Input includes enough exact Taylor data to compute further coefficients; in the adjoint application one translates the ordinary point 1 to the origin.
- Proposition 1, Section 3, printed pp. 7–9, explicitly p. 8: the desingularized E-functions, polynomial gauge and system without nonzero finite singularities are effectively computable; the proof refers to AR Section 5. This is Proposition 2 in the older preprint.

The value-relation algorithm is used only on finite families, including products of the given rational E-functions. Reduction of finitely many value monomials to a rational linear basis is then finite algebraic linear algebra, together with the FRvalues linear-disjointness theorem. Computing the full differential Galois group of the adjoint system is not required for the orbit calculation in the preferred route.

## AR

B. Adamczewski and T. Rivoal, *Exceptional values of E-functions at algebraic points*, Bulletin of the London Mathematical Society 50 (2018), 697–708.

- Preprint: <https://arxiv.org/abs/1708.00217>
- PDF: <https://arxiv.org/pdf/1708.00217>
- Publication DOI: <https://doi.org/10.1112/blms.12168>
- Section 2.1, printed pp. 4–5: specifies the conventional algorithmic input as an annihilating operator, enough initial Taylor coefficients, and a guarantee of E-function membership. It expressly separates this from deciding the arithmetic E-function conditions from an arbitrary recurrence.
- Section 3: effective minimization of a differential equation by a factor-degree bound and a multiplicity bound.
- Section 5: the effective removal of nonzero apparent singularities, using rational/algebraic gauge operations.

The present manuscript strengthens the input specification for the quantitative theorem by including proved growth and common-denominator bounds. Its division lemma proves that these bounds can be propagated through the desingularization algorithm. It does not assert an unproved algorithm extracting such bounds from a bare E-function membership promise.

## Effective multiplicity estimates underlying FRapprox

D. Bertrand, V. Chirskii and J. Yebbou, *Effective estimates for global relations on Euler-type series*, Annales de la Faculté des sciences de Toulouse, série 6, 13(2) (2004), 241–260.

This is reference [8] of FRapprox and reference [7] of FRalg. The original
version of this repository invoked FRapprox, Theorem A plus Remark 1,
as an effective subroutine. The present version proves a direct one-point
replacement and implements its rational-matrix constant.

The source chain was examined further in response to the supplied review reports:

- S. Fischler, [*Shidlovsky's multiplicity estimate and irrationality of zeta values*](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/caract.pdf), J. Aust. Math. Soc. 105 (2018), 145–172: Section 3.1, Theorem 3.1, expresses the functional estimate through finitely many local rank and generalized-order bounds.
- S. Fischler and T. Rivoal, [*Linear independence of values of G-functions, II: outside the disk of convergence*](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/pade_fns.pdf), DOI [10.1007/s40316-020-00135-5](https://doi.org/10.1007/s40316-020-00135-5): Section 5.3 propagates those estimates to derivative-matrix ranks while retaining zero remainders. The ordinary evaluation point used here avoids its additional singular-point restrictions.
- [Bertrand–Chirskii–Yebbou](https://www.numdam.org/item/AFST_2004_6_13_2_241_0.pdf), Theorem 1.2 and Section 3, gives effective local bounds for number-field differential systems; Section 3.2 includes a cyclic-vector reduction.

The [multiplicity proof audit](multiplicity-proof-audit.md) and manuscript
subsection "An explicit multiplicity routine" give the retained baseline:

`c_mult(A) = max(2, 1 + q R + C + (d_step + kappa + 1) binomial(q,2))`.

Its proof uses exact cyclic rank, formal lifting, Jacobi complementary
minors, denominator degree accounting, and an analytic exterior-product
argument at the ordinary evaluation point. It keeps the full
zero-remainder space and needs no upper restriction on nonnegative
`tau`. It does not substitute BCY's classical `n_0` for the generalized
constant.

The precise remaining external quantitative input is BCY's bound for
the generalized orders of **all coordinates of all local formal
solutions**. Their Remark 1.5 (printed p. 246) specifies the monic common
denominator, degree, and nonprojective coefficient height. Section 3.1
(pp. 252–253) converts scalar exponents to companion-system orders;
Section 3.2 (p. 259) includes the cyclic-gauge correction. Over the
rationals, with `a=2(d_BCY+1)q`, the safe bound used here is

`R = (2H)^(a^(a^(8q))) + 5(d_BCY+1)q^2`.

The intermediate exponent estimate printed on p. 259 has `7q` in
place of `8q`, so this is an enlargement. The implemented ordinary,
simple-pole, and scalar-Fuchs branches avoid this enormous expression
when their hypotheses are verified. BCY's local classification and
exponent estimate remain cited mathematical theorems; the repository
does not claim a new proof of them. There is now no unspecified
constant-computation algorithm inside the multiplicity subroutine.

The later [optimization audit](multiplicity-optimization-audit.md) proves
the refinements used by `multiplicity/optimized.py`: denominator-order
retention, the signed trace, exterior-minor bounds at a simple pole,
Euler-weighted inverse gauges, and direct diagonal irregular analysis.
These are arguments of this manuscript, not stronger theorems attributed
to FRapprox or BCY. Integer budgets are rounded only after summing the
relevant real order bounds.

Exact root enclosures in the implementation use SymPy's documented
polynomial root-isolation operations after square-free decomposition;
see the [official polynomial reference](https://docs.sympy.org/latest/modules/polys/reference.html).
The certificates contain rational endpoints, and the verifier recomputes
their exact enclosures. No numerical root approximation certifies a sign.
This software dependency does not replace the written local-order proofs.

The numerical threshold and determinant improvements in
[the threshold audit](constant-threshold-optimization.md) use elementary
integer arithmetic and the manuscript's existing forms estimates. The
selected-exponential improvement likewise uses its proved pivot inequality
and direct Wronskian estimates, with no new external quantitative theorem.

## Standard effective algebra

The remaining algebraic operations are rational polynomial/module normal forms, cyclic-vector constructions, exact algebraic-number arithmetic, and elimination/emptiness for constructible sets over the algebraic numbers. Every family to which they are applied has finitely many variables and a previously computed degree bound. Effective enumeration alone would not justify a negative answer to an existence question; the construction uses decision/elimination for those negative answers.


## Gamma expansion used only in the application section

NIST, *Digital Library of Mathematical Functions*, [Equation 5.7.3](https://dlmf.nist.gov/5.7.E3), supplies the Taylor expansion of log Gamma. The parameter section combines it with its own exact incomplete-gamma identity and elementary tail estimates. This application input is not needed for the general effectivity theorem. The section proves the rational polynomial normalizations and their error bounds; it does not infer limiting-value independence from the gamma expansion.

## Bessel example and classical comparison

These sources concern only the selected Bessel example; they add no new
dependency to the general effectiveness theorem.

- NIST, *Digital Library of Mathematical Functions*, [Section 10.2](https://dlmf.nist.gov/10.2), equations 10.2.1 and 10.2.2: the Bessel equation and defining power series. The simultaneous bounds `C=D=2` and the five-function independence proof are derived directly from these formulas in the manuscript.
- F. Beukers, [*A refined version of the Siegel–Shidlovskii theorem*](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p08.pdf), Annals of Mathematics 163 (2006), 369–379: Corollary 1.4, printed page 371, transfers linear independence of a full E-function system to its values at a nonzero algebraic ordinary point. For the displayed Bessel system the common denominator is `z`, so evaluation at one is allowed.
- V. V. Zudilin, [*Lower bounds for polynomials in the values of certain entire functions*](https://www.math.ru.nl/~wzudilin/PS/polynom$.pdf), Sbornik: Mathematics 187 (1996), 1791–1818: Theorem III, printed pages 1796–1797, already gives near-optimal measures for the pair `J_0(1),J_0(2)`. Specialize its Bessel order parameter to zero, use arguments one and two, and take polynomial degree one. The example is a classical benchmark, not a new Bessel independence or first sharp-measure result. We have not extracted numerical values of its constants `C,gamma`.
