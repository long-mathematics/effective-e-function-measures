# Pre-submission audit, December 2, 2026

**Effective sharp linear independence measures for selected values of rational E-functions**  
Christopher D. Long

The review started from Git commit `fef6a994a65b0c5cc44165960b232e178f79e822`. I found no outstanding defect that warranted withholding the paper. This was an AI review. The contributor reports that the work is entirely AI-generated and that no part of the mathematics has been checked and understood by a human. The general theorem has a written proof. The repository implements the multiplicity calculation, the numerical endgame and specific examples. The full module-selection algorithm remains unimplemented.

## Mathematical argument

* At the ordinary point, differentiation preserves the annihilator of the local saturation quotient. In characteristic zero the only nonzero differential ideal of this local ring is the unit ideal. This gives the fibre exactness needed for submodularity and the unique largest maximal-slope module.
* The degree bound for a monic right factor controls all numerators over a single denominator. Clearing columns and using primitive Plücker coordinates yields finitely many graph charts with a pivot at the evaluation point. The equations defining the rank strata hold on algebraic parameter points. Linear disjointness and uniqueness then give descent to the rationals.
* For the target-rank step, I checked the roles of the two module choices. The qualitative slope–fibre proof fixes a minimal-rank maximizer and takes a determinant limit. The effective proof uses the computable largest maximizer. The explicit order budget forces the cyclic submodule's slope above the selected dimension, giving all the required independent forms even when there are zero remainders.
* In the multiplicity calculation I checked the generalized-order loss, the trace correction from the determinant equation, the numerator degree, and the strict cutoff for derivative indices at the ordinary point. I compared the irregular fallback with the printed height convention and scalar-to-system correction. In the numerical endgame, the least admissible parameter has a separate estimate, which covers the small-height case.
* The selected exponential example uses a written Wronskian argument for every height. The Bessel numerical constant is certified only through height 1,000. The gamma–zeta transfer retains the height factor multiplying the approximation error and identifies the uniform estimate that would be needed to obtain an all-height conclusion.

## References checked

| Source | Point checked |
| --- | --- |
| [Chudnovsky, Fischler and Rivoal, Hexagon v1](https://hexagonmath.org/2612.00136v1) | Theorem 1 gives the sharp exponent. Sections 3–7 supply the module, Padé and rank arguments. Section 8 expressly identifies the uncomputed module in its constant. Its Lean claim is conditional on two external inputs and covers the earlier result. |
| [Fischler and Rivoal, rational approximation, v2](https://arxiv.org/pdf/2312.12043v2) | Theorem 1 and p. 5 already give effectivity for one value. Proposition 2 gives desingularization. Theorem A and Remark 1 require independent Nilsson remainders and distinguish the functional bound from the rank bound at an ordinary point. |
| [Bostan, Rivoal and Salvy, v4](https://arxiv.org/pdf/1906.05529v4) | Theorem 1 and equation (3) give the factor-degree input. The definition uses simultaneous cleared numerators and a common denominator of least degree. The cited preprint numbering was retained alongside the publication details. |
| [Fischler and Rivoal, effective algebraic independence](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/iaeff.pdf) | Theorem 4(ii) computes the value-relation ideal. Lemma 1 treats functional linear relations. Proposition 1 gives effective desingularization in the September 2023 version cited. |
| [Fischler and Rivoal, values of E-functions](https://jep.centre-mersenne.org/item/10.5802/jep.249.pdf) | Theorem 2 gives linear disjointness over the coefficient field. The manuscript uses values at one of rational-coefficient functions. |
| [Adamczewski and Rivoal](https://arxiv.org/pdf/1708.00217) | Section 2.1 specifies an annihilating equation, sufficient initial coefficients and a guarantee of E-function membership. The audited theorem separately assumes quantitative arithmetic bounds. |
| [NIST DLMF, Eq. 5.7.3](https://dlmf.nist.gov/5.7.E3) | Substitution of minus the expansion variable and expansion of the elementary logarithm give the log-gamma series in the appendix. |
| [Beukers](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p08.pdf) | Corollary 1.4 on p. 371 applies to a full independent E-system at a nonzero ordinary algebraic point. Both example systems meet those conditions. |
| [NIST DLMF, §10.2](https://dlmf.nist.gov/10.2) | Equations 10.2.1 and 10.2.2 specialize at order zero to the differential equation and series used for the two Bessel arguments. |
| [Zudilin](https://www.math.ru.nl/~wzudilin/PS/polynom%24.pdf) | Theorem III, pp. 1796–1797, permits order zero, arguments one and two with distinct squares, and a polynomial of degree one. This supplies the earlier Bessel benchmark. |
| [Bertrand, Chirskii and Yebbou](https://www.numdam.org/item/AFST_2004_6_13_2_241_0.pdf) | Printed pp. 246 and 259 give the nonprojective coefficient height, the exponent with inner factor seven times the rank, and the additive correction for system coordinates. The manuscript enlarges that exponent. |
| [Fischler, multiplicity estimate](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/caract.pdf) | Section 3.1 supplies the local formal solution-space argument used to lift scalar remainders. The paper under audit supplies its own one-point constant. |
| [Chudnovsky, 1984](https://doi.org/10.1073/pnas.81.6.1926) | Earlier announcement of the selected-value bound and the graded Padé approach. Added to the introduction. |
| [Brownawell, 1985](https://doi.org/10.1017/S1446788700022497) | Earlier effective algebraic independence measures under additional system hypotheses, including the proposition on p. 232. Added to the introduction. |

The deposited source also cites Beukers directly in the polyexponential example and supplies published bibliographic details or DOI links for four entries. All 66 citation commands resolve to the 14 cited references. All 165 internal reference commands resolve, and the 128 labels are unique.

## Reproduction and submission files

With SymPy 1.14.0 the three test suites passed 14, 13 and 12 tests respectively. All five example programs ran. The regenerated results matched 27 baseline multiplicity records, 43 optimized records, nine endgame records and five example records. Only the elapsed-time field was excluded from the example comparisons. The optimized exponential checker covered 239 proper-rank pairs in 240 residue classes, or 57,360 checks. Four numerical endgame examples depend on supplied fixed-module bounds.

The 14-file TeX archive was extracted into a fresh directory and compiled three times with shell escape disabled. The 55-page output had no unresolved references, missing glyphs or overfull boxes. All pages were rendered for layout inspection.

Source archive SHA-256: `4cca12bd82d087d991e665373831b6c06aed28ebcbcacad5fb1946e6a21f36a7`.

## Deposit

Hexagon verified the expanded archive and compiled a 55-page preview. The SHA-256 values for each of the 14 remote TeX files matched the local archive, and the extracted preview text matched the local PDF exactly. Hexagon issued receipt **2612.00250v1** on December 2, 2026 at 4:07 p.m. Eastern. The deposit uses CC BY 4.0, records human understanding as none, and states that the work is entirely AI-generated. The receipt records submission for screening.
