# Audit of the general module-selection algorithm

## Scope

This note records the precise algorithmic claims proved in
`paper/sections/algorithm.tex`. It concerns the selection of the CFR
maximal-slope module for a fixed graded degree D. It does not by itself
certify the subsequent Padé estimates, the effective multiplicity input,
the effective construction of an E-function differential system, or the
input arithmetic-growth certificates. Those are separate parts of the
general proof.

The explicit exponential example `(1, e+e^2, e^3)` has its own elementary
proof and is not used to justify the general algorithm.

## Claims audited

1. Every invariant subspace over Qbar(z) has bounded rational-function
   coordinates in at least one Grassmann chart regular at z=1.
2. These charts are described by finitely many polynomial equations over Q.
3. The orbit annihilators can be computed using those charts and their
   rational initial evaluation rows.
4. The CFR space F is the row space of an explicit matrix Psi whose entries
   are rational affine-linear combinations of rational E-values.
5. For algebraic chart parameters, the strata of rank(Psi C(1)) are
   effectively constructible over Q.
6. The maximal-rank submodule among the slope maximizers is unique, hence
   Galois invariant, and its unique graph matrix descends to Q(z).
7. Solving for an algebraic point and then descending the unique module
   avoids any rational-point existence problem.

## Bounded-chart details

The ordinary point is essential for the convenient cyclic construction.
For a rank d connection nabla = d/dz + A(z), choose a polynomial vector v
of degree less than d by prescribing its jets recursively so that
nabla^j v(1) is the (j+1)-st standard basis vector for j=0,...,d-1.
The coefficient of the newest jet is the identity, so this is a finite
rational calculation. The cyclic gauge G satisfies G(1)=I.

Let L be the resulting monic scalar operator, and clear its denominators.
Bostan–Rivoal–Salvy, *Explicit degree bounds for right factors of linear
differential operators*, Theorem 1 and equation (3), give a computable
bound B_fac for the common numerator/denominator degree of every monic right
factor over C(z), hence over Qbar(z). The bound depends only on the input
operator; it does not require a height or a field-degree bound for the
factor.

A rank r submodule corresponds to a monic right factor M of order d-r.
Its operator basis M, partial M, ..., partial^(r-1) M has order less than d,
so no reduction modulo L is needed. The k-th column has common degree at
most (k+1)B_fac in cyclic coordinates. If a common numerator/denominator degree
of G is g, its polynomial Plücker coordinates have degree at most
r*g + B_fac*r*(r+1)/2. The uniform bound B* = d*g + d^2*B_fac is safe.

The common-denominator convention is explicit in BRS v4, Section 2,
immediately after equation (5), printed page 5. The follow-up source check
confirms that no extra factor of d is required. The manuscript spells out
the derivative denominator calculation and the transpose convention
`A=z^(-i0)B^t` connecting this section to the module-basis convention.

Divide the Plücker coordinates by their polynomial gcd. Some primitive
coordinate is nonzero at 1. On that chart take C_I=I and C_nonpivot=P/D,
with degrees at most B* and D(1)=1. This represents the saturated local
fibre. The invariance equation is

    C' + A C = C (A C)_I.

Clearing D^2 and a fixed denominator of A makes this a finite polynomial
system. Naively evaluating a denominator-cleared right-factor basis at 1
would not be sufficient: its columns may have removable common zeros.

## Ordinary-point exactness

The structural section proves the indispensable local lemma. Over the
DVR Qbar[z]_(z-1), saturated invariant lattices have invariant sums which
are already saturated. Otherwise the saturation quotient would be a
nonzero finite-length torsion module with a connection. If t^s annihilates
it with s minimal, differentiating t^s x=0 gives
s*t^(s-1)*x=0, a contradiction in characteristic zero.

It follows that sums and intersections commute with the fibre at 1. Rank
is modular, and e(U)=rank(Psi|U_1) is submodular. Saturation without
connection stability would not justify this step.

## Orbit annihilators

For known solution pairings with rational initial rows b_j, impose
b_j C(1)=0 in the bounded charts and maximize rank. Connection uniqueness
shows that fibre annihilation is equivalent to annihilation on the disc.
The sum of two such submodules is another, so the largest one is unique.
All equations are rational, hence this largest algebraic-coefficient
annihilator descends to Q(z). This computes each O_j and therefore T.

As an independent base-change check, the adjoint fundamental matrix
normalized by phi(1)=I has rational Taylor coefficients at 1. Clearing
denominators and expanding algebraic constants in a number-field basis
splits every algebraic-coefficient orbit relation into rational ones.

## Rank strata and transcendental values

On the fibre, Phi(P)=P_0+sum P_i*(t^(i) dot xi). Because the orbit
relations form an ideal and P_0 covers O_D, Phi(T_1)=O_D,1. Thus Phi
induces Psi: (W/T)_1 -> P_D/O_D. Evaluation functionals span the dual
of homogeneous polynomials, so the CFR space F is exactly row(Psi).
This establishes e(U)=rank(Psi C_U(1)) without selecting a transcendental
basis of F.

Expand the minors in finitely many monomials in the fixed E-values.
Fischler–Rivoal's effective value-relation algorithm computes a basis of
their span and exact coordinates. Their linear-disjointness theorem
implies that a Q-basis of rational E-values remains independent over
Qbar. Consequently, at an algebraic parameter point, a minor vanishes
if and only if all its coefficient polynomials in this basis vanish.
These are rational polynomial equations. No numerical zero test is used.

The restriction to algebraic parameters is necessary. For the trivial
rank-two connection and Psi=(1,e), the complex invariant line generated
by (-e,1) lies in the kernel, whereas no nonzero algebraic-coordinate
line does. Optimizing over C(z) would therefore be a different and
potentially degenerate problem. The algorithm optimizes over Qbar(z),
then uses uniqueness to descend to Q(z). No comparison with a putative
complex maximum is asserted or needed.

## Termination and descent

There are finitely many chart types, ranks r, and ranks a=e(U). On each
stratum, nonemptiness over Qbar is decidable by Gröbner bases; a condition
g!=0 is encoded by u*g-1=0. Once nonemptiness is established, exact
algebraic point construction terminates. Even enumeration of algebraic
tuples is a valid terminating fallback at this stage. This is not an
uncontrolled search for a maximal module: the maximizing pair (r,a) has
already been determined by finitely many emptiness decisions.

Choose maximal r/a, then maximal r. The structural uniqueness lemma makes
all algebraic points on all selected charts represent the same module.
Galois invariance of the rank strata therefore fixes that module. Its
normalized graph C_I=I is unique, so its entries belong to Q(z).
Reducing numerator/denominator pairs with monic denominator extracts the
rational coefficients by exact algebraic arithmetic.

## Published inputs and exact locations

- Bostan–Rivoal–Salvy, arXiv:1906.05529v4, Theorem 1; common-degree
  definition on page 1; explicit local-exponent bound in equation (3).
  https://arxiv.org/pdf/1906.05529
- Fischler–Rivoal, *Effective algebraic independence of values of
  E-functions*, Theorem 4, especially computation of the ideal of value
  relations for an arbitrary selected family. The input representation is
  described immediately after that theorem.
  Author's final version, September 20, 2023:
  https://www.imo.universite-paris-saclay.fr/~stephane.fischler/iaeff.pdf
- Fischler–Rivoal, *Values of E-functions are not Liouville numbers*,
  Theorem 2 and the following discussion of linear disjointness;
  alternatively its proof in section 5.
  https://arxiv.org/pdf/2301.01158

## Remaining interfaces, not hidden conclusions

- The input E-functions must have effective descriptions. The later
  arithmetic estimates also need the effective growth/denominator data
  specified by the main theorem; this section does not recover such data
  from an arbitrary black-box promise.
- The selection returns the maximal-rank slope maximizer, not the
  original minimal-rank maximizer. One must use the modified rank argument
  retaining the cyclic submodule and allowing rho>0. The old rho=0
  conclusion cannot simply be copied.
- Effective A2, the regular-singular/Nilsson bounds, Padé constants,
  arithmetic clearing, and the final all-height determinant argument are
  addressed outside this section.
- The proof is an algorithmic existence result. Neither a practical
  implementation nor usable numerical constants for arbitrary input are
  claimed here.
