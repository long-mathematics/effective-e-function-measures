# An explicit replacement for the multiplicity constant

This note gives a specified finite procedure for an integer
`c_mult(A)` when `A` is an exactly represented matrix in `M_q(Q(z))`,
with `q >= 1`. It proves that the output has the two properties needed
from Fischler--Rivoal's Theorem A. The constant is a safe enlargement;
it is not a numerical value stated in their paper. The argument uses
their local-minor method, an explicit local-order bound of
Bertrand--Chirskii--Yebbou (BCY), and the fact that the present `rho` is
the dimension of the **full** space of zero remainders.

The proof below treats an arbitrary rational system, including an
irregular singularity at zero. A regular-singular hypothesis is not
silently imposed. This is a written mathematical audit, not a claim of
formal verification or external peer review. It does not implement the
rest of the general constant-computation algorithm.

The integrated manuscript and implementation first try smaller local
certificates (ordinary zero, a residue-matrix bound, and a scalar Fuchs
test). Section 1 below records their universal fallback, and Section 7
gives a separate optional scalar BCY certificate. These valid choices
can yield different numerical constants. The proof applies to any
chosen pair `R,kappa` with the stated local-order and slope properties.

## 1. Input, notation, and finite output

Write the system as

```math
 Y'=A Y,\qquad A\in M_q(\mathbb Q(z)).
```

Let `D` be the monic least common denominator of the reduced entries of
`A`, and put `P = D A`. Zero polynomials can be omitted from maxima of
degrees. Define

```math
 d_{\rm BCY}=\max\bigl(\deg D,\max_{i,j}\deg P_{ij}\bigr),\qquad
 d_{\rm step}=\max\bigl(0,\deg D-1,\max_{i,j}\deg P_{ij}\bigr).
```

The convention gives both degrees zero if `A=0`. Let `ell` be the
least positive common denominator of every rational coefficient of
`D` and of the `P_ij`, and take the integer

```math
 H=\max\left(1,\ell,\left\lceil\max_c\lvert c\rvert\right\rceil\right).
```

Here `c` ranges over those coefficients. This dominates BCY's height
of the collection, including its common coefficient denominator. It
does not substitute a projective height for BCY's height.

One universal local-order certificate is the following integer:

```math
 a=2(d_{\rm BCY}+1)q,\qquad U=a^{\,a^{8q}},\qquad
 R=(2H)^U+5(d_{\rm BCY}+1)q^2.                         \qquad\text{(1)}
```

BCY's final inequalities in Section 3.2, printed page 259, bound the
orders of all coordinates of all formal solutions by `-R`. Formula
(1) is a safe enlargement of those inequalities, not an inference from
their estimate for the unrelated constant `n_0` alone. Their conversion
from scalar exponents to companion-system orders is on printed page
252, their exponent bound is Lemma 3.1 on page 253, and their height
convention is Remark 1.5 on page 246. See the precise source map below.
More explicitly, their scalar reduction gives

```math
 \mathcal E(L)\le (2H)^{\,a^{a^{7q}}},\qquad
 \mathcal R(A)\le\mathcal E(L)+5(d_{\rm BCY}+1)q^2.
```

Here `mathcal R(A)` is the largest absolute value of the nonpositive
lower generalized-order bounds for the system. Replacing `7q` by
`8q` yields (1), since `a >= 2` and `H >= 1`.

Let `p` be the maximum pole order at zero of an entry of `A`, with
`p=0` if all entries are regular there. Put

```math
 \kappa=\max(0,p-1),\qquad
 c_0=\mathrm{res}_{z=0}\,\mathrm{tr}\, A(z),\qquad
 C=\max(0,\lceil c_0\rceil).
```

The residue is rational and real in the present input model. Finally
return

```math
 K=qR+C+(d_{\rm step}+\kappa+1)\binom q2,
 \qquad c_{\rm mult}(A)=\max(2,K+1).                  \qquad\text{(2)}
```

All exponents in (1) are nested as displayed: `U = a ** (a ** (8*q))`.
Integer powers may be represented by an exact arithmetic expression
instead of expanding their digits. No numerical logarithm, numerical
root finding, or tolerance-based zero test occurs in this procedure.

Every step uses finitely many rational polynomial operations, integer
gcd/lcm operations, valuations, residues, ceilings of rational numbers,
and integer powers. The procedure therefore terminates. Its output
depends only on `A`, not on a polynomial remainder, its degree, a
chosen solution, an evaluation point, or a test for linear independence.
The bound is deliberately enormous; termination and checkability are
the purpose of this version.

If zero is ordinary, one may instead use `R=0`, `kappa=0`, and `C=0`:
all local solutions are then holomorphic. Formula (2) and the proof
remain valid. Other smaller local certificates can also replace (1),
provided they prove the same lower-order statement for **all** local
solution coordinates.

## 2. The claimed multiplicity statement

Let `b(z)` be a column of `q` complex polynomials of degree at most
`m >= 0`, and define

```math
 b_0=b,\qquad b_{k+1}=b_k'+A^t b_k,\qquad
 R_b(Y)=b^tY.
```

Thus `R_b(Y)^(k) = b_k^t Y`. Let `rho` be the dimension over `C` of
the full solution space for which `R_b(Y)` is identically zero, and set
`mu=q-rho`. Suppose `e` nonzero remainders `r_1,...,r_e` are linearly
independent over `C` and are of Nilsson type at zero. Let

```math
 S=\sum_{j=1}^e\mathrm{ord}_0(r_j),\qquad
 S\ge (m+1)\mu-\tau,\quad \tau\in\mathbb Z.          \qquad\text{(3)}
```

The order is the generalized order (the smallest real part of a power
of `z` after grouping equal formal exponential factors). An empty
family is permitted, with `S=0`.

Then

```math
 \tau\ge -c_{\rm mult}(A),                           \qquad\text{(4)}
```

and, if additionally `tau >= 0`, for every ordinary point `alpha != 0`,
the matrix with columns

```math
 b_{k-1}(\alpha),\qquad 1\le k<\tau+c_{\rm mult}(A), \qquad\text{(5)}
```

has rank `mu`. In particular it has the rank required in Theorem A.
No upper restriction `tau <= m-c_mult(A)` is needed. Keeping that
restriction in an application remains harmless. The stated rank
assertion retains `tau >= 0`, matching the integrated manuscript. The
same proof also permits negative `tau` satisfying (3), because (13)
forces `tau+K >= mu`; that additional deduction is not needed for the
main application. The removal of the upper restriction uses the exact
definition of `rho`; it must not be exported unchanged to a version in
which `rho` counts only a specified subspace of zero remainders.

## 3. Exact cyclic rank and the formal lifting lemma

First suppose `b` is not the zero column. Let `nu` be the index of the
first linear dependence, over `C(z)`, in
`b_0,b_1,...`. Then `b_0,...,b_(nu-1)` are independent, `nu <= q`, and
their rational span is stable under `partial+A^t`. Indeed its last
generator has its next iterate in that span, and the Leibniz rule
preserves the span thereafter. Consequently there are rational
functions `a_j` such that

```math
 b_\nu=\sum_{j=0}^{\nu-1}a_jb_j,
 \qquad L_b=\partial^\nu-\sum_{j=0}^{\nu-1}a_j\partial^j
```

annihilates every remainder.

Choose an ordinary point avoiding the finitely many poles of these
coefficients and the zeros of one nonzero `nu`-minor of the first `nu`
columns. The
map from the initial value of `Y` to the first `nu` initial derivatives
of its remainder has rank `nu`. Existence and uniqueness for the
ordinary scalar equation `L_b r=0` show that the remainder image is
its entire `nu`-dimensional solution space. Hence

```math
 \nu=q-\rho=\mu.                                   \qquad\text{(6)}
```

In particular the **first** `mu` recursion columns have rational rank
`mu`; this conclusion does not require a multiplicity inequality.

For completeness, the same image assertion holds formally at zero.
Work in a common formal solution extension with constant field `C`,
allowing finite ramification, powers, logarithms, and exponential
factors. Formal classification provides a fundamental solution matrix
of `A` in this extension. Its remainder functions solve `L_b`. The
matrix of their first `mu` derivatives has rank `mu`, because it is the
product of an invertible fundamental matrix and the rational matrix
`[b_0,...,b_(mu-1)]`. Therefore these remainder functions contain `mu`
linearly independent scalar solutions. An order-`mu` scalar equation
has at most `mu` solutions independent over the constant field, and
has exactly `mu` in a full formal solution extension. The formal
remainder image is consequently all of its formal solution space.

Each given convergent Nilsson remainder has a formal Nilsson expansion
satisfying `L_b`; independence is preserved on taking these expansions.
It therefore has a preimage among the formal solutions of `A`. Choose
preimages of `r_1,...,r_e`, add a basis of the formal zero-remainder
kernel, and complete to a fundamental matrix `F`. Its columns can be
ordered so that the first `rho` have zero remainder and the next `e`
have exactly the chosen remainders. This proves the formal lifting
needed below. It avoids the incorrect assumption that every original
analytic solution at an irregular point has one globally convergent
formal expansion.

If `b=0`, then `mu=0`, every remainder is zero, `e=0`, and (3) gives
`tau >= 0`. Both (4) and the rank-zero assertion are immediate. This
case is henceforth excluded. In the nonzero case, necessarily
`0 <= e <= mu`; the case `e=0` requires no change to the proof.

## 4. Local formal orders and the determinant estimate

For the generalized order used here, sums have order at least the
minimum of their summands and products have order at least the sum of
orders. Powers of logarithms do not change the order. Division by a
single nonzero exponential-power factor times a formal unit subtracts
its order. These are the only order operations used below.

The pole-order choice of `kappa` bounds the ranks of the formal
exponential factors of `A`. To see this directly, isolate one factor
`exp(Q(z^(-1/s)))` of positive rank `lambda`, and let `r` be the least
order of its vector of power-logarithmic coefficients. The exponential
derivative gives a nonzero leading vector of order `r-lambda-1`.
Multiplication by `A` has order at least `r-p`, so `lambda+1 <= p`.
Different exponential factors do not mix under rational multiplication
or differentiation. Consequently every remainder has exponential rank
at most `kappa`, and differentiation `k` times decreases its order by
at most `k(kappa+1)`. For a Nilsson remainder the sharper loss `k`
also holds, but the uniform bound suffices.

All entries of `F` have order at least `-R`. Also

```math
 (\det F)'=(\mathrm{tr}\,A)\det F,
 \qquad \mathrm{ord}_0\,\det F=c_0.             \qquad\text{(7)}
```

The latter identity follows by integrating the Laurent series of the
trace: the determinant is a nonzero constant times `z^(c_0)`, an
exponential factor, and a formal unit. In particular no logarithmic
polynomial in this determinant introduces an additional loss.

Put `M=[b_0,...,b_(mu-1)]`, let `J={rho+1,...,q}`, and denote by `W`
the last `mu` rows of `F^t M`. The first `rho` rows are zero. For any
set `I` of `mu` row indices, Cauchy--Binet therefore has just one
possibly nonzero term:

```math
 \Delta_I:=\det M_I
   =\det\bigl((F^{-t})_{I,J}\bigr)\det W.           \qquad\text{(8)}
```

Jacobi's complementary-minor identity gives

```math
 \det\bigl((F^{-t})_{I,J}\bigr)
   =\pm\frac{\det F_{I^c,J^c}}{\det F},
 \qquad
 \mathrm{ord}_0\,\det\bigl((F^{-t})_{I,J}\bigr)
   \ge-\rho R-c_0.                                 \qquad\text{(9)}
```

The complementary numerator has size `rho`; if `rho=0`, its determinant
is one. A zero minor simply has order `+infinity`.

The first `e` rows of `W` consist of the derivatives of the chosen
remainders. Each of its other `mu-e` rows starts with a remainder of
order at least `-R`, since the coefficients `b_i` are polynomials.
In every term of `det W`, the derivative indices are a permutation of
`0,...,mu-1`. Their sum is `binom(mu,2)`, not `mu(mu-1)`. Thus

```math
 \mathrm{ord}_0\,\det W
   \ge S-(\mu-e)R-(\kappa+1)\binom\mu2.
```

Combining this with (8)--(9), and using `R >= 0` and `c_0 <= C`, proves
the following bound for **every** `mu`-minor:

```math
 \mathrm{ord}_0\,\Delta_I
   \ge S-qR-C-(\kappa+1)\binom\mu2.                \qquad\text{(10)}
```

At least one such minor is nonzero by (6). No choice of a favorable
minor at zero, and no effective computation of the original solutions,
is required.

## 5. Polynomial degree and the upper order at an ordinary point

Set `v_k=D^k b_k`. The exact recurrence is

```math
 v_0=b,\qquad
 v_{k+1}=D v_k'-kD'v_k+(DA^t)v_k.
```

Induction proves that each `v_k` is polynomial and

```math
 \deg v_k\le m+k d_{\rm step}.                     \qquad\text{(11)}
```

For a nonzero minor in (10), put `h_mu=binom(mu,2)` and
`N_I=D^(h_mu) Delta_I`. Then `N_I` is a nonzero polynomial and

```math
 \deg N_I\le\mu m+h_\mu d_{\rm step},\qquad
 \mathrm{ord}_0\,N_I
   \ge S-qR-C-(\kappa+1)h_\mu.                     \qquad\text{(12)}
```

The second inequality discards the helpful nonnegative term
`h_mu ord_0 D`. If `alpha != 0` is ordinary for `A`, the minimal
denominator satisfies `D(alpha) != 0`. Hence

```math
\begin{split}
 t:=\mathrm{ord}_\alpha\,\Delta_I
  &=\mathrm{ord}_\alpha\, N_I\ge0,\\[0pt]
 t&\le\deg N_I-\mathrm{ord}_0\,N_I\\[0pt]
  &\le\mu m-S+qR+C+(d_{\rm step}+\kappa+1)h_\mu\\[0pt]
  &\le\tau-\mu+K.                                 \qquad\text{(13)}
\end{split}
```

The distinctness of zero and `alpha` is used precisely in the first
upper bound. In particular `tau >= mu-K >= -K`, proving (4).

## 6. Numerical rank and the strict derivative index

Use an analytic fundamental matrix `F_alpha` near `alpha`, with its
first `rho` columns forming the full zero-remainder space. The last
`mu` rows of `F_alpha^t M` form a square Wronskian matrix. Write its
determinant as `w_alpha`. The analytic version of (8) gives

```math
 \Delta_I=g_I w_\alpha,
```

where `g_I` is holomorphic at `alpha`. Since the chosen minor is
nonzero, `w_alpha` is nonzero, and

```math
 0\le s:=\mathrm{ord}_\alpha\, w_\alpha\le t.
```

Let `u_j` be the last `mu` coordinates of `F_alpha^t b_j`. The equation
for the fundamental matrix implies `u_j'=u_(j+1)`. Applying the Leibniz
rule `s` times to `det(u_0,...,u_(mu-1))` expresses its nonzero `s`-th
derivative at `alpha` as a finite sum of determinants whose columns are
among `u_0(alpha),...,u_(mu-1+s)(alpha)`. At least one determinant in
that sum is nonzero. Therefore the first `mu+s` recursion columns have
rank at least `mu` at `alpha`.

By (13), `mu+s <= mu+t <= tau+K`. In the one-based notation of Theorem
A, the necessary columns have indices

```math
 1\le k\le\tau+K<\tau+c_{\rm mult}(A),             \qquad\text{(14)}
```

which proves the strict-index statement (5). All larger minors vanish
identically over `C(z)`, hence also at an ordinary point, so the rank
is exactly `mu`. This argument explains both the `+1` in (2) and why
no upper restriction on `tau` was needed.

## 7. Optional explicit scalar certificate and source dependencies

The universal matrix bound (1) is sufficient. There is also a fully
finite way to compute a scalar equation and use its actual height,
which can give a different, sometimes smaller certificate.

Choose an integer `b` in `{0,...,deg D}` with `D(b) != 0`; one exists.
Compute through degree `q-1` the Taylor matrix `Z` satisfying
`Z'=-A^t Z`, `Z(b)=I`. With `t=z-b`, put

```math
 v(t)=\sum_{j=0}^{q-1}e_{j+1}\frac{t^j}{j!},\qquad
 u(z)=\mathrm{Taylor}_{\lt q}\bigl(Z(z)v(z-b)\bigr).
```

For `nabla=partial+A^t`, the matrix
`Q=[u,nabla u,...,nabla^(q-1)u]` satisfies `Q(b)=I`. Solve
`nabla^q u=Q c`; then

```math
 L=\partial^q-\sum_{j=0}^{q-1}c_j\partial^j,\qquad
 G=Q^{-t},\qquad
 Y=G\,(y,y',\ldots,y^{(q-1)})^t.
```

This construction has bounded finite loops, with no unbounded search
for a cyclic vector. Compute the scalar common degree `Q_L` and an
integer upper bound `H_L` for BCY's height by the same denominator
convention as above. BCY Lemma 3.1, also reproduced as BRS equation
(3), is dominated over `Q` by

```math
 E_*=(2H_L)^V,\qquad
 V=(36(Q_L+1)q)^{9(Q_L+1)^2q^{3q}}.
```

Let `g` be the largest pole order at zero of an entry of `G`, or zero
if none has a pole. BCY's companion-system conversion on page 252
then permits

```math
 R=E_*+(Q_L+1)q+g.                                  \qquad\text{(15)}
```

The term `(Q_L+1)q` is essential in this invocation of the published
bound; it is not justified to identify a scalar generalized exponent
bound directly with a bound on all companion coordinates. Neither (1)
nor (15) requires a right-factor computation. BRS's right-factor theorem
remains a separate dependency of the bounded-submodule algorithm in the
manuscript; it is not an additional oracle hidden in `c_mult`.

Primary sources and exact locations:

1. Fischler--Rivoal, *Rational approximations to values of E-functions*,
   [arXiv:2312.12043v2](https://arxiv.org/pdf/2312.12043v2), Section 3.1,
   printed page 9, Theorem A and Remark 1. These specify the required
   output properties and assert effectivity; they do not give formula
   (2).
2. Fischler--Rivoal, *Linear independence of values of G-functions, II:
   outside the disk of convergence*,
   [author PDF](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/pade_fns.pdf),
   Section 5.3, especially Step 2, equations (5.4)--(5.5), and Step 3,
   equations (5.6)--(5.7). These are the source of the local-minor and
   ordinary-point rank mechanisms. The present exact-`rho` argument
   replaces the functional-estimate step and does not need data at
   infinity.
3. Fischler, *Shidlovsky's multiplicity estimate and irrationality of
   zeta values*,
   [author PDF](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/caract.pdf),
   Section 3.1, printed pages 153--155, for the formal local solution
   framework and generalized orders used by the cited proofs.
4. Bertrand--Chirskii--Yebbou, *Effective estimates for global relations
   on Euler-type series*,
   [Numdam PDF](https://www.numdam.org/item/AFST_2004_6_13_2_241_0.pdf),
   Remark 1.5 (page 246), Section 3.1 (page 252), Lemma 3.1 (page 253),
   and the final inequalities in Section 3.2 (page 259). These provide
   the explicit local-order certificate. Their Theorem 1.2 by itself
   is not substituted for the generalized multiplicity theorem.
5. Bostan--Rivoal--Salvy, *Explicit degree bounds for right factors of
   linear differential operators*,
   [arXiv:1906.05529v4](https://arxiv.org/pdf/1906.05529v4), printed page 3,
   equation (3), for a separately typeset reproduction of the scalar
   BCY exponent bound used in (15).

## 8. Scope of this audit

The proof supplies a concrete replacement for the previously external
multiplicity routine on exact rational input. The external mathematical
ingredients retained are formal classification with constant field
`C`, elementary properties of formal generalized orders, and BCY's
published quantitative local-order estimate. There is no claimed new
proof of BCY's estimate here, and no reliance on the existence of an
unspecified effective Fuchsian reduction or right-factor routine.

The conditions that matter at the interfaces are explicit: `rho` must
be the full zero-remainder dimension; the chosen nonzero remainders
must be independent and of Nilsson type at zero; `alpha` must be
ordinary and distinct from zero; and `A` must be supplied exactly over
`Q(z)` for the stated arithmetic routine. The formal lifting lemma,
the common-denominator convention, the `binom(mu,2)` derivative sum,
and the strict one-based index have been checked in the argument above.
The general effectivity algorithm and its final Diophantine constants
are separate computations; implementing or checking this subroutine
does not amount to executing them.
