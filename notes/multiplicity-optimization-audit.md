# Optimizing the explicit multiplicity constant

This note records mathematical improvements to the first implemented
constant. The implemented branches and the remaining general refinements
are distinguished in Section 10. The underlying statement and the meaning
of the full zero-remainder dimension `rho` are those in
`paper/sections/multiplicity.tex`.

The improvements concern the multiplicity constant for a specified
rational differential system. They do not by themselves compute an
all-height Diophantine constant for a selected tuple of E-values.

## 1. Notation and two integer observations

Let `Y'=A Y`, with `A` a `q` by `q` matrix over `Q(z)`. Let `D` be the
monic least common denominator of its reduced entries, and put

```math
 P=DA,\qquad
 d=\max(0,\deg D-1,\max_{i,j}\deg P_{ij}),\qquad
 \nu=\mathrm{ord}_0\,D,\qquad
 c=\mathrm{res}_0\,\mathrm{tr}\,A.
```

Write `h_j=j(j-1)/2`. Thus `d>=nu-1`. In the present rational input
model, `c` is a rational real number. It should not be replaced by its
positive part prematurely.

Let `p` be a polynomial coefficient column of degree at most `m`, and
write `p^[k]=(partial+A^t)^k p`. Let `mu=q-rho` be its cyclic rank and
let `e` selected nonzero Nilsson remainders be linearly independent, with
sum of orders `S`. Suppose

```math
 S\ge(m+1)\mu-\tau,\qquad \tau\in\mathbb Z.
```

The existing proof reduces both conclusions to inequalities

```math
 S\le \mu m+B,\qquad
 t\le\tau-\mu+B,                              \qquad\text{(1)}
```

where `t` is the integer order at an ordinary nonzero point of a
nonzero maximal minor of the first `mu` recursion columns. Since
`mu-tau` and `t-tau+mu` are integers, **`floor(B)` is sufficient for
the conclusions about those integer quantities**. A ceiling is safe
but needlessly larger. The real inequality for `S` itself must retain
`B`: it does not in general imply `S<=mu*m+floor(B)`. The useful
integer lower-bound interface is instead

```math
 L\in\mathbb Z,\quad L\le S
 \quad\Longrightarrow\quad
 L\le\mu m+\lfloor B\rfloor.                   \qquad\text{(1a)}
```

In the application the prescribed lower bound `e'*K` is an integer,
so (1a) supplies the required sharp slope inequality. The final
strict one-based cutoff is obtained from

```math
 c_{\rm mult}=\max(2,K+1),\qquad K\ge\lfloor B\rfloor.
```

The case `e=0` is especially simple. Its hypothesis gives
`tau >= (m+1)mu`. A nonzero maximal minor has numerator degree at most
`mu*m+d*h_mu`; therefore

```math
 t\le\mu m+d h_\mu,\qquad
 \mu-1+t\le\tau-1+d h_\mu.
```

Thus the empty family needs only `K_0=d*h_q`. This preserves the
unrestricted-`tau` rank conclusion. It avoids paying a local order
bound for a family with no prescribed local vanishing.

## 2. A direct improvement of the existing proof

Suppose `R>=0` bounds all formal solution coordinates below by `-R`
and `kappa>=0` bounds their exponential slopes. The existing Jacobi
argument, before discarding useful terms, gives

```math
 \mathrm{ord}_0\,\Delta
 \ge S-(q-e)R-c-(\kappa+1)h_\mu.
```

Multiplying by `D^h_mu` and retaining its zero at the origin gives

```math
 S\le\mu m+(q-e)R+c+(d+\kappa+1-\nu)h_\mu.       \qquad\text{(2)}
```

Here `d+kappa+1-nu>=0`. For a nonempty family, `e>=1`, so a uniform
upper bound for the last terms is

```math
 B_1=(q-1)R+c+(d+\kappa+1-\nu)h_q.
```

Combining (2) with the separate empty-family argument proves the valid
replacement

```math
 K_1=\max\{d h_q,\lfloor B_1\rfloor\},\qquad
 c_1=\max(2,K_1+1).                             \qquad\text{(3)}
```

This uses the same local certificate as the first routine. Its three
improvements are to retain `ord_0 D`, retain the signed trace residue,
and use `e>=1` precisely when the selected family is nonempty.

For a scalar system with a pole at zero, (3) already reduces to

```math
 c_{\rm mult}=\max(2,1+\max(0,\lfloor c\rfloor)). \qquad\text{(4)}
```

No unknown `R` remains. The scalar solution is explicitly a constant
times `z^c exp(Q(z^-1))` times a formal unit, so this scalar shortcut
does not need the BCY bound even at an irregular singularity.

## 3. Combined minors: a bound using exterior powers

Assume now `nu>=1`. Let `F` be a formal fundamental matrix. Suppose
that, for each `j`, every `j` by `j` minor of `F` has generalized order
at least `b_j`. Set

```math
 b_0=0,\qquad b_q=c.                            \qquad\text{(5)}
```

The second equality is exact, from the determinant equation. Any
lower bound valid for one fundamental matrix is valid after a constant
change of solution basis, by Cauchy--Binet. Thus these bounds can be
used for a fundamental matrix adapted to the prescribed remainders.

The following determinant argument accounts for the kernel and the
unselected solutions together, rather than charging each coordinate
the same worst possible order.

### 3.1 Exact block identity

Order the columns of `F` as kernel columns `K` of size `rho`, selected
columns `E` of size `e`, and unselected columns `U` of size `mu-e`.
For a `mu`-element coordinate row set `I`, put

```math
 M=[p,p^{[1]},\ldots,p^{[\mu-1]}],\qquad
 F^{\mathsf t}M=\begin{pmatrix}0\\W\end{pmatrix}.
```

Jacobi's identity expresses `det M_I` as
`plus-or-minus det(F_(I^c,K))*det(W)/det(F)`. Expand `det W` along its
`e` selected rows. A term selects a set `L` of `e` derivative indices
from `{0,...,mu-1}` and contains

```math
 \det W_{E,L}\;\det F_{I^c,K}\;\det W_{U,L^c}.
```

Let `T_L` have first the `rho` coordinate rows indexed by `I^c`, and
then the covector rows `(p^[k])^t` for `k` in `L^c`. Then

```math
 T_L F_{K\cup U}
 =\begin{pmatrix}
 F_{I^c,K}&F_{I^c,U}\\[0pt]
 0&W_{U,L^c}
 \end{pmatrix},
```

because every derivative of a zero remainder is zero. Consequently

```math
 \det(T_LF_{K\cup U})
 =\det F_{I^c,K}\det W_{U,L^c}.                 \qquad\text{(6)}
```

This identity handles an arbitrary kernel and arbitrary complementary
solutions. It does not require the individual solution columns to be
eigenvectors, or the zero-remainder space to have a special position.

### 3.2 Order accounting

The polynomial numerator identity `p^[k]=v_k/D^k` gives
`ord_0 p^[k]>=-k*nu` componentwise. Cauchy--Binet applied to (6)
therefore gives

```math
 \mathrm{ord}_0\,\det(T_LF_{K\cup U})
 \ge b_{q-e}-\nu\sum_{k\in L^c}k.
```

The selected remainders are Nilsson, so

```math
 \mathrm{ord}_0\,\det W_{E,L}
 \ge S-\sum_{k\in L}k.
```

Since `nu>=1` and `sum_(k in L) k>=h_e`, each term of the Laplace
expansion, after division by `det F`, has order at least

```math
 S+b_{q-e}-c-\nu h_\mu+(\nu-1)h_e.
```

Hence the polynomial numerator `N_I=D^h_mu det M_I` satisfies

```math
 \mathrm{ord}_0\, N_I
 \ge S+b_{q-e}-c+(\nu-1)h_e.                   \qquad\text{(7)}
```

Its degree is at most `mu*m+d*h_mu`. Equations (1) consequently hold
with

```math
 B_{\mu,e}=d h_\mu+c-b_{q-e}-(\nu-1)h_e.
```

Maximizing over `mu<=q` and `0<=e<=mu` gives the effective bound

```math
 \boxed{\displaystyle
 K_\wedge=d h_q+
 \left\lfloor\max_{0\le e\le q}
       \bigl(c-b_{q-e}-(\nu-1)h_e\bigr)\right\rfloor,\qquad
 c_\wedge=\max(2,K_\wedge+1).}                 \qquad\text{(8)}
```

The `e=0` term is zero by (5), so this formula automatically includes
empty families and has `K_wedge>=d*h_q>=0`.

Equivalently, put `U_e^dual=c-b_(q-e)`. Jacobi shows that `-U_e^dual`
is a lower bound for the entries of the fundamental matrix of the
`e`th exterior power of the dual system. Thus (8) can use direct
certificates for exterior powers of the dual system. It removes `qR`
and the trace loss as separate quantities, but it does not eliminate
the need for valid local information.

## 4. Simple poles and residue spectra

Suppose zero is a simple pole. Then `nu=1`. Let the eigenvalues of
the residue matrix be `lambda_1,...,lambda_q`, with multiplicities,
ordered by increasing real part.

The residue on the `j`th exterior power has eigenvalues equal to the
sums of `j` residue eigenvalues. Frobenius expansions, or their leading
power-logarithm coefficient equation, therefore show that every
`j`-minor of a fundamental matrix has order at least

```math
 b_j=\sum_{i=1}^j\mathrm{Re}\,\lambda_i.
```

This remains valid for repeated eigenvalues, logarithms, and
nonsemisimple residues. Since the sum of all real parts is `c`, (8)
becomes

```math
 \boxed{\displaystyle
 c_{\rm Fuchs}=
 \max\left(2,1+d h_q+
  \left\lfloor\sum_{i=1}^q
        \max(0,\mathrm{Re}\,\lambda_i)\right\rfloor\right).} \qquad\text{(9)}
```

In particular a nilpotent residue gives `c=max(2,1+d*h_q)`. Negative
residue eigenvalues no longer incur a penalty merely because some
coordinates have poles.

For implementation, a characteristic polynomial that splits over
`Q` supplies the spectrum by exact rational factorization. A nilpotent
residue is certified by characteristic polynomial `X^q`. These cases
cover the current simple-pole fixtures. For a nonsplit polynomial,
one may use fixed finite rational enclosures of the real parts, or
any other proved rational upper bound for the positive-real-part sum.
If `u_i>=Re(lambda_i)`, then
`V=sum_i max(0,u_i)` is a rational upper bound, and `floor(V)` is safe.
There is no need to determine the exact floor of an algebraic sum or
to refine intervals until their floors stabilize. The latter would
require special treatment when the exact sum is an integer. A
numerical approximation with an unchecked floor is not sufficient.
Retaining the older valid bound is also a terminating fallback.

The floor must be taken **after summing**. For the residue spectrum
`3/5,7/10,4/5`, take `A=diag(3/5,7/10,4/5)/z` and
`p=(1,1,1)^t`. The three basic remainders have `S=21/10`, while
`m=0`, `mu=3`, and the smallest admissible integer `tau` is one.
Formula (9) gives `c=3`, hence three allowed columns, as required.
Summing the three individual floors would instead give `c=2` and
only two columns, which cannot have rank three. This also exhibits
why the false real estimate `S<=mu*m+c-1` must not be asserted:
here `21/10>2`. Its integer version (1a) is correct.

## 5. Diagonal irregular systems

If `A=diag(a_1,...,a_q)`, let `c_i=res_0 a_i`. Direct integration gives
a diagonal fundamental matrix with entries

```math
 f_i=z^{c_i}\exp(Q_i(z^{-1}))u_i(z),
```

where `u_i` is a formal unit. Its nonzero `j`-minors have orders given
by sums of `j` diagonal residues. Thus `b_j` is the sum of the `j`
smallest `c_i`, regardless of the irregular exponential factors.

For `nu>=1`, write `s_e` for the sum of the `e` largest residues,
with `s_0=0`. Let `r_0` be the number of diagonal entries whose pole
order at zero is at most one. The Nilsson remainder image has dimension
at most `r_0`: group a remainder by its formal exponential factors
`Q_i`. Every group with `Q_i` nonzero must vanish if the remainder is
Nilsson. Such groups may cancel to zero but cannot generate a term
with exponential factor zero. Equivalently, projecting the solution
onto the `r_0` regular coordinates preserves each Nilsson remainder.
Thus `e<=r_0`, and formula (8) becomes the entirely rational computation

```math
 c_{\rm diag}=
 \max\left(2,1+d h_q+
   \left\lfloor\max_{0\le e\le r_0}
       (s_e-(\nu-1)h_e)\right\rfloor\right).       \qquad\text{(10)}
```

The `s_e` in this formula still uses the largest residues among all
coordinates. The proved refinement restricts the allowed dimension
`e`; it does not silently replace the exterior-power certificate by
one involving only the regular coordinates.

There is no BCY tower in this branch. In particular the current
irregular scalar and diagonal fixtures all give `c=2`. A sectorially
flat function such as `exp(-1/z)` is still not a nonzero Nilsson
remainder; the optimization does not change that hypothesis.

A scalar system with a genuine pole of order at least two has the
stronger universal shortcut `c=2`, regardless of its trace residue.
Indeed its nonzero solution has a nonconstant irregular exponential
factor, which multiplication by a nonzero polynomial cannot remove.
There are therefore no nonzero Nilsson remainders. If `p` is nonzero,
then `mu=1`, the family is empty, and `tau>=m+1`. At an ordinary point
the first nonzero covariant derivative has index equal to the zero
multiplicity of `p` there, at most `m`. The required rank conclusion
follows immediately with `c=2`. If `p=0`, it is the trivial rank-zero
case. This shortcut may precede (10).

## 6. Regular connections displayed with higher poles

The existing cyclic construction yields a matrix of covector columns
`G` and the rational gauge `S_0=G^(-t)` expressing a system solution
through a scalar solution and its ordinary derivatives. After the
scalar Fuchs test passes, use instead

```math
 S=S_0\mathrm{diag}(1,z^{-1},\ldots,z^{-(q-1)}).
```

The new coordinates are `(f,z f',...,z^(q-1) f^(q-1))`; their system
has a simple pole. Its residue eigenvalues are the roots of the
indicial polynomial. If `s` is the minimum entry valuation of `S`
and `ell` is a proved lower bound for the real parts of those roots,
then

```math
 R=\max(0,\lceil-s-\ell\rceil),\qquad\kappa=0  \qquad\text{(11)}
```

is a valid uniform coordinate-order bound. This avoids applying the
same `q-1` derivative loss to every inverse-gauge entry. Rational
indicial roots provide exact `ell`; otherwise a Cauchy root bound
remains available. The old local certificate remains valid as well.

Use (3) with the best verified local certificate. Formula (8) offers
an additional option: if `v_j` bounds all `j`-minor valuations of
`S` below, then `b_j=v_j+sum_(i=1)^j Re(lambda_i)` is valid by
Cauchy--Binet. The `v_j` can be computed from rational minors or from
the local Smith invariants. This extra calculation is not needed to
obtain the fixture improvements below.

## 7. Ordinary zero must remain a separate case

When `nu=0`, the sign used to minimize the selected derivative-index
sum in Section 3 reverses. The safe ordinary bound remains

```math
 c_{\rm ordinary}=\max(2,1+(d+1)h_q).           \qquad\text{(12)}
```

It cannot in general be replaced by `max(2,1+d*h_q)`. For example,
take `A=diag(0,1,2)`, `p=(1,1,1)^t`, and the three independent
remainders

```math
 1,\qquad e^z-1,\qquad(e^z-1)^2.
```

Here `m=tau=0`, `mu=e=3`, and `S=0+1+2=3`. The unrestricted rank
conclusion requires three columns, so the strict cutoff requires
`c>=4`. Formula (12) returns exactly four.

## 8. Expected constants for the thirteen existing fixtures

These are mathematical target values from the displayed certificates;
they should be compared with the eventual optimized implementation.

| Fixture | First routine | Optimized valid constant | Certificate |
|---|---:|---:|---|
| zero_rank2 | 2 | 2 | Ordinary branch |
| constant_rank3 | 4 | 4 | Ordinary branch; sharp for the strengthened statement |
| euler_positive_large | 2000001 | 1000001 | Positive residue `10^6` |
| euler_negative_large | 1000001 | 2 | Negative residue |
| bessel_rank5 | 26 | 11 | Residue spectrum `0,0,0,-1,-1`; `d=1` |
| polyexponential_rank7_T1 | 57 | 22 | Nilpotent residue; `d=1` |
| polyexponential_rank7_T64 | 57 | 22 | Same local residue and degree |
| regular_higher_pole2 | 9 | 2 | Euler gauge gives `R=1`; use (3) |
| regular_higher_pole3 | 12 | 3 | Euler gauge gives `R=2`; use (3) |
| regular_inverse_gauge_pole | 22 | 9 | (3); even the old `R=6` suffices |
| irregular_scalar | Compressed BCY integer | 2 | Scalar/diagonal formula |
| irregular_diagonal_rank2 | Compressed BCY integer | 2 | Diagonal formula |
| irregular_rational_height | Compressed BCY integer | 2 | Residue `1/10`; exact floor |

For the last higher-pole regular fixture,
`A=[[0,z^3],[z^-5,-3/z]]`, one has
`d=8,nu=5,c=-3,kappa=0,q=2`. With the already verified `R=6`,
`B_1=6-3+(8+1-5)=7`, while the empty-family budget is `d*h_q=8`.
Thus (3) gives `c=9` without any irrational-root approximation.

For the triangular fixtures `A=[[0,-N/z^(N+1)],[0,0]]`, `N=1,2`,
the Euler-scaled inverse gauge has minimum entry valuation zero and
the indicial roots are `0,-N`. Hence `R=N`, `d=N`, `nu=N+1`, and
(3) gives `c=N+1`.

All three existing irregular fixtures become elementary. A regression
suite must therefore retain a genuinely non-diagonal fallback case,
for example `A=[[0,1],[z^-3,0]]`, whose cyclic scalar equation is
`f''-z^-3 f=0` and fails the Fuchs test.

## 9. Scope of the improvement

The constants in (3), (8), (9), and (10) are proved upper bounds for
the same multiplicity/rank task. Whenever several independently
verified bounds apply, their minimum is again valid. The determinant
identities, exact floors, and endpoint cases are part of the proof;
finite fixture checks test their implementation and do not establish
the theorem by sampling.

The local-minor method is compatible with the formal solution and
zero-remainder framework in Fischler--Rivoal, Theorem A and Remark 1,
and Fischler's 2018 local arguments. The universal BCY branch remains
available when no smaller local certificate has been established.

## 10. Implementation status and verification scope

The frozen implementation is `multiplicity/optimized.py`. It embeds and
verifies the original `constant.py` certificate, preserving the original
routine and all thirteen historical certificate files. It implements:

- the unchanged ordinary-point bound;
- the retained-denominator bound (3), with the signed trace residue and
  separate empty-family budget;
- the simple-pole spectral bound (9), using exact rational root
  intervals/rectangles and multiplicities, and flooring the summed upper
  bound rather than the individual eigenvalue contributions;
- the Euler-scaled cyclic gauge (11), checked by an exact differential
  gauge identity and the indicial polynomial;
- the diagonal irregular bound (10), with the dimension of the regular
  exponential sector, including the scalar irregular constant two;
- an improved compressed BCY fallback for genuinely non-diagonal
  irregular systems. When a signed offset would require subtraction in
  the original nonnegative expression format, this branch replaces that
  offset by its nonnegative part and records the resulting weakening.

Each recorded candidate has its own verified data. Candidate selection
uses exact integer comparison, bounded materialization where needed, or
the proved termwise comparison with the baseline. In particular the
selected bound never exceeds the recorded baseline. The presence of a
baseline BCY expression in a diagonal certificate is for comparison; the
selected elementary diagonal bound does not mathematically invoke BCY.

`multiplicity/optimization_tests.py` has thirteen test methods covering
twenty-one specified systems. The corresponding twenty-one input and
certificate pairs, together with the summary, are recorded in
`multiplicity/optimized_certificates/`. The checks include the original
thirteen systems, fractional spectral rounding, complex and irrational
residue roots, the nonzero inverse-gauge pole, diagonal systems with no
Nilsson sector, genuinely non-diagonal irregular fallbacks, and rejection
of altered certificates. The independent review checked the formulas,
matrix orientations, root-enclosure accounting, integer rounding,
compressed comparison, and verification paths. These are finite
software and identity checks, not formal verification of the theorem.

The fully general exterior-minor formula (8) is proved in this note,
but the routine does **not** automatically construct exterior-power
certificates for an arbitrary system. Its implemented uses are the
simple-pole spectrum and the explicit diagonal local factors. The
additional arbitrary-gauge exterior-minor/local-Smith refinement
described in Section 6 is also not implemented. Finally, this package
implements the multiplicity subroutine, not the complete canonical-module
selection and all-height E-value constant algorithm.
