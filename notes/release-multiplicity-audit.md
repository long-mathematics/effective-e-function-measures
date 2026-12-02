# Release audit: multiplicity constants and their optimization

Date: 2 December 2026.

Scope: `paper/sections/multiplicity.tex`,
`paper/sections/multiplicity-optimization.tex`, `multiplicity/constant.py`,
`multiplicity/optimized.py`, and the associated certificate interfaces and
optimization checks. The release coordinator supplied baseline commit
`dd5f092717e4e9b44c4246c8830791a1b01224fb`; this checkout was restored from
that baseline without Git metadata, so the commit identifier was not
independently recovered with Git.

## Result and limits

No release-blocking mathematical or implementation defect was found in
this scope. The numerical output is an explicit multiplicity/rank constant
for a rational differential system. The reviewed routines do not compute
the final all-height Diophantine constant of the full manuscript, and do
not claim global optimality of the selected multiplicity constant.

This is an internal, AI-assisted mathematical and source-code review. It
is not external peer review or formal proof verification. The review
rederived the arguments below; prior audit sign-offs were not treated as
proof. The release coordinator is responsible for recording the complete
test-suite execution separately. This note records code and test-design
inspection, source verification, and mathematical checks, without
claiming a separate full-suite run by this reviewer.

## Primary-source verification

The original Bertrand–Chirskii–Yebbou paper was downloaded from
<https://www.numdam.org/item/AFST_2004_6_13_2_241_0.pdf>.
Printed pages 252 and 259 were rendered and visually inspected, including
the nested exponents and scalar-to-system correction. Printed page 246
was checked for the height definition. PDF page numbers are respectively
13, 20, and 7.

| Source location | Checked interface |
| --- | --- |
| BCY, Remark 1.5, printed p. 246 | The height uses the monic minimal polynomial denominator and the common coefficient denominator, together with coefficient moduli. |
| BCY, §3, printed p. 252 | Their local order quantity controls every solution coordinate. It is not merely the scalar equation's exponent bound. |
| BCY, §3.2, printed p. 259 | For source rank \(m\), degree \(q_0\), and field degree \(\kappa_0\), the scalar-exponent bound is at most \((2H(A))^{(2\kappa_0(q_0+1)m)^{(2(q_0+1)m)^{7m}}}\). The system correction is \(5(q_0+1)m^2\). |
| Fischler, *Shidlovsky's multiplicity estimate and irrationality of zeta values*, §3.1, <https://www.imo.universite-paris-saclay.fr/~stephane.fischler/caract.pdf> | The local Picard–Vessiot transfer provides the comparison with formal solution spaces. |
| Fischler–Rivoal, *Rational approximations to values of E-functions*, Theorem A and Remark 1, <https://arxiv.org/pdf/2312.12043v2> | The cited multiplicity interface allows nonzero zero-remainder dimension. The direct proof here supplies its own explicit constant and a stronger one-point range in the parameter \(\tau\). |

For BCY substitute \(m=q\), \(q_0=d_{\mathrm B}\), and
\(\kappa_0=1\). With \(a=2(d_{\mathrm B}+1)q\), the manuscript's
\((2H_{\mathrm B})^{a^{a^{8q}}}+5(d_{\mathrm B}+1)q^2\) is a safe
enlargement. No inference from the final Shidlovsky constant alone is
needed.

Local review copies and rendered pages were saved under
`tmp/release-sources/`; those temporary files are evidence for this review,
not manuscript dependencies.

## Baseline multiplicity lemma

The reviewed statement uses the full zero-remainder solution space of
dimension \(\rho\), puts \(\mu=q-\rho\), and allows any independent
family of nonzero Nilsson remainders, including an empty family. The
ordinary evaluation point must differ from zero.

### 1. Cyclic rank and formal lifting

The first dependence in the recursion
\(p^{[k+1]}=(\partial+A^{\mathsf t})p^{[k]}\) makes the span of the
previous columns stable. Its first \(\mu\) columns have rank \(\mu\):
at a generic ordinary point the kernel of their transpose consists
exactly of initial values whose remainder is zero. Ordinary uniqueness
for the scalar cyclic equation proves the converse implication.

This same rational kernel is an invariant submodule. In a common full
formal solution extension with constant field \(\mathbb C\), its
solution dimension is its rank, \(q-\mu\). The remainder map therefore
surjects onto the \(\mu\)-dimensional scalar solution space. Independent
convergent Nilsson remainders have independent formal expansions and can
be lifted, then completed with the entire zero-remainder space to a
fundamental matrix. This establishes the required adapted matrix without
assuming convergence of arbitrary irregular formal solutions.

### 2. Fundamental-matrix minors

Let \(h_\mu=\binom\mu2\). In the adapted fundamental matrix the
nonzero block of remainder derivatives has determinant order at least

\[
S-(\mu-e)R-(\kappa+1)h_\mu.
\]

The complementary minor in Jacobi's identity has size \(\rho\), not
zero, and contributes a loss of at most \(\rho R\). The determinant
equation gives generalized order
\(c_{\rm tr}=\operatorname{res}_0\operatorname{tr}A\) for
\(\det F\). Its scalar exponential factor makes division legitimate
in the order estimate. Thus every nonzero maximal minor satisfies

\[
\operatorname{ord}_0\Delta
\geq S-(q-e)R-c_{\rm tr}-(\kappa+1)h_\mu.
\]

The baseline's replacements \(q-e\leq q\) and
\(c_{\rm tr}\leq C\) are safe. Products and sums of generalized local
expressions do not lower these bounds; cancellations only increase the
order. Equal exponential parts must, as usual, be collected before
reading a generalized order. No positivity assumption on the trace
residue is used in the unrounded identity.

### 3. Denominators and the degree budget

With \(D\) the minimal monic common denominator and \(P=DA\),

\[
p^{[k]}=v_k/D^k,\qquad
v_{k+1}=Dv_k'-kD'v_k+P^{\mathsf t}v_k,
\qquad \deg v_k\leq m+kd.
\]

Accordingly \(D^{h_\mu}\Delta\) is polynomial of degree at most
\(\mu m+dh_\mu\). The count includes all derivative-denominator
powers. At an ordinary point \(\alpha\), minimality of \(D\) ensures
\(D(\alpha)\ne0\). The assumption \(\alpha\ne0\) permits distinct
zero multiplicities at zero and at \(\alpha\) to be subtracted from
the same polynomial degree.

### 4. Rank, strict indices, and unrestricted tau

Let \(t\) be the least order at \(\alpha\) of the nonzero maximal
minors. The degree estimate gives

\[
t\leq\mu m-S+K\leq\tau-\mu+K.
\]

An analytic fundamental matrix normalized to the identity at
\(\alpha\) converts the columns into derivatives of an analytic
vector. Differentiating its first-\(\mu\)-column exterior product
\(t\) times yields rank \(\mu\) using derivatives through index
\(\mu-1+t\). Since this index is at most \(\tau+K-1\), it lies
strictly below \(\tau+c_{\rm mult}-1\) for
\(c_{\rm mult}=\max(2,K+1)\). Larger minors vanish identically,
giving equality of rank, not merely a lower bound.

This proof uses no upper bound on \(\tau\). Such a bound in an
external version of Theorem A need not be imported into this direct
one-point proof. For \(\mu=0\), the polynomial vector is zero, the
selected family is empty, and the hypothesis forces \(\tau\geq0\).
All stated conclusions then hold.

## Terminating local-data procedure

| Branch | Audited reason for its local bound and termination |
| --- | --- |
| Ordinary zero | Every formal solution is holomorphic; \(R=\kappa=0\). |
| Simple pole | A leading Frobenius coefficient is a residue eigenvector. Logarithms and resonance do not create an exponent below the least residue real part. The absolute row norm bounds all eigenvalue moduli. |
| Higher pole, scalar Fuchs test passes | The ordinary point search has at most \(\deg D+1\) trials. The cyclic row is constructed in exactly \(q\) jet corrections, with \(G(b)=I\). The Fuchs inequalities, indicial polynomial, Cauchy root bound, and inverse-gauge pole bound are finite rational calculations. |
| Fuchs test fails | The source-checked BCY expression provides \(R\); the maximum matrix pole order \(p_0\) gives \(\kappa=p_0-1\). No search over possible multiplicity constants is made. |

For the exponential-slope inequality, choose a formal exponential block
with least component order \(r\) and positive slope \(s\). Its
derivative has leading vector order \(r-s-1\), while multiplication
by \(A\) has order at least \(r-p_0\). Hence \(s+1\leq p_0\).

The cyclic-vector transpose convention is explicitly reconciled in the
manuscript. The program stores derivative columns rather than the
paper's derivative rows, and stores the inverse transpose of that column
matrix as the inverse scalar gauge. The verifier checks the differential
gauge identity, not merely a determinant or evaluation.

## Optimization propositions

### Signed trace, denominator order, and integer floors

Retaining \(v=\operatorname{ord}_0D\) and the signed trace gives

\[
B_1=(q-1)R+c_{\rm tr}+(d+\kappa+1-v)\binom q2.
\]

For a nonempty family, \(q-e\leq q-1\), and
\(d+\kappa+1-v\geq0\), since \(d\geq\deg D-1\geq v-1\).
The larger rank therefore bounds all smaller ranks. Flooring \(B_1\)
is valid only after applying the estimate to the integer quantities
\(L-\mu m\), \(\mu-\tau\), and \(t-\tau+\mu\). The manuscript
does precisely this; it does not claim the corresponding false bound
for a nonintegral real sum \(S\).

For an empty family, \(S=0\) and the hypothesis gives
\(\tau\geq(m+1)\mu\). The raw numerator-degree estimate gives the
separate term \(K_0=d\binom q2\). Its inclusion is essential and is
correct in both the statement and code. Taking the minimum of several
valid constants preserves the integer-budget and rank properties.

### Euler-weighted inverse gauge

The inverse gauge must multiply Euler-scaled derivatives. In row-matrix
notation it is

\[
H=G^{-1}\operatorname{diag}(1,z^{-1},\ldots,z^{-(q-1)}).
\]

If \(\underline\lambda\) bounds below the real parts of the indicial
roots and \(u_H\) is the least nonzero entry valuation, then
\(R=\max(0,\lceil-\underline\lambda-u_H\rceil)\) is valid.
Euler-scaled derivatives preserve the lower exponent bound, including
logarithmic terms. Omitting the column weights would be incorrect.
The implementation includes them and checks the resulting Euler
differential gauge identity and residue characteristic polynomial.

### Exterior spectral bound at a genuine simple pole

The selected dual columns of the adapted fundamental matrix span an
\(e\)-dimensional part of the \(\mu\)-dimensional recursion space.
In the \(\mu\)-fold wedge, a surviving term uses exactly \(e\)
selected dual columns: more would be dependent, and fewer would require
too many vectors from the complementary \((\mu-e)\)-dimensional
space. Replacing the latter vectors by the original recursion columns
only introduces vanishing terms.

The selected dual exterior minor has lower order minus the sum of the
\(e\) largest residue real parts. Selected remainder derivatives lose
their derivative indices; the other columns lose at most those indices
because the pole is simple. The total index loss is \(h_\mu\),
which is canceled by \(D^{h_\mu}\), since \(v=1\). The sum of the
positive residue real parts bounds every such partial sum. This proves
the spectral constant with the floor taken after summation.

The proof applies only at a genuine simple pole. The implementation
retains the ordinary-point branch. The ordinary example
\(A=\operatorname{diag}(0,1,2)\), \(p=(1,1,1)^{\mathsf t}\)
requires three columns for the independent remainders
\(1,e^z-1,(e^z-1)^2\); it correctly requires \(c\geq4\), rather
than the singular formula's putative value 2.

### Diagonal and scalar irregular shortcuts

For a diagonal system, local solution factors have the form
\(z^{a_i}\exp(Q_i)\) times units. Different nonzero exponential
parts are independent. Their cancellation can remove an irregular
part, but cannot create an additional Nilsson part. Thus the selected
Nilsson dimension is at most the number of diagonal entries with pole
order at most one. The exterior bound uses only these permitted
dimensions and includes dimension zero.

For a scalar irregular system only the empty family is possible, and
\(c=2\) is valid. This does not assert that a local order bound
\(R=0\) exists. For a scalar regular-singular system the optimized
constant is \(\max(2,1+\lfloor\operatorname{res}_0A\rfloor)\).
The claimed scalar sharpness follows from
\(p=(z-\alpha)^{n-1}\), where
\(n=\lfloor\operatorname{res}_0A\rfloor\geq1\): its first nonzero
ordinary-point derivative has index \(n-1\), exactly checking the
strict cutoff.

## Implementation and certificate review

The baseline parser accepts literal exact rational coefficients only.
Rational functions are canceled before computing valuations,
denominators, residues, or ordinary-point values. Residues are computed
by finite series division. The denominator is the monic polynomial lcm
of reduced entry denominators. The BCY height uses a common coefficient
denominator, not a maximum of individual denominators.

The baseline verifier reconstructs input-dependent degree, residue,
height, and local data. It verifies supplied cyclic columns, their
ordinary normalization, the inverse gauge, the scalar annihilator, and
the differential gauge identity. It need not rerun the cyclic search.
The baseline arithmetic expression is checked against the reconstructed
formula; large integers can remain compressed exactly.

The optimized verifier first verifies the baseline certificate, then
reconstructs the candidate data and selected constant. Spectral root
isolation uses exact rational intervals or rectangles. Squarefree
factors are isolated separately and root multiplicities are restored;
the total count is checked. A fixed rational upper bound for the sum of
positive real parts suffices, so the algorithm does not require an
undecidable precision loop at an integer boundary. Signed offsets are
rounded in the correct direction. In the compressed BCY branch a
negative offset is weakened to zero for the nonnegative expression
format, which is safe and still no larger than the baseline formula.

The selected finite candidate is compared exactly with a materializable
baseline. The bit-cap overflow logic is sound for the generated
nonnegative expressions, whose power bases are at least two and whose
generated products have no uncanceled zero factor. The fallback
comparison uses a proved term-by-term inequality between expressions,
not floating-point size estimates.

The inspected optimization tests cover: the ordinary counterexample;
flooring after rather than before summation; fractional scalar strict
indices; inverse-gauge losses; repeated eigenvalue multiplicities;
complex and irrational eigenvalues; diagonal irregular Nilsson
restrictions; genuinely nondiagonal irregular fallback; negative trace;
input mismatch; and tampered gauges, root intervals, multiplicities,
constants, and baseline data. These are appropriate finite checks of
implementation and boundary cases; they do not substitute for the
general arguments above.

## Release disposition

No manuscript or code change was required by this audit. The release
may describe the multiplicity routine as explicit, terminating, and
accompanied by checkable exact certificates, subject to the mathematical
dependencies and implementation scope stated above. The release should
retain the distinctions between a multiplicity constant and a final
Diophantine constant, between exact compressed output and practical
materialization, and between this internal review and external review.
