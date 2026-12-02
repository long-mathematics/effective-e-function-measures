# Release audit: arithmetic, quantitative endgame, and exponential examples

Audit date: December 2, 2026. Starting checkpoint:
`dd5f092717e4e9b44c4246c8830791a1b01224fb`.

This is a fresh AI-assisted adversarial mathematical and code review. Earlier
audit conclusions were not used as premises. The scope is
`paper/sections/effectivity.tex` apart from its included multiplicity
subsections, `quantitative/threshold.py` and its tests, the two baseline
exponential proofs, and the optimized selected-exponential proof and checker.
The canonical-module and multiplicity arguments have separate release audits.
This record is not independent human peer review or formal verification.

## Outcome

No substantive error was found in the audited mathematical statements,
constants, threshold implementation, or selected-exponential checker.
Three small exposition fixes and one optional clarification were sent to the
integrating editor:

1. The error term
   `2*C_delta^(N+2)/(N+1)!` corresponds to truncation **through degree N**.
   Replace the ambiguous words “after N terms.”
2. Describe the desingularization operations as linear combinations with
   coefficients in `Q[z]`, followed by entire division at nonzero apparent
   singularities. Constant rational combinations alone are unnecessarily
   restrictive when a pole is not rational.
3. State the elementary explicit successive-parameter estimate used in the
   optimized example:
   ```math
   \frac{M\log M-(M-1)\log(M-1)}
        {(M-1)\log(M-1)}
   \le \frac4{M-1}\qquad(M\ge3).
   ```
   It implies the asserted threshold `M >= 1+4/eta`. The general endgame
   proves existence and monotonicity of its least step threshold, but does
   not itself display this coarse explicit bound.
4. For the selected example, clarify that the projected jets have complex
   rank three and rational entries, hence rational rank three. The constant
   projection from the unnormalized component functions includes factors
   `exp(w)`; the entries of the projected derivative vectors at one are
   nevertheless rational.

These changes do not alter any theorem, numerical constant, or certificate.
They should be checked in the final integrated release source.

## 1. Certified input and arithmetic propagation

The supplied coefficient and common-denominator bounds are genuine input
hypotheses. The proof does not infer them from an E-function membership
promise. The derivative bounds follow from
`nu+j+1 <= (nu+1)(j+1)`. Products use the binomial convolution, while
simultaneous denominator bounds are obtained by multiplying the finitely
many bounds. Polynomial multiplication is included among these operations.

For entire division `h=g/p` with `p(0) != 0`, coefficient induction gives
the divisor
`Delta_nu * p(0)^(nu+1)` for all coefficients through index `nu`.
Its size is bounded by `(D*abs(p(0)))^(nu+1)`. On a circle beyond twice
all root moduli, the integral polynomial has modulus at least one.
Cauchy's bound with radius `nu/C` for large indices and the fixed radius
`R0` for small indices proves the displayed
`C_h=C*3^(C*R0)`. The constant-polynomial and index-zero cases also satisfy
the same estimate.

Evaluation at one proves functional independence of the selected input
functions: a coprime polynomial relation would force every coefficient to
vanish there. Extending constants to the complex numbers does not change
the rank of the rational coefficient equations of a relation of fixed
degree.

The external effective basis and desingularization interfaces were checked
against [Fischler–Rivoal, final 2023 version, Lemma 1 and Proposition 1](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/iaeff.pdf),
and the preservation of the coefficient field, the coordinate one, and the
regular singularity at zero against
[Fischler–Rivoal, Proposition 2](https://arxiv.org/pdf/2312.12043v2).
The resulting gauge is polynomial in the direction from the new entire
system to the original functions. The proof's arithmetic propagation is
valid for rational-polynomial combinations and entire division by the
minimal polynomial of a nonzero apparent pole, after clearing rational
coefficients. These divisors have nonzero constant term.

## 2. Constants after fixing the rational module

The reduction matrix has explicitly specified E-function entries. Its
rank at one is the remainder rank, and any nonvanishing minor of that
size gives the adjugate reduction identity. This interface agrees with
[CFR, Sections 5.1–5.4](https://hexagonmath.org/pdf/2612.00136v1).
No numerical test of equality and no transcendental basis of pairings is
required.

The order loss can be obtained from a cyclic scalar equation for the
regular singular dual system. If its exponents have real parts at least
`mu0`, its first `m+1` derivatives have orders at least `mu0-m`.
Adding the minimum inverse-gauge valuation and rounding down therefore
bounds all adjoint entries, including logarithmic terms. The choice
`mu<=0` ensures that both homogeneous degrees `D` and `D-1` have
order at least `D*mu`. The reduction identity gives exactly
`c2=ord_0(delta0)-D*mu`.

The nonvanishing-radius search terminates because its selected minor at one
is known nonzero by an exact relation decision. The tail estimate and
derivative majorant justify
`r0=min(1/2,ell0/(2*B_delta))`. Bounding the normalized adjoint equation
along straight segments in this disk uses no local-to-global connection
matrix.

The two analytic constants were checked directly:

- `A1>=9*r*B_C` follows from
  `sum_(nu<M) 2^nu/nu! < exp(2) < 9`.
- The reduction identity has `e^2` summands, inverse minor at most
  `2/ell0`, and the stated E-series tail. This gives
  `A2>=2*e^2*B_alpha*B_Y*r*C*3^(4*C)/ell0`.
- The Siegel box uses a common denominator for the entire collection of
  E-functions. Its constant `C0=(4*C^2)^(r^2)` and its rank-free equation
  count agree with CFR's stated bound.
- The factorial and powers of `d_B` clear the derivative recurrence at
  one. Using the common endpoint `k0` in the factorial and radius factors
  is an enlargement for every actual index `k<k0`.

## 3. Numerical threshold

I rederived the threshold without using the software:

```math
\alpha=r/e-1/Q,\quad
t=e/Q+\delta/8,\quad
\nu=\alpha-\delta/8,
```
```math
\sigma_H=\delta-t,\qquad
\sigma_E=\nu-1-t-n+2\delta.
```

Positive margins imply `0<t<delta<=1/2` and `nu>n>=1`. The canonical
`Q=ceil(2(e+1)/delta)` gives margins at least `3*delta/8` and
`delta/4`. If `f` is the largest possible fractional part of
`alpha*M`, then

```math
k_0=(e/Q)M+e\{\alpha M\}+ec_2+c_1-1.
```

The stated linear cutoff gives `k0<=t*M<M` and `K>=nu*M>=M`.
The exact identity
`floor(alpha*M)-n*(M-1)=floor((alpha-n)*M)+n` proves the integer rank
cutoff. The upper bound on `K` gives the Siegel condition.

The coefficient bound is
`(M^M)^(1+t)*G_H^M`. In the error estimate,
`M*(M-1)!=M!` removes an unnecessary factor; `K! >= (K/exp(1))^K`,
`K>=nu*M>=M`, and `K<=r*M` give
`(M^M)^(1+t-nu)*G_E^M`. The positive-margin comparisons normalize both
bounds for every later `M`.

The implementation uses the equivalent exact integer-root formula for
`M^(u/v)>=a/b`. Its verifier checks the asserted boundary and failure
at the predecessor, not another call to the producer's search. Input
parsing rejects floats and executable expressions. The finite candidate
selection minimizes `M_star` for fixed `delta,eta`; this also maximizes
the stated constant among those candidates. No global optimization or
upstream module certification is claimed.

## 4. Determinant endgame

The condition on `delta` is exactly the strict inequality
`b/a<n+epsilon`, where `a=1-(n+1)*delta` and `b=n*(1+delta)`.
It leaves positive independent step slack.

The function
`x*log(x)/((x-1)*log(x-1))` decreases to one because the logarithmic
derivative of `x*log(x)` decreases. Thus the exact step predicate has a
least threshold and remains true thereafter. The subtraction by one in
`M_star=max(M1,2,J_eta-1)` is correct: the step is used only when
`M>M_star`.

The real-cube determinant maximum occurs at a sign matrix. Such a
determinant is divisible by `2^(n-1)`; combining this with Hadamard and
the permutation bound proves the displayed integer `J_n`. The cofactors
remain real after replacing the zeroth column by the scalar products, so
this improvement does not silently impose a new condition on the target
values. The distinct counts `D0=J_n` and `D1=n*J_n` are correct.

The least-parameter argument covers both branches. At `M=M_star`,
rounding the whole product `M_star*b` produces a rational weakening.
For `M>M_star`, minimality and the step bound give
`L^b<(2*D1*H)^gamma`. Both resulting constants are valid for all
nonzero integer vectors, including height one.

## 5. Baseline exponential foundations

### The closed tuple

For `p_(m,j)=t^j[t(t-1)(t-2)]^m/m!`, the derivatives at `0,1,2`
are integers: each root has multiplicity at least `m`, and every
nonzero derivative contributes `r!/m!`.

The integral representation of the derivative sum is obtained by repeated
integration by parts. Consecutive column differences give integration over
`(0,1),(1,2),(2,infinity)`; the Vandermonde and the cubic factors have
constant nonzero sign on that product. The matrix is therefore nonsingular.

On `[0,2]`, the cubic has magnitude at most `2/(3*sqrt(3))<1/2`.
For the growth bound, use
`t^j*abs(t(t-1)(t-2))^m <= (t+2)^(3*m+j)` on `t>=0` and shift
the gamma integral. This proves both displayed integral estimates.
The least `m` condition implies `m>=4`, absorbs the two error terms,
and gives the specified coefficient of `H^-3`. Its ratio crosses one
between indices five and six. Independent exact arithmetic reproduced

```math
c_6=\frac1{16019107872768}.
```

### The selected-tuple pivot argument

At weight `w`, let `U_w` be the span of polynomial coefficient vectors
in the output space. Its ambient directions are the available members of
`{u_w,u_(w+1)+u_(w+2),u_(w+3)}`. Their disjoint supports imply
`q=sum dim(U_w)`; distinct exponential weights give
`s=dim(sum U_w)`.

The possible highest pivots of `U_w` are `w,w+2,w+3`, so every pivot
of the sum occurs in at most three weights. If equality `q=3*s` held,
the least pivot `j` would supply both `u_j` and
`alpha*u_(j-2)+u_(j-1)+u_j` in the sum. Subtraction gives the smaller
pivot `j-1`. At the lower boundary the required `B_0` column is
absent, so equality is impossible there as well. Thus `q<=3*s-1` for
every nonzero polynomial packet, including all boundary cases.

The baseline Wronskian and tail estimates are valid; its jet endpoint
`17*M-6*K+289` is conservative. The particular threshold `222000`
ensures `K-T>=113*M/40`. The old double-exponential weakening and its
two height branches were checked directly.

## 6. Optimized selected-exponential proof and checker

For the new packet the nonnegative equation row sums justify the smaller
pigeonhole box. The ratio of equations to deficit is at most `703`,
and the logarithmic margin is `11*M/120-703`. The proper-rank ratio
is at most `41/14`, strictly below `703/240` by `1/1680`.

The Wronskian degree is at most `44*(M-1)`. Fifteen independent
remainders contribute the derivative-index loss
`29+...+43=540`. Adding the maximum original derivative index `43`
after differentiating the determinant gives exactly
`T=44*M-15*K+539`.

The projected jets are integral after multiplication by `(M-1)!` and
have rank three. Direct differentiation gives the height prefactor
`15*exp(1)<45`. The normalized remainders have coefficients at most
`4*B*16^ell`; the tail ratio is at most one half when `K-T>=31`.
The factor `8*sum_(j=1)^15 exp(j) < 2^28` correctly restores the
normalization constants.

All integer absorptions yield the stated exponents `4119` and `4131`.
Independent exact arithmetic reproduced

```math
\omega=\frac{42551539480463}{51953700000000},\qquad
\Gamma=\frac{106378801063788}{42551539480463},\qquad
\frac52-\Gamma=\frac{95274739}{85103078960926}>0,
```

and `2*u*L0=354596`. The cofactor counts are `2` and `4`, hence the
correct absorption threshold is `8*H`. Both height branches prove

```math
c_{15}=2^{-(2+354596\,2^{173179})}>2^{-2^{173198}}.
```

The checker uses only exact integers and fractions. Its period is 240,
with exact shifts
`K->K+703`, `log2(B)->log2(B)+988440`,
`T->T+15`, and `K-T->K-T+688`.
Every tested continuation is a known affine or quadratic polynomial in
the period index; the pigeonhole quadratic coefficient is `330`.
Thus the all-parameter conclusion rests on these algebraic identities,
not empirical extrapolation from a finite scan.

The code does not construct the enormous auxiliary vector, materialize the
final rational denominator, implement the canonical-module selection, or
formally verify the analytic lemmas. Its metadata correctly states those
boundaries. Full regression execution and deterministic-file comparison are
the integrating editor's separate release checks; this audit did not
duplicate those suites.
