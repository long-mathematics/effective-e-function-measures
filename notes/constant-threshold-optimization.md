# Exact optimization of the final thresholds

## Scope and status

This note records the changes to the fixed-module rank interface, the numerical
threshold, and the determinant endgame. It also specifies the executable
`quantitative.threshold` routine. The routine starts with **already certified
numerical bounds for a fixed module**. It does not construct the module, certify
E-function input, or compute the missing auxiliary constants in the concrete
Bessel and polyexponential examples. Its checked example packets are explicitly
conditional numerical experiments.

The qualitative equality-of-slopes argument, including its minimal-rank choice,
is unchanged. The quantitative rank proof no longer needs equality of slopes.
The existing theorem/equation labels used by other manuscript sections are
retained, except for the obsolete second rank-threshold equation, which had no
external references.

## 1. The smaller full-target-rank condition

Let the fixed rational module have rank `r`, remainder rank `e`, and maximal
slope among its own nonzero admissible submodules. Let `p` have degree at most
`M−1`, and let its cyclic module have ranks `r′,e′`. Its zero-remainder dimension
is `rho=r−r′`; this dimension is retained throughout.

The explicit multiplicity argument gives the following **integer-budget**
inequality for the independent remainders, each of order at least the integer
`kappa=K−c2`:

```math
 e'\kappa\le (M-1)r'+c_1-1.
```

This formulation remains valid when an optimized multiplicity calculation has a
real order budget `B` and uses `c1≥floor(B)+1`. Indeed, the integer `e′kappa` is
bounded by `(M−1)r′+B`, so taking the integer part proves the displayed bound.
There is no assertion that an arbitrary real sum of orders is bounded by
`(M−1)r′+c1−1`.

It is enough to require

```math
 K\ge n(M-1)+c_2+c_1.
```

If `r′/e′≤n`, the lower order bound would imply

```math
 ne'(M-1)+e'c_1\le e'\kappa
 \le ne'(M-1)+c_1-1,
```

which is impossible because `e′≥1`. Thus `r′/e′>n`.

Put `tau=Mr−e kappa`. The Siegel condition gives `tau≥0`, while maximality gives

```math
 Mr'-e'\kappa
 \le\frac{e'}e(Mr-e\kappa)
 =\frac{e'}e\tau\le\tau.
```

The unrestricted ordinary-point rank bound therefore applies to the **same
ambient system and same c1**. Its derivative rows span the cyclic fibre, and
the slope–fibre inequality forces the projected target dimension to be `n+1`.
The derivative cutoff remains `k0=tau+c1−1`; all coefficient/error estimates
remain the fixed-module estimates already established in the manuscript.

Consequences:

- The numerical rank argument needs no bound involving the ambient rank `s`.
- It needs no upper restriction on `tau`.
- It needs neither `rho=0` nor equality of ambient and cyclic slopes.
- The canonical maximal-rank choice still serves descent/computability; its
  full strength is not needed by this rank transfer.

## 2. Exact normalization margins

Assume `0<delta≤1/2`, `lambda=r/e≥n+1−delta`, and set `c=e c2+c1`.
For a candidate positive integer `Q`, put

```math
\begin{aligned}
 \alpha&=\lambda-1/Q,&t&=e/Q+\delta/8,&\nu&=\alpha-\delta/8,\\[0pt]
 \sigma_H&=\delta-t,&
 \sigma_E&=\nu-1-t-n+2\delta.
\end{aligned}
```

Require both margins to be positive. The canonical choice
`Q=ceil(2(e+1)/delta)` always works: its margins are at least `3delta/8` and
`delta/4`. A finite candidate list may improve the result. No global optimum
over all integers `Q` is claimed.

If `v` is the denominator of `alpha` in lowest terms, let `f=1−1/v`. For every
integer `M`, the fractional part of `alpha M` is at most `f`, exactly. Define

```math
\begin{aligned}
 R_B&=d_B/r_0,\\[0pt]
 G_H&=d_\beta A_1R_BC_0^Q,\\[0pt]
 G_E&=d_\beta A_2R_BC_0^Q(3C_1)^r,\\[0pt]
 M_{\rm lin}&=\max\left\{2,
 \left\lceil\frac{c_1+c_2-n}{\alpha-n}\right\rceil,
 \left\lceil\frac{8(c-1+ef)}{\delta}\right\rceil\right\}.
\end{aligned}
```

The first nontrivial cutoff is exact for the integer rank requirement:

```math
 \lfloor\alpha M\rfloor-n(M-1)
 =\lfloor(\alpha-n)M\rfloor+n.
```

The last cutoff gives `k0≤tM<M` and `K≥nu M≥M`, where
`K=floor(alpha M)` and `k0=rM−eK+c−1`.

The fixed coefficient and error bounds imply

```math
 \mathcal H\le (M^M)^{1+t}G_H^M,
 \qquad
 \mathcal E\le (M^M)^{1+t-\nu}G_E^M.
```

In the error bound the exact cancellation `M(M−1)!=M!≤M^M` removes the former
artificial factor `2` from `G_E`. The remaining estimates are the elementary
factorial lower bound `K!≥(K/exp(1))^K`, `exp(1)<3`, and `K≤rM`.

The threshold is the least integer

```math
 M_1\ge M_{\rm lin},\qquad
 M_1^{\sigma_H}\ge G_H,\qquad M_1^{\sigma_E}\ge G_E.
```

These monotone predicates imply the old normalized bounds for **all** later
integers `M`, not just the tested boundary value:

```math
 \mathcal H\le(M^M)^{1+\delta},\qquad
 \mathcal E\le(M^M)^{-(n-2\delta)}.
```

### Exact arithmetic and termination

For positive reduced rationals `sigma=u/v` and `G=a/b`,

```math
 M^\sigma\ge G\iff M^u b^v\ge a^v.
```

The routine computes the least such integer by the equivalent integer-root
formula

```math
 \left\lceil\sqrt[u]{\left\lceil a^v/b^v\right\rceil}\right\rceil.
```

Integer Newton iteration is used, with exact power checks at termination.
The verifier does not rerun this search: it checks the predicate at the claimed
integer and its failure at the predecessor. It then checks the maximum with
`M_lin`, the rank/Siegel inequalities, and the derivative/order bounds.

## 3. Independent endgame slack and cofactor bounds

Put `d=n+1`, `p=n+epsilon`, `a=1−d delta`, and `b=n(1+delta)`.
The necessary available slack for this endgame is the strict inequality
`b/a<p`, equivalent to

```math
 0<\delta<\frac{\varepsilon}{n+(n+1)(n+\varepsilon)}.
```

Choose an independent rational `eta>0` with
`gamma=(1+eta)b/a≤p`; the default is half the available gap,
`eta=(p a/b−1)/2`. When the module has slope at least `n+1`, the default
normalization is half the displayed upper bound for `delta`. For a smaller
supplied slope the routine chooses the midpoint between its nonnegative slope
loss `max(0,n+1−lambda)` and that upper bound, if this interval is nonempty.

Let `J_eta` be the least integer `J≥3` satisfying

```math
 J^J\le ((J-1)^{J-1})^{1+\eta}.
```

The ratio `x log x/((x−1)log(x−1))` decreases to `1` for `x>2` because the
logarithmic derivative of `x log x` is decreasing. Thus doubling and bisection
terminate. If `eta=u/v`, comparison means
`J^(vJ)≤(J−1)^((u+v)(J−1))`, entirely in integers. Set
`M_star=max(M1,2,J_eta−1)`: the subtraction by `1` is deliberate, because the
step inequality is used only in the branch `M>M_star`.

For real normalized `n` by `n` matrices, use

```math
 J_n=\min\left(n!,\ 2^{n-1}
       \left\lfloor\frac{\sqrt{n^n}}{2^{n-1}}\right\rfloor\right).
```

Absolute determinant reaches its cube maximum at a sign matrix. Subtracting
the first row shows its determinant is divisible by `2^(n−1)`. Combine this
with Hadamard and the permutation bound. The exact implementation is
`min(factorial(n), 2**(n−1)*(isqrt(n**n)//2**(n−1)))`.
For example `J_1=1`, `J_3=4`, `J_5=48`.

Write `D0=J_n` and `D1=n J_n`. The determinant expansion gives

```math
 1\le D_0|\Lambda|L^b+D_1HL^{-a},\qquad L=M^M.
```

Choose the least `M≥M_star` with `D1 H L^(−a)≤1/2`. The small branch and the
step-growth branch give the exact rational constant

```math
 c_{\rm eff}=\min\left\{
 \frac1{2D_0M_*^{\lceil M_*b\rceil}},\quad
 \frac1{2D_0(2D_1)^{\lceil\gamma\rceil}}\right\}.
```

The first ceiling applies to **the whole product `M_star b`**. Rounding `b`
before multiplying unnecessarily increases the exponent. The output represents
the reciprocal denominator by an exact `max/mul/pow/int` tree. It never reports
a rounded decimal as the constant.

## 4. Baseline retained for comparison

The previous sufficient formulas are retained in each certificate, with an
explicit flag stating whether their coupled endgame is valid for the same
`delta`. They used

```math
 Q_{\rm old}=2es+\lceil2(e+1)/\delta\rceil,
 \quad J=\lceil8/\delta\rceil,
 \quad R=\lceil d_B/r_0\rceil,
```

```math
 G=\max\{d_\beta A_1RC_0^{Q_{\rm old}},
       2d_\beta A_2RC_0^{Q_{\rm old}}(3C_1)^r,1\},
```

and

```math
 M_{1,\rm old}=\max\{2,2es(c_1+c_2+2),2(e+ec_2+c_1+1),
          \lceil8(e+ec_2+c_1)/\delta\rceil,J,G^J\}.
```

The former endgame required
`n(1+delta)^2≤(n+epsilon)(1−(n+1)delta)`, used
`M_star_old=max(M1_old,3,1+ceil(4/delta))`, and used `(n+1)!` in both cofactor
terms. Its constant is included only when that coupled condition holds.
An invalid old endgame is never treated as a proved bound.

For the explicitly conditional packet `n=2,r=3,e=1,c1=4,c2=0`,
`d_B=d_beta=A1=A2=C1=1`, `C0=2`, `r0=1/2`, and `epsilon=1/2`:

- With `delta=1/24`, the checked finite list selects `Q=55`. Here
  `sigma_H=193/10560`, `sigma_E=193/5280`, and
  `M1=ceil(2^(591360/193))`; its bit length is `3065`. The new canonical
  `Q=96` gives bit length `3725`. The old threshold has bit length `20881`.
  The old coupled endgame is valid at this `delta`.
- With `delta=1/20`, the checked finite list selects `Q=46`, giving bit length
  `2136`. The endgame uses `eta=1/168`, `J_eta=201`, and `gamma=169/68<5/2`.
  The old coupled endgame fails at this same `delta`, as recorded explicitly.

These are comparisons of proved sufficient numerical formulas on supplied
packets. They are not constants for selected E-function values.

## 5. Reproduction and checks

Run:

```sh
python3 -m quantitative.tests --write-certificates tmp/checks/quantitative
python3 -m quantitative.threshold compute quantitative/certificates/conditional_n2_delta_1_24.input.json --output tmp/checks/threshold.json
python3 -m quantitative.threshold verify tmp/checks/threshold.json --input quantitative/certificates/conditional_n2_delta_1_24.input.json
```

The final focused run passes 12 tests and records four conditional packets.
The small `n=1` packet has `M1=83`; its original factorial height and error
expressions are checked exactly for every integer `M` from `83` through `105`.
The suite also checks integer roots against direct enumeration, rational
power thresholds against independent small searches, step cutoffs against
sequential searches, exact floor rank cutoffs, sign-matrix determinant maxima,
the whole-exponent ceiling, admissible parameter ranges, finite selection,
conditional scope, and rejection of tampered thresholds/cofactors/constants.
There is no test or claim that the upstream module computation has been
implemented by this package.

Only the standard library is used. Exact integer coefficient strings are not
limited by Python's optional decimal conversion guard; input grammar remains
literal and no text is evaluated as code. All operations terminate on finite
valid data, but there is no complexity or practical-size guarantee.
