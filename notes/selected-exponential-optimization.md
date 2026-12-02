# A stronger all-height certificate for the selected exponential tuple

## Result and scope

For

```math
 \Lambda(h)=h_0+h_1(e+e^2)+h_2e^3,\qquad
 H=\max(|h_0|,|h_1|,|h_2|),
```

the proof in [the optimized example section](../paper/sections/selected-exponential-optimization.tex)
gives, for every nonzero integer triple,

```math
 |\Lambda(h)|\ge c_{15}H^{-5/2},\qquad
 c_{15}=2^{-(2+177492\,2^{86686})}>2^{-2^{86704}}.
```

Version 1 gave `2^(-2^173198)` for the same packet. Counting equations at each derivative order halves the leading coefficient-box exponent. Both bounds improve the earlier explicit all-height certificate
`2^(-2^10000025)` in the same repository. The earlier proof and its
example files are retained. The finite-height bound `73/100` through
height 1000 is a separate result and is not used in this proof.

The new [standard-library checker](../examples/partial_e_triple_optimized.py)
and [recorded output](../examples/partial_e_triple_optimized_results.json)
check the finite arithmetic substitutions and their exact continuation
over all larger parameters. They do not construct the enormous
auxiliary polynomials, materialize `M0`, or implement the general
canonical-module algorithm. The all-height theorem also uses the written
pivot, Wronskian, factorial, and integer-determinant arguments; the
program is not a proof-assistant verification of those arguments.

## Packet and integer-box bound

The packet consists of `A_j,C_j` for `1<=j<=15` and `B_j` for
`1<=j<=14`, with `B_0=B_15=0`. Thus it has 44 polynomials of degree
less than `M`, written in factorial normalization. Put

```math
 R_j=A_j+e^zB_j+e^{2z}B_{j-1}+e^{3z}C_j,\qquad
 K=\left\lfloor\frac{703M}{240}\right\rfloor.
```

There are `U=44M` integer unknowns and `N=15K` vanishing equations.
In derivative order `ell<K`, the coefficient sum of one equation is
at most

```math
 1+2^\ell+3^\ell+4^\ell\le4^{\ell+1}\le4^K.
```

These are the original `R_j` equations, whose coefficients are
nonnegative. The normalized remainder equations used later in the
Wronskian argument need not have this property and are not substituted
into this counting step.

Take `B=2^ceil(8237M/4)`. Each row of order $\ell$ has at most
$(B+1)4^{\ell+1}$ possible images. The product over the fifteen rows
at each order gives $(B+1)^N 2^{15K(K+1)}$ images, while the box has
$(B+1)^U$ elements. Since $N/(U-N)\le703$, the logarithmic margin per
free dimension is at least $11M/240-703>0$ for $M\ge2^{20}$.

Subtracting two equal images supplies a nonzero integer coefficient
vector with magnitudes at most `B`. No actual vector at the final
starting parameter is computed by the checker.

## Full rank and the precise derivative loss

The existing pivot argument applies to fifteen output coordinates and
gives `q<=3s-1`, where `q` is component-function rank and `s` is
normalized-remainder rank. If `q<44`, then `q/s<=41/14`; on the other
hand `703/240-41/14=1/1680>0`. The coarse Wronskian inequality

```math
 sK\le q(M-1)+s(q-1)
```

is therefore impossible for `M>=2^20`. The checker enumerates all
239 admissible proper pairs

`1<=s<=min(q,15), q<=3s-1, q<44`,

and checks all 240 floor-residue classes for each pair. Their strict
contradiction margins have positive period increments. This forces
`q=44,s=15` for every nonzero auxiliary coefficient vector satisfying
the prescribed equations.

The full Wronskian is a nonzero exponential times a polynomial of
degree at most `44(M-1)`. The fifteen selected rows have remainder
order at least `K`. The largest sum of their derivative indices is

```math
 29+30+\cdots+43=540.
```

All other entries are holomorphic, so the polynomial's order at zero
is at least `15K-540`. The order available at one, followed by
Wronskian differentiation, gives full component jet rank through

```math
 T=44M-15K+539\le M/16+554.
```

Projection onto the three disjoint coefficient groups gives integer
rows spanning `Q^3`, after multiplication by `(M-1)!`.

## Height and error bounds

The largest absolute exponential weight is 15. The coefficient rows
and remainders satisfy

```math
 A_M\le45B(M-1)!16^T,\qquad
 E_M\le2^{28}B16^K\frac{(M-1)!}{(K-T)!}.
```

For the tail, the normalized Taylor coefficients are at most
`4B*16^ell`. Once `L=K-T>=31`, the tail after differentiation is
bounded by twice its first factorial term. The fixed prefactor is
controlled by `8 sum_(j=1)^15 e^j < 4*3^16 < 2^28`.

For `M>=2^36`,

```math
 K-T\ge\frac{43}{15}M-555
 \ge\left(\frac{43}{15}-10^{-8}\right)M>eM,
```

because `555/2^36<10^-8` and `e<11/4`. The elementary bound
`L! >= (L/e)^L` therefore yields a factor at least `M^L`.
The exact exponent absorptions are

```math
\begin{split}
 6+\lceil8237M/4\rceil+4T
 &\le\frac{4119}{2}M+2223\le2060M,\\[0pt]
 28+\lceil8237M/4\rceil+4K
 &\le\frac{62129}{30}M+29\le2071M.
\end{split}
```

They hold already for `M>=2^20`. Consequently

```math
 A_M\le2^{2060M}M^M,\qquad
 E_M\le2^{2071M}M^{-(28/15-10^{-8})M}
 \quad(M\ge2^{36}).
```

## Exact endgame

Set

```math
\begin{gathered}
 L_0=86686,\qquad M_0=2^{L_0},\qquad X_M=M^M,\\[0pt]
 u=1+\frac{2060}{L_0},\qquad
 w=\frac{28}{15}-10^{-8}-\frac{2071}{L_0},\qquad
 \omega=w-u,\quad\eta=10^{-8}.
\end{gathered}
```

For `M>=M0`, the estimates become `A_M<=X_M^u` and
`E_M<=X_M^(-w)`. All relevant parameters are rational, and the exact
comparisons are

```math
 \omega=\frac{10649529869971}{13002900000000}>0,
\quad
 \Gamma=\frac{(1+\eta)2u}{\omega}
 =\frac{26623800266238}{10649529869971},
```

```math
 \frac52-\Gamma=\frac{48817379}{21299059739942}>0.
```

Choose the least integer `M>=M0` such that `X_M^omega>=8H`.
Two spanning integer rows complete `h` to a nonzero integer determinant.
The individual `2 by 2` cofactor bounds give

```math
 1\le2A_M^2|\Lambda(h)|+4HA_ME_M,
 \qquad |\Lambda(h)|\ge\frac1{4X_M^{2u}}.
```

The threshold is `8H`, matching the error coefficient 4. If `M=M0`,
the lower bound is exactly `c15`, since `2uL0=177492`. If `M>M0`,
minimality and `X_M<=X_(M-1)^(1+eta)` give

```math
 |\Lambda(h)|>\frac1{4(8H)^\Gamma}
 >2^{-10}H^{-5/2}>c_{15}H^{-5/2}.
```

The step estimate requires only `M>=1+4/eta=400000001`, already
smaller than `2^36`. Finally `177492+2<2^18` proves the stated clean
dyadic weakening without expanding `2^L0`.

## What the checker verifies over infinite parameter ranges

For each of the 240 residue classes, the exact shifts are

```math
 K(M+240)-K(M)=703,\quad
 \log_2B(M+240)-\log_2B(M)=494220,
```

```math
 T(M+240)-T(M)=15,\quad
 (K-T)(M+240)-(K-T)(M)=688.
```

The pigeonhole logarithmic margin is an exact quadratic in the period
index. Its quadratic coefficient is 165; its initial values and first
increments are positive. The other displayed arithmetic margins are
affine in the period index, with nonnegative initial values and
nonnegative increments. The rank, height, error, and tail margins have
strictly positive increments. Thus the finite residue checks certify
these explicit inequalities for all larger `M`; they are not a
sampling-based extrapolation.

The complete output records all residue certificates, all proper rank
pairs, the exact root-free rational comparisons, and the scope limits.
It contains no floating-point approximations and no runtime-dependent
fields.

## Reproduction

From the repository root, using only Python's standard library:

```sh
python3 examples/partial_e_triple_optimized.py \
  --output tmp/checks/partial_e_triple_optimized_results.json
```

The generation run passed all 239 proper rank pairs, 57,360
rank-pair/residue checks, and every one of the 240 floor/ceiling classes.
The full JSON is deterministic and can be compared with the recorded
file without removing any fields. These checks concern this explicit
selected-exponential construction, not numerical execution of the
general all-height algorithm or external peer review of the manuscript.
