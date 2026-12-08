# Normalized polyexponentials at nonzero algebraic points

December 7, 2026 · Research addendum to the [parameter audit](parameter-transfer-audit.md).
This AI-generated proof and computational audit await independent review.
The [v2 manuscript](../paper/effective-measures.tex) is unchanged.

**Result.** At every nonzero algebraic $\alpha$, the numbers
$e^\alpha,Z_1(\alpha),\ldots,Z_M(\alpha)$ are algebraically independent
over $\overline{\mathbb Q}$ for every positive integer $M$. In particular
the integer threshold for independence of $1,Z_3(-T),Z_5(-T)$ is $T_0=1$.
This concerns one argument at a time. The passage to the limiting zeta
values still needs a quantitative estimate.

## Definitions and a first independence check

Write $X=e^z$, $E_0=X-1$ and $\theta=z\,d/dz$. Define

$$
E_j(z)=\sum_{n\ge1}\frac{z^n}{n!\,n^j},\qquad
S=1-\sum_{j\ge1}E_j(z)u^j,\qquad Z_r=r[u^r]\log S.
$$

All operations in $u$ are formal. For example
$Z_3=-E_1^3-3E_1E_2-3E_3$. The identities
$\theta X=zX$ and $\theta E_j=E_{j-1}$ give a rational linear system
on $1,X,E_1,\ldots,E_M$. Its only finite pole is zero.
The series are entire, and the divided-power coefficients through $n$
have absolute values at most one and common denominator dividing
$L_n^M$, where $L_n=\operatorname{lcm}(1,\ldots,n)$ and $L_0=1$.
The [prime-power argument](../paper/sections/polyexponential-family.tex)
gives $L_n\le4^n$. Thus these are strict rational E-functions.
Finite sums and products retain this property by the multinomial
formula and the product rule.

Here is a direct check of the recovered functional **linear** independence
argument. For real $x\to+\infty$ and each fixed $j$,

$$
E_j(x)=e^x x^{-j}(1+O_j(x^{-1})).
$$

Start with $E_0$ and integrate $E_{j-1}(t)/t$ from 1 to $x$.
The part through $x/2$ is $O(e^{x/2}\log x)$ since $E_i(t)\le e^t$
for $t>0$. On the remaining interval integration by parts in the main
term gives $e^x x^{-j}$ with error $O_j(e^x x^{-j-1})$, which also
bounds the integral of the induction error. In the logarithm the only
product of length $r$ contributing to $Z_r$ is $-E_1^r$. All shorter
products have exponential rate at most $r-1$. Hence
$Z_r(x)\sim-e^{rx}x^{-r}$. After clearing denominators, the largest
rate with nonzero polynomial coefficient dominates. This proves linear
independence of $1,Z_r$ for any finite set of distinct positive indices.

That argument alone gives no control of apparent poles if one completes
the selected functions to a differential basis. The following argument
avoids basis selection altogether.

## Algebraic independence and specialization

Work in the field of meromorphic germs at zero with derivative $D=d/dz$.
The derivative of a Laurent series has zero residue. In particular
$1/z$ has no primitive in this field.

**Primitive lemma.** If $K$ is a differential subfield containing
$\mathbb C(z)$, $f$ is algebraic over $K$ and $Df\in K$, then
$Df=DF$ for some $F\in K$. Indeed, for the monic minimal polynomial
$P(Y)=Y^d+c_{d-1}Y^{d-1}+\cdots$, differentiating $P(f)=0$ gives a
polynomial relation of degree at most $d-1$ with polynomial
$(D_{\rm coeff}P)(Y)+(Df)P'(Y)$. Minimality forces every coefficient
to vanish. The coefficient of $Y^{d-1}$ gives $F=-c_{d-1}/d$.

1. $X$ is transcendental over $\mathbb C(z)$ by exponential growth
   after clearing denominators. A germ relation would continue to an
   entire identity after clearing them.
2. In $K=\mathbb C(z,X)$ the derivation $D=\partial_z+X\partial_X$
   commutes with $A=X\partial_X$. If $E_1$ were algebraic over $K$,
   the lemma would give $DF=(X-1)/z$ in $K$. Then
   $D(AF-F)=1/z$, a contradiction.
3. Inductively $K=\mathbb C(z,X,E_1,\ldots,E_{j-1})$ is a rational
   function field in independent generators. For $j\ge2$ the derivation
   $A=\partial/\partial E_{j-1}$ commutes with $D$ because the derivative
   of every generator is independent of the last variable. Algebraicity
   of $E_j$ would give $DF=E_{j-1}/z$, so $D(AF)=1/z$, again impossible.

In both steps the rational functions obtained by partial differentiation
are meromorphic germs. Independence already established for the preceding
generators ensures that a nonzero denominator represents a nonzero germ.

Apply the Siegel–Shidlovskii theorem as stated in
[Beukers, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p08.pdf#page=2)
to the **full** system including 1. Its common denominator is $z$,
so $\alpha\ne0$ algebraic satisfies the ordinary-point hypothesis.
The transcendence degree at $\alpha$ is $M+1$. Dropping the constant
leaves exactly $M+1$ numbers. Finally

$$
Z_r=-rE_r+Q_r(E_1,\ldots,E_{r-1}),\qquad Q_r\in\mathbb Q[Y_1,\ldots,Y_{r-1}],
$$

an invertible triangular polynomial change both before and after
specialization. This proves the result. For $1$ together with any
nonempty finite selection of the $Z_r$, zero is genuinely exceptional
since every $Z_r(0)=0$.

## An explicit system with 18 independent coordinates

The fifth symmetric power in the [original discussion](../paper/sections/gamma-transfer.tex)
has 462 coordinates, corresponding to monomials of total degree at most
five in six independent functions. A smaller closed system suffices.
In addition to $1,Z_3,Z_5$ take the 15 functions

$$
P_{k,m}=X^k[u^m]S^{-k},\qquad k\ge1,\quad m\ge0,\quad k+m\le5.
$$

Set $P_{k,-1}=0$. From $\theta S=u(S-X)$ we obtain

$$
\theta Z_r=r\,\mathbf{1}_{r=1}-rP_{1,r-1},\qquad
\theta P_{k,m}=kzP_{k,m}+k(P_{k+1,m-1}-P_{k,m-1}).
$$

The first identity is used for $r=3,5$. Every term stays in the list.
To check independence, separate powers of $X$ and give $E_j$ weight $j$.
For fixed $k$, the coefficients of $X^k$ are nonzero homogeneous polynomials
of distinct weights $m$ (constant 1 for $m=0$, with term $kE_m$ otherwise).
At $X^0$ the weights are $0,3,5$. The algebraic independence just proved
therefore gives linear independence over $\mathbb C(z)$, and over
$\overline{\mathbb Q}$ after any nonzero algebraic specialization.
No minimality assertion is needed.

After substituting $-Tz$, $T\in\mathbb Q^\times$, the column $Y$ satisfies

$$
zY'=(N-TzD_0)Y.
$$

Here $D_0$ has diagonal $0,0,0$ followed by each coordinate's $k$,
and $N$ records the remaining constant terms. Initially only 1 and the
$P_{k,0}$ are one. The residue lowers the index $m$ in each derivative
after the first step from a $Z_r$. Thus $N^6=0$, while the path from
$Z_5$ to $P_{1,0}$ staying at $k=1$ gives a nonzero entry of $N^5$.
Consequently $nI-N$ is invertible for $n\ge1$, so the initial column
determines all Taylor coefficients.

For $T=a/b$ in lowest terms, $b>0$, simultaneous strict input bounds are

$$
C=\max(31,\lceil5|T|\rceil),\qquad D_{\rm den}=1024b.
$$

Indeed the logarithmic derivative $uS_u/S$ and the negative binomial
expansion give integral polynomials of total degree and weight at most
five. Their absolute coefficient sums for $Z_3,Z_5$ are $7,31$.
For $P_{k,m}$ the sum is $[u^m]\big((1-u)/(1-2u)\big)^k$, at most 12 in
the indicated range. Each product contributes at most $(5|T|)^n$
at divided-power index $n$. Through that index the denominator divides
$b^n L_n^5$ by weight. This gives the required bounds $C^{n+1}$
and $D_{\rm den}^{n+1}$.

For $N/z-TD_0$ the [multiplicity formulas](../multiplicity/README.md)
have $q=18$, $\binom q2=153$, degree parameter 1, slope zero, trace
residue zero and maximum absolute residue row sum 8. The baseline is
$1+18\cdot8+2\cdot153=451$. All residue eigenvalues vanish, so the
simple-pole spectral candidate is $1+153=154$. These are multiplicity
bounds for this system. They do not give the selected-value constant.
[The symbolic check](../examples/normalized_packet.py) expands the
polynomials independently, checks their rank, connection and arithmetic
data, and runs both multiplicity comparisons at $T=1,64$ against the
[saved record](../examples/normalized_packet.json).

## Fixed arguments and the missing uniform estimate

Fix $T\in\mathbb Q^\times$. At 1 the functions $Z_3(-Tz),Z_5(-Tz)$
meet the hypotheses of the selected-value theorem of
[Chudnovsky, Fischler and Rivoal, Theorem 1](https://hexagonmath.org/pdf/2612.00136v1).
For each $\varepsilon>0$ some $c(T,\varepsilon)>0$ satisfies

$$
|h_0+h_1Z_3(-T)+h_2Z_5(-T)|\ge c(T,\varepsilon)H^{-2-\varepsilon},
\qquad H=\max_i|h_i|,\quad 0\ne h\in\mathbb Z^3.
$$

The same argument on all monomials of degree at most $d\ge1$ gives the
polynomial measure with exponent $\binom{d+2}{2}-1+\varepsilon$ and
height the maximum absolute integer coefficient. Algebraic independence
ensures linear independence of those monomials. For rational positive
$\varepsilon$ the [v2 algorithm](https://hexagonmath.org/abs/2612.00250v2)
proposes a way to compute a constant from strict input data. Its
effectivity proof is a separate dependency. No numerical all-height
constant for this pair is computed here.

**Tail audit.** For $T\ge1$ and $|u|<1$, termwise integration gives

$$
\sum_{j\ge0}E_j(-T)u^j=-T^u\int_0^T e^{-t}t^{-u}\,dt.
$$

Indeed, each term with $n\ge1$ is multiplied by $n/(n-u)$ in the
generating function. The series converges absolutely on compact subdisks.
With $A_j=[u^j]T^u\Gamma(1-u)$ it follows that

$$
E_j(-T)=-A_j+\frac{(-1)^j}{j!}\int_T^\infty e^{-t}\log^j(t/T)\,dt.
$$

The integral term including its prefactor has magnitude at most
$e^{-T}/T^j$ by $\log(1+s/T)\le s/T$. The constant term $A_0=1$
is supplied exactly by $S$. The [log-gamma expansion](https://dlmf.nist.gov/5.7.E3)
gives $r[u^r]\log(T^u\Gamma(1-u))=\zeta(r)$ for $r\ge2$.
Its positive-degree coefficients before exponentiation are positive.
Evaluating $\Gamma(1-u)$ at $u=1/2$ bounds its $j$th coefficient by
$2^j\sqrt\pi\le4^j$ for $j\ge1$. Convolution gives
$A_j\le(\log T+4)^j$. On the segment from the $A_j$ to $-E_j(-T)$,
$j\ge1$, each coordinate is therefore bounded by $B^j$, $B=\log T+5$.

Differentiating $[u^r]\log(1+\sum x_j u^j)$ in $x_j$ gives the
degree $r-j$ coefficient of the reciprocal. Its magnitude is at most
$(2B)^{r-j}$ by counting ordered compositions, including the empty
composition at degree zero. Integrate the derivative along the segment
and multiply by $r$ to bound the error by
$r^2(2B)^{r-1}e^{-T}/T$. In particular

$$
\sum_{r\in\{3,5\}}|Z_r(-T)-\zeta(r)|
\le\Delta(T)=(36B^2+400B^4)e^{-T}/T.
$$

**Conditional transfer.** The triangle inequality costs $H\Delta(T)$,
so $2H^{3+\varepsilon}\Delta(T)\le c(T,\varepsilon)$ preserves half the
lower bound. Suppose for all sufficiently large integers $T$ we had

$$
c(T,\varepsilon)\ge C T^{-b}e^{-aT},\qquad C>0,\quad b\ge0,\quad 0\le a<1.
$$

Given $\eta>0$, take $\lambda$ just above
$\lambda_0=(3+\varepsilon)/(1-a)$ with $a(\lambda-\lambda_0)<\eta$
and set $T=\lceil\lambda\log H\rceil$ for large $H$. The ratio of the
left side of the half-bound condition to the proposed lower bound is
$O(H^{3+\varepsilon-(1-a)\lambda}T^{b-1}B^4)=o(1)$.
The resulting lower bound is a positive constant times at least
$H^{-2-\varepsilon-a\lambda}(\log H)^{-b}$. Absorbing the logarithm
using the remaining exponent margin yields

$$
|h_0+h_1\zeta(3)+h_2\zeta(5)|
\ge C_{\varepsilon,\eta} H^{-((2+\varepsilon+a)/(1-a)+\eta)}.
$$

An exact relation at a smaller height would have multiples of arbitrarily
large height. Thus under the hypothesis a smaller positive constant covers
the finitely many remaining triples as well. Equivalently a relation at
height $H_*$ would force $c(T,\varepsilon)\le H_*^{3+\varepsilon}\Delta(T)$
for every integer $T\ge1$. Pointwise computability does not supply the
hypothesis. The displayed zeta measure remains conditional.

## Direct finite verification

[The independent checker](../examples/check_zeta_transfer.py) uses the
even and odd Taylor sums through 400 and 401. The omitted terms
alternate and decrease for every tested $T\le64$. It computes $Z_j$
by multiplying the formal logarithmic derivative by $S$, giving
$Z_j=-jE_j+\sum_{i=1}^{j-1}Z_i E_{j-i}$. This verifies the recorded
intervals and both minimizers for the raw and normalized families at
$T=1,2,4,8,16,32,64$.

For a separate direct zeta calculation, let $s=3,5$ and put

$$
d_k=\sum_{j=0}^k(-1)^j\binom kj(j+1)^{-s}
=\int_0^1(1-x)^k\frac{(-\log x)^{s-1}}{(s-1)!}\,dx.
$$

The integral follows by expanding the power and substituting $x=e^{-t}$.
Thus $0\le d_k\le1$. Summing the geometric series under the integral
gives the factor $1/(1+x)$, whose alternating expansion yields

$$
(1-2^{1-s})\zeta(s)=\sum_{k\ge0}d_k/2^{k+1}.
$$

The alternating partial sums under the integral are bounded by 1.
The omitted positive tail from $k=270$ is at most $2^{-270}$
before division by $1-2^{1-s}$.

Write $L=h_0+h_1\zeta(3)+h_2\zeta(5)$. For each coefficient pair up to
overall sign, the checker rounds intervals outwards on the $10^{-85}$
grid and retains every allowed integer $h_0$ whose interval can meet
$[-1,1]$. The pure integer 1 bounds both minima above by 1.
Comparing disjoint intervals for $|L|$ and $H^5|L|^2$ therefore covers
all $201^3-1=8\,120\,600$ nonzero triples of height at most 100.
The minima are unique up to simultaneous sign.

| Quantity | Minimizing triple | Certified value or enclosure |
| --- | --- | --- |
| $\lvert L\rvert$ | $(5,-24,23)$ | between $27307532754543/10^{18}$ and $27307532754544/10^{18}$ |
| $H^{5/2}\lvert L\rvert$ | $(-1,0,1)$ | $\zeta(5)-1$ |

This proves the finite lower bound $27/10^6$ directly, independently of
the two successful tail comparisons at $T=32,64$.
