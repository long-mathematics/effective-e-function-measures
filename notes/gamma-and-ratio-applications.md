# Selected gamma derivatives, Euler–Gompertz combinations and ratios

December 7, 2026 · AI-generated research note for independent review.
These applications use [Chudnovsky, Fischler and Rivoal (CFR), Theorem 1
and Corollary 5](https://hexagonmath.org/pdf/2612.00136v1) for existence of
measures. They do not require the repository's proposed effective estimates.
All heights are maximum absolute coefficient heights.

## Compact gamma moments

Fix $a=p/q>0$ in lowest terms with $q>1$. For integers $s\ge1$ put

$$
F_s(z)=\sum_{n\ge0}\frac{z^n}{n!(n+a)^s},\qquad F_0=e^z.
$$

Then $(z\,d/dz+a)F_s=F_{s-1}$. For all $s\le M$ the divided-power
coefficients have magnitude at most $q^M$, and their common denominator
through $N$ divides $L_{qN+p}^M\le4^{M(qN+p)}$ with $L_n$ the least
common multiple through $n$. Thus $C=q^M$ and $D=4^{M(q+p)}$ suffice
in the [strict input convention](../paper/effective-measures.tex).

**Independence check.** Substitute $z=t^q$, write $X=e^{t^q}$ and
$Y_s=t^p F_s(t^q)$. Then

$$
Y_1'=qt^{p-1}X,\qquad Y_s'=qY_{s-1}/t\quad(s\ge2).
$$

Work in meromorphic germs at $t=0$. Growth along the positive real axis
gives transcendence of $X$ over $\mathbb C(t)$. If $Y_1$ were algebraic
over $\mathbb C(t,X)$, the [primitive lemma](normalized-polyexponentials.md)
would give a rational primitive there. Expand this rational function as a
**formal** Laurent series in the independent variable $X$ at $X=0$ over
$\mathbb C(t)$. The derivation $\partial_t+qt^{q-1}X\partial_X$ preserves
each power of $X$. The coefficient $R(t)$ of $X^1$ would satisfy

$$
R'+qt^{q-1}R=qt^{p-1}.
$$

A finite pole would have its order increased by differentiation with
no matching term, so $R$ must be a polynomial. A nonzero solution has
degree $p-q$, impossible if $p<q$. Otherwise its leading power lies in
the nonzero residue class $p\bmod q$. Let $j$ be the least exponent
present in that class. Since $1\le j\le p-q$, the nonzero derivative
term in degree $j-1$ is below the right side and cannot be canceled
by a term from degree $j-q$. This excludes $R$.

For $s\ge2$, partial differentiation in the last independent generator
$Y_{s-1}$ commutes with $d/dt$ on the preceding field. Applied to a
putative primitive from the lemma it would give a meromorphic primitive
of $q/t$, impossible by its residue. This proves algebraic independence
of $X,Y_1,\ldots,Y_M$ over $\mathbb C(t)$ at every finite stage. A relation over $\mathbb C(z)$ before substitution
would yield one over $\mathbb C(t)$ after replacing $F_s$ by $t^{-p}Y_s$.
Hence $e^z,F_1,\ldots,F_M$ are algebraically independent. The
[Siegel–Shidlovskii theorem](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p08.pdf#page=2)
applies at $-1$ since the original system has denominator $z$.
The exclusion of integer $a$ matters, as $F_1(z)=(e^z-1)/z$ for $a=1$.

For the lower incomplete gamma function, termwise integration gives

$$
F_s(-1)=\frac1{(s-1)!}\int_0^1 t^{a-1}(-\log t)^{s-1}e^{-t}\,dt
=\frac{(-1)^{s-1}}{(s-1)!}\partial_a^{s-1}\gamma_{\rm lower}(a,1).
$$

The integrands for parameters near $a$ are dominated at zero by a
constant times $t^{a/2-1}(1+|\log t|^{s-1})$. Expanding the exponential
is justified by the same bound. The integral of each power follows by
$t=e^{-x}$. Consequently for any distinct positive $s_1,\ldots,s_k$,
CFR applied to $F_{s_j}(-z)$ gives, for every $\varepsilon>0$,

$$
\left|h_0+\sum_{j=1}^k h_jF_{s_j}(-1)\right|\ge cH^{-k-\varepsilon}
\qquad(0\ne h\in\mathbb Z^{k+1}).
$$

For $a=1/5$ and orders 1 and 10 the exponent is $2+\varepsilon$.
The first value equals $\Gamma(1/5)-\Gamma(1/5,1)=5\int_0^1 e^{-x^5}\,dx$,
using the upper incomplete gamma function in the difference. The
constant can depend on the chosen orders and parameter. For every
$a>0$, splitting the integral at 1 gives

$$
\Gamma^{(r)}(a)=(-1)^r r! F_{r+1}(-1)
+e^{-1}\int_0^\infty(1+t)^{a-1}\log^r(1+t)e^{-t}\,dt.
$$

The second term prevents a direct inference about the complete gamma
derivatives from the compact moments alone.

## Euler–Gompertz combinations

Write $\gamma$ for Euler's constant, $A(z)=-E_1(-z)$ and
$\delta=\int_0^\infty e^{-t}/(1+t)\,dt$. The signed tail identity at
$T=1$, $j=1$ in the [polyexponential note](normalized-polyexponentials.md)
and integration by parts give

$$
A(1)=\gamma+\int_1^\infty e^{-t}\log t\,dt
=\gamma+\delta/e,\qquad eA(1)=e\gamma+\delta.
$$

That note proves algebraic independence of $e^{-1}$ and $E_1(-1)$,
hence of $e$ and $A(1)$. Both displayed combinations are transcendental
rational E-values (use $A(z)$ and $e^zA(z)$). For each combination and
for $\Gamma(1/5)-\Gamma(1/5,1)$ above we therefore have $w_d(\xi)=d$
for every $d\ge1$. Here $w_d$ is the supremum of exponents $w$ for
which $0<|P(\xi)|<H(P)^{-w}$ infinitely often with nonzero integral
polynomials of degree at most $d$.

Indeed $1,\xi,\ldots,\xi^d$ are independent, so CFR gives the upper
bound by applying Theorem 1 to the powers. For the lower bound take
the $(N+1)^d$ fractional parts of $\sum_{j=1}^d m_j\xi^j$ with
$0\le m_j\le N$. Two lie within $N^{-d}$ by partition into $N^d$
intervals. Subtraction gives a nonzero value with height $O_\xi(N)$
for fixed $d$. These values approach zero, so infinitely many distinct
polynomials occur, giving every exponent below $d$.

If either $\gamma$ or $\delta$ is algebraic of degree $d$, the other
must be transcendental by the independence of $e,A(1)$. In the first
case evaluate $e^z(A(z)-\gamma)$ at 1 to obtain $\delta$. In the second
evaluate $A(z)-\delta e^{-z}$ at 1 to obtain $\gamma$. Each function is
defined over the assumed degree-$d$ field. CFR Corollary 5 bounds the
irrationality exponent of the other constant by $d(d+1)$ in either
case. Neither algebraicity hypothesis is assumed unconditionally.

## Ratios at a fixed rational argument

For every $x\in\mathbb Q^\times$, both

$$
\frac{E_5(x)}{E_3(x)},\qquad \frac{Z_5(x)}{Z_3(x)}
$$

are transcendental and have irrationality exponent at most 3.
Independence of each pair over $\overline{\mathbb Q}$ proves nonvanishing
of the denominators and transcendence of the ratios. For either pair
$U,V$ in numerator and denominator order, the selected-value estimate
at 1 after scaling by $x$ bounds $|qU-pV|$ below by a constant times
$\max(q,|p|)^{-2-\varepsilon}$. For $q>0$ and $|p/q-U/V|\le1$, $|p|\le q(1+|U/V|)$. Dividing by $q|V|$ and letting
$\varepsilon$ decrease proves the assertion. The constants can change
with $x$. No bound on the irrationality exponent of $\zeta(5)/\zeta(3)$
follows from these pointwise results.
