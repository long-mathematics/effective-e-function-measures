# The Apéry E-function at the real cube root of two

Let $\alpha=\sqrt[3]{2}$, let $A_n=\sum_{j=0}^n \binom nj^2\binom{n+j}j^2$, and put $F(z)=\sum_{n\ge0}A_nz^n/n!$. The number studied here is $\lambda=F(\alpha)$. It is real and transcendental by the Apéry example of Bostan, Rivoal and Salvy. [Bostan–Rivoal–Salvy, §5.3](https://mathexp.eu/bostan/publications/BoRiSa24.pdf#page=39) · [Fischler–Rivoal, introduction and (1.1)](https://arxiv.org/pdf/2301.01158#page=4)

## The input and its rational system

The initial values are $A_0=1$, $A_1=5$. The recurrence is

$$
(n+1)^3 A_{n+1}=(34n^3+51n^2+27n+5)A_n-n^3 A_{n-1}.
$$

Positivity follows from the binomial sum. The cubic multiplying $A_n$ is less than $34(n+1)^3$, so induction gives $A_n\le34^n$. All $A_n$ are integers. With $`\vartheta=z\,d/dz`$, coefficient comparison gives the equation

$$
[\vartheta^4-z(34\vartheta^3+51\vartheta^2+27\vartheta+5)+z^2(\vartheta+1)^2]F=0.
$$

Its indicial polynomial is $n^4$, so $A_0$ determines the solution. The input uses the same operator expanded in ordinary derivatives. [Exact input](apery_cubic.input.json)

In the basis $(1,\alpha,\alpha^2)$ the matrix for multiplication by $\alpha$ is

```math
G=\begin{pmatrix}
0&0&2\\[0pt]
1&0&0\\[0pt]
0&1&0
\end{pmatrix},\qquad G^3=2I.
```

Split each coefficient in this basis to obtain $F(\alpha z)=a(z)+\alpha b(z)+\alpha^2 c(z)$. The coordinate in position $i=0,1,2$ is $\sum_{k\ge0}2^k A_{3k+i} z^{3k+i}/(3k+i)!$. The Euler derivatives of orders 0 through 3 give four blocks of three coordinates. Their system follows by substituting $zG$ for $z$ in the Euler equation. Since $`\|G\|_\infty=2`$ and $n^j\le 2^{3n}$ for $j\le3$, the divided coefficients are bounded by $544^{n+1}$ and have simultaneous denominator 1.

More explicitly, if $v=(a,b,c)^t$ then the first three block equations are $\vartheta(\vartheta^iv)=\vartheta^{i+1}v$, $0\le i\le2$. The last one is

$$
\vartheta^4v=(5zG-z^2G^2)v+(27zG-2z^2G^2)\vartheta v+
 (51zG-z^2G^2)\vartheta^2v+34zG\vartheta^3v .
$$

The largest integer coefficient in this block matrix is 102.

Writing $a,b,c$ for the coordinate values at 1 gives

```math
\begin{aligned}
\det(XI-aI-bG-cG^2)
={}&X^3-3aX^2+(3a^2-6bc)X\\[0pt]
 &{}-a^3-2b^3-4c^3+6abc .
\end{aligned}
```

This polynomial has $\lambda$ as a root. Its coefficients are rational E-values and their rational span, including 1, has dimension $t\le4$. All required monomials have degree at most three in the 12 coordinates. There are $\binom{15}{3}=455$ such monomials. The root theorem gives exponent $3t+\varepsilon\le12+\varepsilon$. [V2 manuscript, §7](../paper/sections/root-measures.tex)

Fischler and Rivoal treated this very function at algebraic arguments in (1.1). Their displayed exponent specializes to $3\cdot5^3+\varepsilon=375+\varepsilon$. The characteristic-polynomial reduction applies the later root theorem to obtain $12+\varepsilon$ here. [Fischler–Rivoal, (1.1)](https://arxiv.org/pdf/2301.01158#page=5) · [Chudnovsky–Fischler–Rivoal, Corollary 4](https://hexagonmath.org/pdf/2612.00136v1)

## An explicit constant for every denominator

For a positive rational $\varepsilon=u/v$ in lowest terms set $s=\max(65536,u,v)$. The field degree, matrix sizes, integer coefficient heights after restriction, denominator and growth bounds, and characteristic polynomial coefficients all fit in this seed. Define

$$
T(x)=2\uparrow\uparrow x,\qquad B(x)=T^{\circ x^{100}}(x),\qquad
c_\varepsilon=2^{-B^{\circ256}(s)}.
$$

Here $T(x)$ is a tower of $x$ twos and superscript $\circ$ denotes repeated composition. Applying the working-tree majorant gives $|\lambda-p/q|\ge c_\varepsilon q^{-(12+\varepsilon)}$ for all integers $p$ and $q\ge1$. Its proof bounds the sizes of the rational module data and the analytic division step. It is a new extension of v2 which requires independent mathematical review. The direct computation of the example-specific canonical module has not been completed. [Majorant derivation](../general/majorant.md) · [Machine-readable result at ε = 1](apery_cubic_results.json)

At $\varepsilon=1$ a smaller constant has a short form in Knuth's up-arrow notation,

```math
\boxed{\displaystyle
\left|\lambda-\frac pq\right|\ge
 2^{-(2\uparrow\uparrow\uparrow\uparrow515)}\,q^{-13}
 \qquad(p\in\mathbb Z,\ q\ge1).}
```

Indeed, with $g(x)=2\uparrow\uparrow\uparrow x$ and $h(x)=2\uparrow\uparrow\uparrow\uparrow x$ we have $g(1)=h(1)=2$, $g(x+1)=T(g(x))$, and $h(x+1)=g(h(x))$. For $x\ge65536$, $g(x)\ge2^x\ge x+x^{100}$. Thus $B(x)\le g(x+x^{100})\le g(g(x))$. Also $h(3)=T(65536)>65536$. Iterating 256 times gives $B^{\circ256}(65536)\le h(515)$.

## A larger constant through denominator $10^{100}$

Exact rational arithmetic independently gives

```math
\left|\lambda-\frac pq\right|>0.007717859214\,q^{-12}
\qquad(1\le q\le10^{100}).
```

The computation bounds $\alpha$ between consecutive scaled integers by cubing. It sums through Taylor order 453 and bounds the positive tail by a geometric majorant using $34\alpha<46$. This encloses $\lambda=3152350529585391.9922821407856664945940\ldots$ between consecutive multiples of $10^{-224}$. By Legendre's criterion any reduced counterexample would be a continued-fraction convergent since $0.007717859214/q^{12}<1/(2q^2)$. The rational endpoints have the same continued-fraction digits through the first denominator above the cutoff. The certificate checks the 158 preceding convergents. A nonreduced fraction only increases the denominator. At $q=1$ the distance to the nearest integer is $0.0077178592143335\ldots$, so this restricted problem leaves little room to enlarge the decimal constant. [Certificate](apery_cubic_finite_results.json) · [Exact computation](apery_cubic.py)

## Reproduction

From the repository root, with SymPy installed, run

~~~sh
python -m general.measure examples/apery_cubic.input.json --verify examples/apery_cubic_results.json
python examples/apery_cubic.py
python -m unittest general.tests
~~~

The finite-range script uses the Python standard library. Its output includes both integer endpoints, the denominator cutoff, and the first convergent beyond it.
