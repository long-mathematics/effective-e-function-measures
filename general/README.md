# General E-value measures

The command takes a scalar differential equation, initial Taylor derivatives, certified strict E-function arithmetic bounds, and a positive rational tolerance. It has two calculation modes.

* The default constructs a coarse all-height constant using the [a priori majorant](majorant.md). The output contains an exact numerical expression, a rank-independent exponent, and the rank-sensitive formula. The proof of the majorant is new working-tree mathematics that awaits independent review.
* The canonical mode computes the rational rank and coordinates, the maximal-slope module when required, its analytic estimates, and the threshold certificate. It uses exact rational arithmetic, finite Taylor tests and Gröbner elimination. Larger instances can exceed available time or memory. The direct cubic Apéry calculation exceeded the trial budget. Its default output and the independent finite-denominator certificate are reproducible. [Worked example](../examples/apery_cubic.md)

## Input

Use Python 3.11 or later and the repository's pinned SymPy version. Run these commands from the repository root.

~~~sh
python -m pip install -r requirements-reproducibility.txt
python -m general.measure examples/apery_cubic.input.json
python -m general.measure examples/apery_cubic.input.json --verify examples/apery_cubic_results.json
make general-check
~~~

For example, save the following as exp.json and run **python -m general.measure exp.json --canonical** for the form $h_0+h_1e$.

~~~json
{
  "kind": "linear",
  "epsilon": "1/2",
  "functions": [
    {"operator": [[-1], [1]], "initial": [1], "C": 1, "D": 1}
  ]
}
~~~

An operator is a list in increasing derivative order. Each entry is a polynomial in increasing powers of $z$. The last polynomial must be nonzero. The initial list consists of consecutive derivatives $f^{(n)}(0)$ starting at zero, through the last free Taylor coefficient. A rational number is an integer or a fraction string. For $f=\sum a_n z^n/n!$, supply positive integers $C,D$ proving $|a_n|\le C^{n+1}$ and the existence of a simultaneous integer denominator at most $D^{N+1}$ for $a_0,\ldots,a_N$. The program checks the supplied jets against the equation. The E-function hypothesis and global arithmetic bounds are input promises.

| Kind | Additional JSON input | Bound returned |
| --- | --- | --- |
| linear | functions, each with an optional rational point (default 1) | Nonzero integer linear forms in 1 and the values, at height equal to the largest absolute coefficient |
| polynomial | functions and nonnegative integer degree | Nonzero values of integer polynomials of total degree at most the given degree, at coefficient height |
| roots | functions giving the coefficients of a monic polynomial, starting with the constant coefficient and omitting the leading 1 | All real irrational roots, for all integer numerators and positive denominators |
| algebraic_argument | function with field modulus and nonzero argument | A real irrational value at the given algebraic argument, for all integer numerators and positive denominators |

For field inputs, present the coefficient field and argument together in a power basis for $\mathbb Q(\gamma)$ with integral primitive element $\gamma$. To use the manuscript's degree exponent, take this field to be $K(\alpha)$. The modulus is its monic irreducible integral polynomial with coefficients listed constant first. A field element is a rational number or a list of its rational coordinates in ascending powers of $\gamma$. This convention applies to the argument, each coefficient of each operator polynomial, and the initial derivatives. The growth hypothesis holds in all embeddings and the simultaneous denominator must clear the derivatives to algebraic integers. The resulting bound works for any embedding giving a real irrational value.

## From the input to the constant

1. The scalar constructor checks the Taylor recurrence and finds a monic polynomial Euler presentation. For a nonminimal operator with extraneous singularities it searches by total order and degree, testing the specified solution by an indicial order cap. Existence on the promised input follows from the E-operator theorem. Restriction of scalars and multiplication matrices give the number-field characteristic polynomial. [Scalar equations](holonomic.py) · [Field arithmetic](field.py)
2. Take the functional relations of a Laurent system by testing bounded-degree polynomial relations on enough exact Taylor coefficients. Saturate the resulting polynomial submodule by unimodular operations. Beukers' ordinary-point theorem makes its independent quotient basis independent at 1. Polynomial outputs use symmetric powers. [Systems and specialization](systems.py)
3. Form the two adjacent homogeneous orbit quotients, enumerate invariant graph charts, and test the rank strata by polynomial equations over the algebraic closure. Rank is measured at 1 in a rational E-value basis. At the unique winning rank pair, minimize the common denominator degree and recover its rational graph coefficients by elimination. [Orbit and chart construction](selection.py)
4. Compute an exact lower bound for a nonzero reduction minor, local orders and arithmetic constants. Pass the resulting packet to the existing multiplicity and threshold routines. The polynomial/root transfers account for rational dependence and the common rational polynomial factor, including repeated factors. [Analytic bounds](canonical.py) · [Transfers](transfer.py) · [Threshold routine](../quantitative/threshold.py)

The CLI option **--verify RESULT.json** recomputes the selected mode and compares every returned field. The numerical threshold packet has its own algebraic checks. Neither check formally verifies the new mathematics.

## Degree bound used by the chart implementation

For a connection $\partial+A$ of dimension $k$ with Laurent entries, let $R_0,R_\infty$ bound the losses of generalized order of horizontal solutions at zero and infinity. The systems for these bounds are $Y'=-AY$ and, in the coordinate $w=1/z$, $dY/dw=A(1/w)Y/w^2$. Take a primitive polynomial Plücker vector $p$ of an invariant subspace of rank $r$. Its exterior covariant derivative is $b(z)p$. Primitivity makes $b$ Laurent since $A$ is Laurent. A scalar horizontal multiplier $h$ satisfies $h'/h=-b$. Its real power exponents at zero and infinity are opposites, by Laurent integration. The coordinates of $hp$ are constant linear combinations of minors of fundamental solutions, so their generalized orders are at least $-rR_0$ and $-rR_\infty$ respectively. The minimum ordinary orders of the components of $p$ are 0 and $-\deg p$. Adding the two inequalities proves $\deg p\le r(R_0+R_\infty)$. At least one Plücker coordinate is nonzero at 1. Dividing by such a coordinate gives graph entries regular at 1 with this common degree bound.

For a constant matrix the horizontal solutions are exponential polynomials of polynomial degree at most $k-1$. If it is diagonalizable, every polynomial prefactor is constant. Over each exponential factor the exterior products have prefactor degree at most $r(k-1)$. Here the scalar multiplier has an exponential of a polynomial as its only nonconstant exponential part, and has no zeros or poles at finite points because $p$ is primitive and $b$ is polynomial. Linear independence of distinct exponential parts then gives the constant-matrix shortcuts used by the code. The independent size proof of the default majorant uses the right-factor bounds from v2.
