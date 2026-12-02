"""Exact examples for the root and number-field section. Run with SymPy 1.14."""

from functools import reduce

from sympy import Matrix, Poly, QQ, Rational, diag, eye, kronecker_product, symbols


X, z = symbols("X z")


def common_factor(coordinates):
    """Split monic coefficient-coordinate polynomials over the rationals."""
    polynomials = [Poly(a, X, domain=QQ) for a in coordinates]
    common = reduce(lambda a, b: a.gcd(b), polynomials).monic()
    return common, [p.exquo(common) for p in polynomials]


def trace_coefficients(matrix):
    """Characteristic coefficients from the traces of successive powers."""
    degree = matrix.rows
    power = eye(degree)
    traces = []
    coefficients = [1]
    for k in range(1, degree + 1):
        power *= matrix
        traces.append(power.trace())
        next_coefficient = -sum(coefficients[k - j] * traces[j - 1] for j in range(1, k + 1)) / k
        coefficients.append(next_coefficient.expand())
    return Poly.from_list(coefficients, X)


def main():
    # The two coordinates belong to the value basis (1,e).
    for g in ((X - 1)**2, (X - 1)**2 * (X**2 - 2)**2):
        common, remainder = common_factor([X * g, -g])
        assert common == Poly(g, X, domain=QQ)
        assert [p.as_expr() for p in remainder] == [X, -1]
    for rational in ((X - 1)**3, (X**2 - 2)**2, X**2 + 1):
        common, remainder = common_factor([rational])
        assert common.as_expr().expand() == rational.expand() and remainder[0].is_one

    # Tensor basis (1,i,s,s*i), with s^2=2; the matrices commute.
    i = kronecker_product(eye(2), Matrix([[0, -1], [1, 0]]))
    s = kronecker_product(Matrix([[0, 2], [1, 0]]), eye(2))
    alpha = i * s / 3
    assert i**2 == -eye(4) and s**2 == 2 * eye(4) and i * s == s * i
    U = (-i / 2) * alpha * z
    expected = Poly((X**2 - z**2 / 18)**2, X)
    assert Poly(U.charpoly(X).as_expr(), X) == expected and trace_coefficients(U) == expected
    factor = Poly(U.subs(z, 1).charpoly(X).as_expr(), X, domain=QQ).factor_list()[1]
    assert len(factor) == 1 and factor[0][1] == 2
    assert factor[0][0].monic() == Poly(X**2 - Rational(1, 18), X, domain=QQ)
    # lambda^2=1/18<1/16 implies 1+2*lambda<3/2 on the positive branch.
    assert 0 < Rational(1, 18) < Rational(1, 16) and 18 * Rational(3, 2) == 27

    # Nonmaximal power basis 1,sqrt(5): (1+sqrt(5))/2 is integral.
    generator = Matrix([[0, 5], [1, 0]])
    integral = (eye(2) + generator) / 2
    assert integral**2 - integral == eye(2)
    gram = diag(2, 10)
    assert gram.det() == 20 and not all(v.is_Integer for v in integral)
    assert all(v.is_Integer for v in gram.det() * integral)
    assert integral.charpoly(X).as_expr() == X**2 - X - 1
    print("Common-factor examples, quartic multiplication and trace formulas, and integral denominator check passed.")


if __name__ == "__main__":
    main()
