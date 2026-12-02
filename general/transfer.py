"""Linear, polynomial, rational-root and number-field reductions for canonical mode."""

from __future__ import annotations

from fractions import Fraction
from functools import reduce
from math import lcm, prod

import sympy as sp

from multiplicity import constant as mult
from quantitative.threshold import ast_int, integer

from .canonical import independent_system, linear_bound, rank_basis
from .field import (
    characteristic_polynomial,
    field_coordinates,
    field_element,
    field_jets,
    rational_field_system,
)
from .measure import scalar_size
from .systems import System, monomials, product_jet, scalar_system, symmetric_matrix

z = mult.Z


def polynomial_system(sys, variables, expressions, C, D):
    degree = max(int(sp.Poly(p, *variables).total_degree()) for p in expressions)
    powers = [t for j in range(degree + 1) for t in monomials(len(variables), j)]
    pos = {v: i for i, v in enumerate(powers)}
    rows = sp.zeros(len(expressions), len(powers))
    for k, p in enumerate(expressions):
        for m, v in sp.Poly(p, *variables).terms():
            rows[k, pos[m]] = v
    return (
        System(symmetric_matrix(sys.a, powers), product_jet(sys, powers)),
        rows,
        max(1, C**degree, max(1, degree) * C),
        D**degree,
    )


def field_system(raw):
    fast = rational_field_system(raw)
    if fast is None:
        euler, C, D, _poly, g = field_coordinates(raw)
        blocks = []
        offsets = []
        start = 0
        for rule in euler:
            dim = len(rule)
            a = sp.zeros(dim)
            for i in range(dim - 1):
                a[i, i + 1] = 1 / z
            for j, v in enumerate(rule):
                a[-1, j] = sp.cancel(v / z)
            blocks.append(a)
            offsets.append(start)
            start += dim
        conn = sp.diag(*blocks)
        C *= 2 ** (max(map(len, euler)) - 1)

        def layout(col, n):
            return sp.Matrix(
                [col[j] * n**v for j, eq in enumerate(euler) for v in range(len(eq))]
            )
    else:
        theta, C, D, _poly, g = fast
        conn = mult.cancel_matrix(theta / z)
        offsets = list(range(g.rows))

        def layout(col, n):
            return sp.Matrix.vstack(*(col * n**j for j in range(theta.rows // g.rows)))

    alpha = field_element(raw["argument"], g)
    blocks = [[field_element(c, g) for c in p] for p in raw["operator"]]
    jets = field_jets(blocks, [field_element(c, g) for c in raw["initial"]])
    values = []
    power = sp.eye(g.rows)

    def jet(n):
        nonlocal power
        while len(values) <= n:
            values.append(layout((power * next(jets))[:, 0], len(values)))
            power = power * alpha
        return values[n]

    variables = sp.symbols(f"v0:{conn.rows}")
    chi = characteristic_polynomial(g)
    replace = dict(zip(sp.symbols(f"a0:{g.rows}"), [variables[i] for i in offsets]))
    # Rows after 1 are coefficients in ascending order of X.
    expressions = [sp.S.One, *[v.subs(replace) for v in reversed(chi[1:])]]
    return polynomial_system(System(conn, jet), variables, expressions, C, D)


def root_bound(sys, rows, C, D, eps):
    d = rows.rows - 1
    original_C = C
    original_rows = rows
    sys, projected, C, D = independent_system(sys, rows, C, D)
    chosen, relative = rank_basis(projected)
    indices = list(projected.T.rref()[1])
    t = len(indices)
    x = sp.Symbol("X")
    polys = [
        sp.Poly(
            relative[0, i] * x**d + sum(relative[j + 1, i] * x**j for j in range(d)),
            x,
            domain=sp.QQ,
        )
        for i in range(t)
    ]
    gcd = reduce(lambda a, b: a.gcd(b), polys).monic()
    residual = [p.exquo(gcd) for p in polys]
    m = d - gcd.degree()
    denominators = [ast_int(1)]
    for factor, _ in sp.factor_list(gcd)[1]:
        if factor.degree() < 2:
            continue
        P = factor.clear_denoms(convert=True)[1].primitive()[1]
        a = P.LC()
        S = 2 + max(int(sp.ceiling(abs(P.nth(j) / a))) for j in range(P.degree()))
        L = max(
            1, sum(j * abs(P.nth(j)) * S ** (j - 1) for j in range(1, P.degree() + 1))
        )
        denominators.append(ast_int(int(L)))
    module = None
    if m:
        majorant = original_C * 3**original_C
        original_magnitudes = [
            max(
                1, int(sp.ceiling(sum(abs(v) for v in original_rows.row(k)) * majorant))
            )
            for k in indices
        ]
        U = max(
            [
                1,
                *[
                    int(
                        sp.ceiling(
                            sum(
                                magnitude * abs(p.nth(j))
                                for magnitude, p in zip(original_magnitudes, residual)
                            )
                        )
                    )
                    for j in range(m + 1)
                ],
            ]
        )
        S = 2 + U
        L = U * sum(j * S ** (j - 1) for j in range(1, m + 1))
        den = lcm(*(int(v.q) for p in residual for v in p.all_coeffs()))
        V = max(
            [
                1,
                *[
                    int(sum(abs(den * p.nth(j)) * S**j for j in range(m + 1)))
                    for p in residual
                ],
            ]
        )
        # 'chosen' already represents an independent basis of values in 'sys'.
        from .canonical import compute_module

        if t > 1:
            module = compute_module(sys, chosen, C, D, eps / m)
            base = module["numerical_certificate"]["constant"]["denominator"]
        else:
            base = ast_int(1)
        factor = den * L * V ** int(sp.ceiling(t - 1 + eps / m))
        denominators.append({"op": "mul", "args": [ast_int(factor), base]})
    return {
        "coefficient_rank": t,
        "degree": d,
        "residual_degree": m,
        "rational_gcd": str(gcd.as_expr()),
        "height_exponent": str(d * t + eps),
        "constant": {
            "numerator": "1",
            "denominator": {"op": "max", "args": denominators},
        },
        "module": module,
    }


def canonical_result(data):
    from .measure import compute

    # Share the validated input model, epsilon and growth normalization.
    coarse = compute(data)
    kind = data["kind"]
    eps = Fraction(coarse["epsilon"])
    if kind == "algebraic_argument":
        sys, rows, C, D = field_system(data["function"])
    else:
        functions = data["functions"]
        sys, rows = scalar_system(functions)
        sizes = [scalar_size(f) for f in functions]
        C = max(v[2] for v in sizes)
        D = prod(v[3] for v in sizes)
        if kind == "polynomial":
            degree = integer(data["degree"])
            variables = sp.symbols(f"v0:{sys.a.rows}")
            outputs = rows[1:, :] * sp.Matrix(variables)
            pows = [p for j in range(degree + 1) for p in monomials(len(outputs), j)]
            expressions = [sp.prod(a**d for a, d in zip(outputs, p)) for p in pows]
            sys, rows, C, D = polynomial_system(sys, variables, expressions, C, D)
    if kind in ("algebraic_argument", "roots"):
        result = root_bound(sys, rows, C, D, eps)
    else:
        result = linear_bound(sys, rows, C, D, eps)
        result["constant"] = {
            "numerator": "1",
            "denominator": {
                "op": "mul",
                "args": [
                    result["basis_constant"]["denominator"],
                    ast_int(int(result["divide_basis_constant_by"])),
                ],
            },
        }
    return {
        "method": "canonical-module-v1",
        "kind": kind,
        "epsilon": str(eps),
        **result,
    }
