"""Compute and verify a multiplicity constant for a rational system Y'=AY.

Commands (Python 3 and SymPy are required)::

    python3 -m multiplicity.constant compute input.json --output certificate.json
    python3 -m multiplicity.constant verify certificate.json --input input.json
    python3 -m multiplicity.constant materialize certificate.json --max-bits 4096

Input is {"matrix": [[entry, ...], ...]}, where each entry is
{"numerator": [a0,a1,...], "denominator": [b0,b1,...]} in ascending
powers. Coefficients are integers or strings such as "-7/3". No input is
evaluated as Python or parsed as a symbolic expression.

With A=P/D, D monic and minimal, the certified formula is
    c=max(2, 1+q*R+C+(d_step+kappa+1)*q*(q-1)/2).
Here all formal solution coordinates have generalized order at least -R
at zero, kappa bounds their exponential rank, and
C=max(0,ceil(res_0 trace(A))). The ordinary and simple-pole branches are
small. A cyclic scalar equation detects regular singularities hidden by
higher-pole gauges. The remaining branch uses the explicit BCY bound.

The BCY integer may be impractically large. It is returned as an EXACT
integer-expression tree, never as a floating-point approximation. The
separate verifier checks rational identities and bound data without
expanding that integer. Materialization is optional and has an explicit
bit budget. Certificates concern the multiplicity estimate, not an
all-height Diophantine constant for any selected E-values.
"""

from __future__ import annotations

import argparse
from copy import deepcopy
import json
import re
import sys
from math import factorial, lcm
from pathlib import Path
from typing import Any

import sympy as sp


# The input domain contains arbitrary exact rational coefficients. Python's
# optional decimal-digit guard would otherwise reject valid finite inputs
# (and their certificates) merely because an integer has >4300 digits.
# The coefficient grammar remains strict and never evaluates input text.
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


Z = sp.Symbol("z")
X = sp.Symbol("X")
SCHEMA = "rational-system-multiplicity-certificate-v1"
RATIONAL_PATTERN = re.compile(r"[+-]?\d+(?:/[+-]?\d+)?\Z", re.ASCII)
INTEGER_PATTERN = re.compile(r"(?:0|[1-9]\d*)\Z", re.ASCII)
SOURCES = {
    "BCY2004": {
        "title": "Effective estimates for global relations on Euler-type series",
        "authors": "D. Bertrand, V. Chirskii, J. Yebbou",
        "url": "https://www.numdam.org/item/AFST_2004_6_13_2_241_0.pdf",
        "locations": "Remark 1.5, p.246; Section 3, pp.251-252; Lemma 3.1, p.253; Section 3.2, p.259",
        "use": "Explicit uniform generalized-order lower bound for arbitrary rational differential systems",
    },
    "FRapprox2025": {
        "title": "Rational approximations to values of E-functions",
        "authors": "S. Fischler, T. Rivoal",
        "url": "https://arxiv.org/pdf/2312.12043v2",
        "locations": "Section 3.1, Theorem A and Remark 1, p.9",
        "use": "Multiplicity interface allowing a nonzero zero-remainder space",
    },
    "direct_minor_bound": {
        "use": "The returned numerical formula follows from the local fundamental-matrix minor argument in this repository",
        "formula": "max(2,1+q*R+C+(d_step+kappa+1)*q*(q-1)/2)",
    },
}
SCOPE = {
    "input": "Any exactly represented square matrix A over Q(z)",
    "uniform_over": ["polynomial coefficient vectors p", "degree bounds m", "zero-remainder dimensions rho", "selected solution families"],
    "remainder_hypothesis": "Selected nonzero remainders are C-linearly independent and Nilsson at zero",
    "evaluation_hypothesis": "The evaluated point is ordinary for A and is not zero",
    "derivative_convention": "p^[j]=(d/dz+A^t)^j p; one-based column k is p^[k-1]",
    "functional_conclusion": "S >= (m+1)*(q-rho)-tau implies tau >= -c",
    "rank_conclusion": "If also tau>=0, columns 1<=k<tau+c have rank q-rho at every ordinary nonzero point",
    "upper_restriction_on_tau_needed_by_direct_minor_bound": False,
    "all_height_Diophantine_constant_computed": False,
}


class CertificateError(ValueError):
    """Malformed input or an identity/bound that fails verification."""


class MaterializationTooLarge(ValueError):
    """An exact integer exceeds the requested materialization budget."""


def check(condition: bool, message: str) -> None:
    if not condition:
        raise CertificateError(message)


def rational(value: Any) -> sp.Rational:
    if type(value) is int:
        return sp.Rational(value)
    check(type(value) is str and RATIONAL_PATTERN.fullmatch(value) is not None,
          "Coefficients must be integers or literal rational strings")
    parts = value.split("/")
    numerator = int(parts[0])
    denominator = int(parts[1]) if len(parts) == 2 else 1
    check(denominator != 0, "A rational denominator is zero")
    return sp.Rational(numerator, denominator)


def polynomial(values: Any, variable: sp.Symbol = Z) -> sp.Poly:
    check(type(values) is list and len(values) > 0, "A polynomial needs a nonempty coefficient array")
    return sp.Poly.from_list([rational(v) for v in reversed(values)], variable, domain=sp.QQ)


def poly_json(value: Any, variable: sp.Symbol = Z) -> list[str]:
    return [str(c) for c in reversed(sp.Poly(value, variable, domain=sp.QQ).all_coeffs())]


def rational_function(entry: Any) -> sp.Expr:
    check(type(entry) is dict and set(entry) == {"numerator", "denominator"},
          "A matrix entry needs only numerator and denominator arrays")
    numerator = polynomial(entry["numerator"])
    denominator = polynomial(entry["denominator"])
    check(not denominator.is_zero, "A rational-function denominator is zero")
    return sp.cancel(numerator.as_expr() / denominator.as_expr())


def rf_json(value: Any) -> dict:
    numerator, denominator = sp.fraction(sp.cancel(value))
    denominator = sp.Poly(denominator, Z, domain=sp.QQ)
    lead = denominator.LC()
    return {"numerator": poly_json(numerator / lead),
            "denominator": poly_json(denominator.as_expr() / lead)}


def matrix_json(matrix: sp.MatrixBase) -> list[list[dict]]:
    return [[rf_json(matrix[i, j]) for j in range(matrix.cols)] for i in range(matrix.rows)]


def read_matrix(data: Any, rows: int | None = None, cols: int | None = None) -> sp.Matrix:
    check(type(data) is list and len(data) > 0, "A matrix needs a nonempty row array")
    check(all(type(row) is list for row in data), "Invalid matrix row")
    width = len(data[0])
    check(width > 0 and all(len(row) == width for row in data), "Matrix rows have unequal lengths")
    check(rows is None or len(data) == rows, "Wrong matrix row count")
    check(cols is None or width == cols, "Wrong matrix column count")
    return sp.Matrix([[rational_function(entry) for entry in row] for row in data])


def input_matrix(data: Any) -> sp.Matrix:
    check(type(data) is dict and set(data) == {"matrix"}, "Input must contain only a matrix field")
    matrix = read_matrix(data["matrix"])
    check(matrix.rows == matrix.cols, "The system matrix must be square")
    return matrix


def cancel_matrix(matrix: sp.MatrixBase) -> sp.Matrix:
    return sp.Matrix(matrix).applyfunc(sp.cancel)


def matrix_equal(left: sp.MatrixBase, right: sp.MatrixBase) -> bool:
    return left.shape == right.shape and all(sp.cancel(v) == 0 for v in left - right)


def valuation(value: Any) -> int | None:
    """Order at zero, with None for the zero rational function."""
    numerator, denominator = sp.fraction(sp.cancel(value))
    np = sp.Poly(numerator, Z, domain=sp.QQ)
    if np.is_zero:
        return None
    dp = sp.Poly(denominator, Z, domain=sp.QQ)
    return min(m[0] for m in np.monoms()) - min(m[0] for m in dp.monoms())


def pole_order(matrix: sp.MatrixBase) -> int:
    return max([0] + [-v for item in matrix if (v := valuation(item)) is not None])


def residue(value: Any) -> sp.Rational:
    """Exact Laurent coefficient at z^-1, using finite series division."""
    numerator, denominator = sp.fraction(sp.cancel(value))
    nc = [rational(c) for c in poly_json(numerator)]
    dc = [rational(c) for c in poly_json(denominator)]
    if all(c == 0 for c in nc):
        return sp.Rational(0)
    nv = next(i for i, c in enumerate(nc) if c)
    dv = next(i for i, c in enumerate(dc) if c)
    target = dv - nv - 1
    if target < 0:
        return sp.Rational(0)
    nc, dc = nc[nv:], dc[dv:]
    quotient = []
    for n in range(target + 1):
        coefficient = nc[n] if n < len(nc) else sp.Rational(0)
        coefficient -= sum((dc[j] * quotient[n - j] for j in range(1, min(n, len(dc) - 1) + 1)), sp.Rational(0))
        quotient.append(coefficient / dc[0])
    return quotient[target]


def regular_value(value: Any, point: int = 0) -> sp.Rational:
    numerator, denominator = sp.fraction(sp.cancel(value))
    np, dp = sp.Poly(numerator, Z, domain=sp.QQ), sp.Poly(denominator, Z, domain=sp.QQ)
    check(dp.eval(point) != 0, "Evaluation requested at a pole")
    return np.eval(point) / dp.eval(point)


def integer_expression(value: int) -> dict:
    check(type(value) is int and value >= 0, "Expression leaves are nonnegative integers")
    return {"op": "int", "value": str(value)}


def expr_add(*terms: dict) -> dict:
    flat, total = [], 0
    for term in terms:
        for item in term["args"] if term["op"] == "add" else [term]:
            if item["op"] == "int":
                total += int(item["value"])
            else:
                flat.append(item)
    if total or not flat:
        flat.append(integer_expression(total))
    return flat[0] if len(flat) == 1 else {"op": "add", "args": flat}


def expr_mul(*factors: dict) -> dict:
    flat, total = [], 1
    for factor in factors:
        for item in factor["args"] if factor["op"] == "mul" else [factor]:
            if item["op"] == "int":
                total *= int(item["value"])
            else:
                flat.append(item)
    if total == 0:
        return integer_expression(0)
    if total != 1 or not flat:
        flat.insert(0, integer_expression(total))
    return flat[0] if len(flat) == 1 else {"op": "mul", "args": flat}


def expr_pow(base: dict, exponent: dict) -> dict:
    return {"op": "pow", "base": base, "exponent": exponent}


def expr_max(*terms: dict) -> dict:
    if all(term["op"] == "int" for term in terms):
        return integer_expression(max(int(term["value"]) for term in terms))
    return {"op": "max", "args": list(terms)}


def validate_expression(node: Any, depth: int = 0) -> None:
    check(depth <= 64 and type(node) is dict and "op" in node, "Invalid integer-expression tree")
    op = node["op"]
    if op == "int":
        check(set(node) == {"op", "value"} and type(node["value"]) is str
              and INTEGER_PATTERN.fullmatch(node["value"]) is not None, "Invalid integer-expression leaf")
    elif op == "pow":
        check(set(node) == {"op", "base", "exponent"}, "Invalid power node")
        validate_expression(node["base"], depth + 1)
        validate_expression(node["exponent"], depth + 1)
    else:
        check(op in ("add", "mul", "max") and set(node) == {"op", "args"}
              and type(node["args"]) is list and len(node["args"]) >= 2, "Invalid arithmetic node")
        for term in node["args"]:
            validate_expression(term, depth + 1)


def _power_capped(base: int, exponent: int, cap: int) -> int:
    """Exponentiation with no multiplication producing an integer >cap."""
    result, factor = 1, base
    while exponent:
        if exponent & 1:
            if factor and result > cap // factor:
                raise MaterializationTooLarge("Exact integer exceeds the requested bit budget")
            result *= factor
        exponent >>= 1
        if exponent:
            if factor and factor > cap // factor:
                raise MaterializationTooLarge("Exact integer exceeds the requested bit budget")
            factor *= factor
    return result


def _evaluate_capped(node: dict, cap: int) -> int:
    op = node["op"]
    if op == "int":
        result = int(node["value"])
    elif op == "add":
        result = 0
        for item in node["args"]:
            result += _evaluate_capped(item, cap)
            if result > cap:
                raise MaterializationTooLarge("Exact integer exceeds the requested bit budget")
    elif op == "mul":
        result = 1
        for item in node["args"]:
            value = _evaluate_capped(item, cap)
            if value and result > cap // value:
                raise MaterializationTooLarge("Exact integer exceeds the requested bit budget")
            result *= value
    elif op == "max":
        result = max(_evaluate_capped(item, cap) for item in node["args"])
    else:
        base = _evaluate_capped(node["base"], cap)
        # Generated powers have base >=2 and positive exponent. Requiring
        # this also avoids unnecessary giant-exponent work for malformed ASTs.
        check(base >= 2, "Materializable power nodes must have base at least two")
        exponent = _evaluate_capped(node["exponent"], cap.bit_length())
        result = _power_capped(base, exponent, cap)
    if result > cap:
        raise MaterializationTooLarge("Exact integer exceeds the requested bit budget")
    return result


def materialize(node: dict, max_bits: int = 4096) -> int:
    check(type(max_bits) is int and max_bits >= 1, "The materialization bit budget must be positive")
    validate_expression(node)
    return _evaluate_capped(node, (1 << max_bits) - 1)


def common_data(matrix: sp.MatrixBase) -> tuple[sp.Poly, sp.Matrix, dict]:
    denominator = sp.Poly(1, Z, domain=sp.QQ)
    for entry in matrix:
        den = sp.Poly(sp.fraction(sp.cancel(entry))[1], Z, domain=sp.QQ).monic()
        denominator = denominator.lcm(den).monic()
    numerators = cancel_matrix(matrix * denominator.as_expr())
    polys = [denominator] + [sp.Poly(entry, Z, domain=sp.QQ) for entry in numerators]
    numerator_degree = max([-1] + [int(p.degree()) for p in polys[1:] if not p.is_zero])
    denominator_degree = int(denominator.degree())
    d_step = max(0, denominator_degree - 1, numerator_degree)
    d_bcy = max(denominator_degree, numerator_degree)
    residue_trace = sum((residue(matrix[i, i]) for i in range(matrix.rows)), sp.Rational(0))
    data = {
        "D": poly_json(denominator.as_expr()),
        "P": [[poly_json(numerators[i, j]) for j in range(matrix.cols)] for i in range(matrix.rows)],
        "D_is_monic_minimal_common_denominator": True,
        "degree_D": denominator_degree,
        "maximum_degree_P_entry": numerator_degree,
        "d_step": d_step,
        "d_BCY": d_bcy,
        "residue_trace_at_zero": str(residue_trace),
        "C": str(max(0, int(sp.ceiling(residue_trace)))),
        "h": matrix.rows * (matrix.rows - 1) // 2,
    }
    return denominator, numerators, data


def bcy_bound(q: int, denominator: sp.Poly, numerators: sp.MatrixBase) -> tuple[dict, dict]:
    polys = [denominator] + [sp.Poly(v, Z, domain=sp.QQ) for v in numerators]
    degree = max(int(p.degree()) for p in polys if not p.is_zero)
    coefficients = [c for p in polys for c in p.all_coeffs()]
    lcd = lcm(*(int(c.q) for c in coefficients))
    maximum = max(abs(c) for c in coefficients)
    height = max(1, lcd, int(sp.ceiling(maximum)))
    a = 2 * (degree + 1) * q
    exponent = expr_pow(integer_expression(a), expr_pow(integer_expression(a), integer_expression(8 * q)))
    bound = expr_add(expr_pow(integer_expression(2 * height), exponent),
                     integer_expression(5 * (degree + 1) * q * q))
    return bound, {
        "coefficient_denominator_lcm": str(lcd),
        "maximum_absolute_coefficient": str(maximum),
        "H": str(height),
        "d_BCY": degree,
        "a": str(a),
        "exponent_C_BCY": exponent,
        "formula_R": "(2*H)^(a^(a^(8*q)))+5*(d_BCY+1)*q^2",
        "height_definition": "H bounds the common coefficient denominator and every absolute coefficient of monic D and P=D*A",
    }


def nabla(matrix: sp.MatrixBase, vector: sp.MatrixBase) -> sp.Matrix:
    return cancel_matrix(vector.diff(Z) + matrix.T * vector)


def fuchs_data(coefficients: list[sp.Expr], q: int) -> tuple[bool, list[dict]]:
    checks = []
    for j, coefficient in enumerate(coefficients):
        order = valuation(coefficient)
        checks.append({"derivative_power": j, "order_at_zero": "infinity" if order is None else order,
                       "required_minimum": j - q, "passes": order is None or order >= j - q})
    return all(item["passes"] for item in checks), checks


def indicial_data(coefficients: list[sp.Expr], inverse_gauge: sp.MatrixBase, q: int) -> tuple[int, dict]:
    def falling(length: int) -> sp.Expr:
        return sp.prod(X - j for j in range(length))
    indicial = falling(q)
    for j, coefficient in enumerate(coefficients):
        indicial += regular_value(Z ** (q - j) * coefficient) * falling(j)
    polynomial_i = sp.Poly(indicial, X, domain=sp.QQ)
    check(polynomial_i.degree() == q and polynomial_i.LC() == 1, "Indicial polynomial is not monic of the expected degree")
    root_bound = int(sp.ceiling(1 + max(abs(c) for c in polynomial_i.all_coeffs()[1:])))
    gauge_pole = pole_order(inverse_gauge)
    bound = root_bound + q - 1 + gauge_pole
    return bound, {"indicial_polynomial": poly_json(polynomial_i.as_expr(), X),
                   "integer_Cauchy_root_bound": str(root_bound),
                   "inverse_gauge_pole_order": gauge_pole,
                   "formula_R": "B+q-1+g"}


def cyclic_certificate(matrix: sp.MatrixBase, denominator: sp.Poly) -> tuple[dict, list[sp.Expr], sp.Matrix]:
    q = matrix.rows
    basepoint = next(b for b in range(1, int(denominator.degree()) + 2) if denominator.eval(b) != 0)
    u = sp.zeros(q, 1)
    for j in range(q):
        jet = u
        for _ in range(j):
            jet = nabla(matrix, jet)
        correction = sp.eye(q).col(j) - jet.applyfunc(lambda value: regular_value(value, basepoint))
        u += correction * (Z - basepoint) ** j / factorial(j)
    u = cancel_matrix(u)
    columns = [u]
    for _ in range(q):
        columns.append(nabla(matrix, columns[-1]))
    gauge = sp.Matrix.hstack(*columns[:q])
    check(matrix_equal(gauge.applyfunc(lambda value: regular_value(value, basepoint)), sp.eye(q)),
          "Cyclic jet construction failed")
    inverse = cancel_matrix(gauge.inv())
    scalar = cancel_matrix(-inverse * columns[q])
    coefficients = list(scalar)
    inverse_gauge = inverse.T
    passes, checks = fuchs_data(coefficients, q)
    return {
        "basepoint": basepoint,
        "u": matrix_json(u),
        "G": matrix_json(gauge),
        "inverse_gauge": matrix_json(inverse_gauge),
        "scalar_coefficients_a0_through_aqminus1": [rf_json(v) for v in coefficients],
        "scalar_operator_convention": "L=partial^q+sum_{j=0}^{q-1} a_j partial^j; Y=G^(-t)(y,...,y^(q-1))^t",
        "fuchs_checks": checks,
        "scalar_Fuchs_test_passes": passes,
    }, coefficients, inverse_gauge


def constant_expression(q: int, bound_r: dict, c_trace: int, d_step: int, kappa: int) -> dict:
    h = q * (q - 1) // 2
    return expr_max(integer_expression(2), expr_add(
        expr_mul(integer_expression(q), bound_r),
        integer_expression(1 + c_trace + (d_step + kappa + 1) * h)))


def compute_certificate(input_data: dict) -> dict:
    matrix = input_matrix(input_data)
    q = matrix.rows
    denominator, numerators, common = common_data(matrix)
    pole = pole_order(matrix)
    local: dict = {"pole_order_at_zero": pole}
    if pole == 0:
        local.update(branch="ordinary", R=integer_expression(0), kappa=0)
    elif pole == 1:
        residue_matrix = matrix.applyfunc(residue)
        row_sums = [sum(abs(residue_matrix[i, j]) for j in range(q)) for i in range(q)]
        maximum = max(row_sums)
        local.update(branch="simple_pole", R=integer_expression(int(sp.ceiling(maximum))), kappa=0,
                     residue_matrix=[[str(residue_matrix[i, j]) for j in range(q)] for i in range(q)],
                     absolute_residue_row_sums=[str(v) for v in row_sums],
                     maximum_absolute_residue_row_sum=str(maximum))
    else:
        cyclic, coefficients, inverse_gauge = cyclic_certificate(matrix, denominator)
        local["cyclic"] = cyclic
        if cyclic["scalar_Fuchs_test_passes"]:
            bound, details = indicial_data(coefficients, inverse_gauge, q)
            local.update(branch="cyclic_fuchs", R=integer_expression(bound), kappa=0, regular_singular_data=details)
        else:
            bound, details = bcy_bound(q, denominator, numerators)
            local.update(branch="bcy_irregular", R=bound, kappa=pole - 1, BCY_data=details)
    expression = constant_expression(q, local["R"], int(common["C"]), common["d_step"], local["kappa"])
    certificate = {
        "schema": SCHEMA,
        "input": {"matrix": matrix_json(matrix)},
        "dimension": q,
        "common_data": common,
        "local_data": local,
        "constant_expression": expression,
        "constant_integer": expression["value"] if expression["op"] == "int" else None,
        "source_references": deepcopy(SOURCES),
        "scope": deepcopy(SCOPE),
    }
    verify_certificate(certificate)
    return certificate


def verify_cyclic(data: dict, matrix: sp.MatrixBase, denominator: sp.Poly) -> tuple[list[sp.Expr], sp.Matrix, bool]:
    """Check a supplied gauge by identities; do not rerun its construction."""
    q = matrix.rows
    expected_basepoint = next(b for b in range(1, int(denominator.degree()) + 2) if denominator.eval(b) != 0)
    check(type(data.get("basepoint")) is int and data["basepoint"] == expected_basepoint, "Incorrect cyclic basepoint")
    u = read_matrix(data["u"], q, 1)
    for entry in u:
        numerator, den = sp.fraction(sp.cancel(entry))
        check(sp.Poly(den, Z).degree() == 0 and sp.Poly(numerator, Z).degree() <= q - 1,
              "The cyclic vector is not a polynomial of the specified degree")
    gauge = read_matrix(data["G"], q, q)
    inverse_gauge = read_matrix(data["inverse_gauge"], q, q)
    columns, current = [], u
    for _ in range(q):
        columns.append(current)
        current = nabla(matrix, current)
    check(matrix_equal(gauge, sp.Matrix.hstack(*columns)), "Incorrect cyclic derivative columns")
    check(matrix_equal(gauge.applyfunc(lambda value: regular_value(value, expected_basepoint)), sp.eye(q)),
          "Cyclic gauge does not have the prescribed ordinary fiber")
    check(matrix_equal(gauge.T * inverse_gauge, sp.eye(q)), "Incorrect inverse cyclic gauge")
    encoded = data["scalar_coefficients_a0_through_aqminus1"]
    check(type(encoded) is list and len(encoded) == q, "Wrong number of scalar coefficients")
    coefficients = [rational_function(value) for value in encoded]
    check(matrix_equal(current + gauge * sp.Matrix(coefficients), sp.zeros(q, 1)), "Incorrect scalar annihilator identity")
    companion = sp.zeros(q)
    for j in range(q - 1):
        companion[j, j + 1] = 1
    for j in range(q):
        companion[q - 1, j] = -coefficients[j]
    check(matrix_equal(matrix * inverse_gauge - inverse_gauge.diff(Z), inverse_gauge * companion),
          "Incorrect differential gauge identity")
    passes, checks = fuchs_data(coefficients, q)
    check(data.get("fuchs_checks") == checks and data.get("scalar_Fuchs_test_passes") is passes,
          "Incorrect scalar Fuchs certificate")
    check(data.get("scalar_operator_convention") ==
          "L=partial^q+sum_{j=0}^{q-1} a_j partial^j; Y=G^(-t)(y,...,y^(q-1))^t",
          "Incorrect scalar operator convention")
    return coefficients, inverse_gauge, passes


def verify_certificate(certificate: Any, input_data: dict | None = None) -> dict:
    check(type(certificate) is dict and certificate.get("schema") == SCHEMA, "Unknown certificate schema")
    matrix = input_matrix(certificate["input"])
    q = matrix.rows
    check(certificate.get("dimension") == q, "Incorrect system dimension")
    if input_data is not None:
        check(matrix_equal(matrix, input_matrix(input_data)), "Certificate does not match the supplied input")
    denominator, numerators, expected_common = common_data(matrix)
    check(certificate.get("common_data") == expected_common, "Common denominator, degree, residue, or trace bound is incorrect")
    local = certificate["local_data"]
    check(type(local) is dict, "Malformed local data")
    pole = pole_order(matrix)
    check(local.get("pole_order_at_zero") == pole, "Incorrect pole order at zero")
    if pole == 0:
        expected_r, expected_kappa, expected_branch = integer_expression(0), 0, "ordinary"
    elif pole == 1:
        residue_matrix = matrix.applyfunc(residue)
        rows = [sum(abs(residue_matrix[i, j]) for j in range(q)) for i in range(q)]
        maximum = max(rows)
        check(local.get("residue_matrix") == [[str(residue_matrix[i, j]) for j in range(q)] for i in range(q)],
              "Incorrect residue matrix")
        check(local.get("absolute_residue_row_sums") == [str(v) for v in rows]
              and local.get("maximum_absolute_residue_row_sum") == str(maximum), "Incorrect residue norm bound")
        expected_r, expected_kappa, expected_branch = integer_expression(int(sp.ceiling(maximum))), 0, "simple_pole"
    else:
        coefficients, inverse_gauge, passes = verify_cyclic(local["cyclic"], matrix, denominator)
        if passes:
            bound, details = indicial_data(coefficients, inverse_gauge, q)
            check(local.get("regular_singular_data") == details, "Incorrect indicial polynomial, root bound, or gauge pole bound")
            expected_r, expected_kappa, expected_branch = integer_expression(bound), 0, "cyclic_fuchs"
        else:
            expected_r, details = bcy_bound(q, denominator, numerators)
            check(local.get("BCY_data") == details, "Incorrect BCY degree, height, or exponent data")
            expected_kappa, expected_branch = pole - 1, "bcy_irregular"
    check(local.get("branch") == expected_branch, "Incorrect local branch")
    validate_expression(local.get("R"))
    check(local["R"] == expected_r and local.get("kappa") == expected_kappa, "Incorrect local order or exponential-rank bound")
    expected_constant = constant_expression(q, expected_r, int(expected_common["C"]),
                                            expected_common["d_step"], expected_kappa)
    validate_expression(certificate.get("constant_expression"))
    check(certificate["constant_expression"] == expected_constant, "Incorrect multiplicity constant expression")
    expected_integer = expected_constant["value"] if expected_constant["op"] == "int" else None
    check(certificate.get("constant_integer") == expected_integer, "Incorrect materialized constant field")
    check(certificate.get("source_references") == SOURCES and certificate.get("scope") == SCOPE,
          "Incorrect source or scope metadata")
    return {"verified": True, "dimension": q, "branch": expected_branch,
            "constant_integer": expected_integer, "constant_is_exact_compressed_expression": expected_integer is None}


def _load(path: Path) -> dict:
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    subparsers = parser.add_subparsers(dest="command", required=True)
    compute_parser = subparsers.add_parser("compute", help="Produce an exact multiplicity certificate")
    compute_parser.add_argument("input", type=Path)
    compute_parser.add_argument("--output", type=Path, required=True)
    verify_parser = subparsers.add_parser("verify", help="Independently verify a certificate's identities and bounds")
    verify_parser.add_argument("certificate", type=Path)
    verify_parser.add_argument("--input", type=Path)
    materialize_parser = subparsers.add_parser("materialize", help="Expand the exact integer only within an explicit bit budget")
    materialize_parser.add_argument("certificate", type=Path)
    materialize_parser.add_argument("--max-bits", type=int, default=4096)
    args = parser.parse_args()
    try:
        if args.command == "compute":
            certificate = compute_certificate(_load(args.input))
            args.output.write_text(json.dumps(certificate, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            print(json.dumps({"output": str(args.output), **verify_certificate(certificate)}, sort_keys=True))
        elif args.command == "verify":
            print(json.dumps(verify_certificate(_load(args.certificate), _load(args.input) if args.input else None), sort_keys=True))
        else:
            certificate = _load(args.certificate)
            verify_certificate(certificate)
            print(materialize(certificate["constant_expression"], args.max_bits))
    except (CertificateError, MaterializationTooLarge, KeyError, TypeError, json.JSONDecodeError) as error:
        parser.exit(2, f"Certificate error: {error}\n")


if __name__ == "__main__":
    main()
