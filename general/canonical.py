"""Construct the fixed module and derive its actual v2 numerical packet."""

from __future__ import annotations

from itertools import combinations, count
from math import factorial, lcm, prod

import sympy as sp

from multiplicity import constant as mult
from quantitative import threshold

from .selection import maximize, quotient_datum, value_reducer
from .systems import (
    System,
    assignments,
    exact_int,
    lattice,
    order_loss,
    product_jet,
)

z = mult.Z


def arithmetic(expr, coords, C, D):
    """Simultaneous growth and common denominator for one polynomial output."""
    p = sp.Poly(expr, z, *coords, domain=sp.QQ)
    terms = p.terms()
    size = max(sum(m[1:]) for m, _ in terms)
    shift = max(m[0] for m, _ in terms)
    lead = sum(abs(v) * C ** sum(m[1:]) for m, v in terms)
    growth = max(1, int(sp.ceiling(lead)), 2**shift * max(1, size) * C)
    den = lcm(*(int(v.q) for _, v in terms)) * D**size
    return growth, den


def common_arithmetic(expressions, coords, C, D):
    pairs = [arithmetic(v, coords, C, D) for v in expressions]
    return max(a for a, _ in pairs), prod(d for _, d in pairs)


def polynomial_output(expr, coords, sys):
    terms = sp.Poly(expr, z, *coords).terms()
    powers = [p[1:] for p, c in terms]
    evaluate = product_jet(sys, powers)
    return lambda n: sum(
        c * evaluate(n - p[0])[i] for i, (p, c) in enumerate(terms) if n >= p[0]
    )


def minor_bounds(expr, coords, sys, C, D):
    if not expr.free_symbols.intersection(coords):
        p = sp.Poly(expr, z)
        return min(i[0] for i, c in p.terms() if c), abs(p.eval(1))
    growth, _ = arithmetic(expr, coords, C, D)
    jet = polynomial_output(expr, coords, sys)
    partial = sp.S.Zero
    first = None
    for i in count():
        value = jet(i)
        if value and first is None:
            first = i
        partial += value
        if i + 2 >= 2 * growth:
            tail = sp.Rational(2 * growth ** (i + 2), factorial(i + 1))
            if abs(partial) > tail and first is not None:
                return first, abs(partial) - tail


def independent_system(sys, rows, C, D):
    basis, killed = assignments(sys)
    lift = basis[:, killed:]
    quotient = mult.cancel_matrix(basis.inv()[killed:, :])
    # Force first basis vector to be the designated constant function.
    one = mult.cancel_matrix(quotient * rows[0, :].T)
    comp, _ = lattice(one)
    unit = mult.cancel_matrix(comp.inv() * one)[0]
    if z in unit.free_symbols or unit == 0:
        raise ArithmeticError("The constant has a nonprimitive quotient coordinate")
    comp[:, 0] *= unit
    lift = mult.cancel_matrix(lift * comp)
    quotient = mult.cancel_matrix(comp.inv() * quotient)
    a = mult.cancel_matrix(quotient * (lift.diff(z) + sys.a.T * lift)).T
    old_coords = sp.symbols(f"x0:{sys.a.rows}")
    expressions = lift.T * sp.Matrix(old_coords)
    growth, den = common_arithmetic(expressions, old_coords, C, D)
    get = [polynomial_output(v, old_coords, sys) for v in expressions]
    new = System(a, lambda n: sp.Matrix([f(n) for f in get]))
    return new, rows * quotient.T.subs(z, 1), growth, den


def rank_basis(rows):
    indices = rows.T.rref()[1]
    chosen = rows[list(indices), :]
    if not indices or indices[0] != 0:
        raise ValueError("The first output must be the constant 1")
    cols = list(chosen.rref()[1])
    return chosen, rows[:, cols] * chosen[:, cols].inv()


def laurent_norm(a):
    maximum = sp.S.Zero
    for i in range(a.rows):
        total = sp.S.Zero
        for v in a.row(i):
            num, den = sp.fraction(sp.cancel(v))
            dp = sp.Poly(den, z)
            if len(dp.terms()) != 1:
                raise ArithmeticError("Unexpected nonzero Laurent pole")
            for (power,), c in sp.Poly(num, z).terms():
                exponent = power - dp.degree()
                total += abs(c / dp.LC()) * (
                    sp.Rational(3, 2) ** exponent if exponent >= 0 else 2 ** (-exponent)
                )
        maximum = max(maximum, total)
    return int(sp.ceiling(maximum))


def compute_module(sys, chosen, C, D, eps):
    n = chosen.rows - 1
    delta = eps / (2 * (n + (n + 1) * (n + eps)))
    degree, conn, beta, psi, coords = quotient_datum(sys, chosen[1:, :], delta)
    cols, e = maximize(sys, conn, psi, coords)
    r = cols.cols
    I = list(cols.T.rref()[1])
    small = mult.cancel_matrix(cols[I, :].inv() * (cols.diff(z) + conn * cols)[I, :]).T
    target = beta * cols.subs(z, 1)
    reduction = mult.cancel_matrix(psi * cols)
    reduce = value_reducer(sys, coords, e)
    for row_ids in combinations(range(reduction.rows), e):
        for col_ids in combinations(range(r), e):
            sub = reduction.extract(row_ids, col_ids)
            det = sub.det()
            if reduce(det.subs(z, 1)):
                break
        else:
            continue
        break
    else:
        raise ArithmeticError("Chosen reduction rank has no minor")
    first, ell = minor_bounds(det, coords, sys, C, D)
    cd, _ = arithmetic(det, coords, C, D)
    radius = min(
        sp.Rational(1, 2),
        ell / (2 * cd**2 * 3 ** int(sp.ceiling(3 * sp.Rational(cd, 2)))),
    )
    selected = reduction[list(row_ids), :]
    h, d = common_arithmetic(selected, coords, C, D)
    size = max(h, d)
    # All column solutions of the restricted system, including beta, obey the
    # same ordinary-point propagator bound; no connection matrix is evaluated.
    base_norm = max(1, max(abs(v) for v in target)) * 3 ** laurent_norm(small)
    theta_norm = max(
        1, max(sum(abs(v) for v in chosen.row(i)) for i in range(n + 1)) * C * 3**C
    )
    by = (n + 1) * theta_norm * base_norm
    ha, _ = common_arithmetic(sub.adjugate(), coords, C, D)
    ba = ha * 3 ** (2 * ha)
    d_beta = lcm(*(int(v.q) for v in target))
    pole = mult.pole_order(small)
    numerator = (small * z**pole).applyfunc(sp.cancel)
    d_b = lcm(*(int(v.q) for x in numerator for v in sp.Poly(x, z).all_coeffs()))
    c1 = mult.compute_certificate({"matrix": mult.matrix_json(small)})
    packet = {
        "n": n,
        "r": r,
        "e": e,
        "s": conn.rows,
        "c1": exact_int(c1["constant_expression"]),
        "c2": int(first) + order_loss(small),
        "C0": (4 * size**2) ** (r * r),
        "C1": 4 * size,
        "A1": int(sp.ceiling(9 * r * base_norm)),
        "A2": int(sp.ceiling(2 * e**2 / ell * ba * by * r * size * 3 ** (4 * size))),
        "d_B": d_b,
        "d_beta": d_beta,
        "r0": str(radius),
        "epsilon": str(eps),
        "delta": str(delta),
    }
    # The denominator of the hard-coded '2' must stay exact for polynomial minors.
    inputs = {"parameters": packet}
    end = threshold.compute(inputs)
    threshold.verify(inputs, end)
    return {
        "auxiliary_degree": degree,
        "quotient_rank": conn.rows,
        "module_rank": r,
        "remainder_rank": e,
        "module_basis": mult.matrix_json(cols),
        "module_connection": mult.matrix_json(small),
        "multiplicity": c1,
        "packet": inputs,
        "numerical_certificate": end,
    }


def linear_bound(sys, rows, C, D, eps):
    sys, rows, C, D = independent_system(sys, rows, C, D)
    chosen, relative = rank_basis(rows)
    rank = chosen.rows
    den = lcm(*(int(x.q) for x in relative))
    k = max(1, max(sum(abs(v) for v in relative[:, j]) * den for j in range(rank)))
    divisor = int(den * k ** int(sp.ceiling(rank - 1 + eps)))
    if rank > 1:
        module = compute_module(sys, chosen, C, D, eps)
        constant = module["numerical_certificate"]["constant"]
    else:
        module = None
        constant = {"numerator": "1", "denominator": {"op": "int", "value": "1"}}
    return {
        "rank": rank,
        "height_exponent": str(rank - 1 + eps),
        "basis_indices": list(rows.T.rref()[1]),
        "coordinates": [
            [str(v) for v in relative.row(i)] for i in range(relative.rows)
        ],
        "basis_constant": constant,
        "divide_basis_constant_by": str(divisor),
        "module": module,
    }
