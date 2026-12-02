"""Rational restriction of a scalar equation over an embedded number field."""

from __future__ import annotations

from itertools import count
from math import factorial, lcm

import sympy as sp

from multiplicity.constant import Z, cancel_matrix, polynomial, rational

from .holonomic import euler_presentation


def rational_height(x):
    x = sp.Rational(x)
    return max(abs(int(x.p)), int(x.q))


def multiplication_generator(modulus):
    poly = polynomial(modulus)
    if poly.degree() < 1 or poly.LC() != 1 or not poly.is_irreducible:
        raise ValueError("The field modulus must be monic and irreducible over Q")
    if any(c.q != 1 for c in poly.all_coeffs()):
        raise ValueError("Use an integral primitive element for the power basis")
    d = poly.degree()
    g = sp.zeros(d)
    for i in range(d - 1):
        g[i + 1, i] = 1
    for i in range(d):
        g[i, d - 1] = -poly.nth(i)
    return poly, g


def field_element(value, generator):
    coeff = value if isinstance(value, list) else [value]
    if not coeff or len(coeff) > generator.rows:
        raise ValueError("Invalid power-basis field element")
    result = sp.zeros(generator.rows)
    for a in reversed(coeff):
        result = result * generator + rational(a) * sp.eye(generator.rows)
    return result


def scalar_output(a, row):
    """A rational polynomial ODE for an individual coordinate."""
    r = row
    stack = sp.zeros(0, a.rows)
    for _ in range(a.rows + 1):
        rows = stack.col_join(r)
        rel = rows.T.nullspace()
        if rel:
            den = sp.lcm([sp.denom(sp.cancel(x)) for x in rel[0]])
            return [sp.Poly(sp.cancel(x * den), Z) for x in rel[0]]
        stack = rows
        r = cancel_matrix(r.diff(Z) + r * a)
    raise ArithmeticError("Cyclic row did not close")


def last_free_index(op):
    shifts = [
        (i - j, j, coeff)
        for j, p in enumerate(op)
        for (i,), coeff in p.terms()
        if coeff
    ]
    shift = min(v[0] for v in shifts)
    t = sp.Dummy("n")
    ind = sum(c * sp.prod(t - k for k in range(j)) for s, j, c in shifts if s == shift)
    return max(
        (int(r) for r in sp.Poly(ind, t).ground_roots() if r.is_Integer and r >= 0),
        default=-1,
    )


def field_jets(blocks, initial):
    """Ordinary Taylor coefficients as multiplication matrices in the field."""
    d = blocks[0][0].rows
    shifts = {}
    t = sp.Dummy("index")
    for j, p in enumerate(blocks):
        for i, c in enumerate(p):
            if c.is_zero_matrix:
                continue
            key = i - j
            shifts[key] = shifts.get(key, sp.zeros(d)) + c * sp.prod(
                t - k for k in range(j)
            )
    lead = min(shifts)
    head = shifts[lead]
    det = sp.Poly(head.det(), t)
    last = max(
        (int(r) for r in det.ground_roots() if r.is_Integer and r >= 0), default=-1
    )
    if len(initial) <= last:
        raise ValueError(f"Field ODE needs initial jets through index {last}")
    series = []
    for n in count():
        rhs = sp.zeros(d)
        for shift, matrix in shifts.items():
            k = n + lead - shift
            if shift != lead and k >= 0:
                rhs -= matrix.subs(t, k) * series[k]
        pivot = head.subs(t, n)
        if n < len(initial):
            entry = initial[n] / factorial(n)
            if pivot * entry != rhs:
                raise ValueError(f"Inconsistent number-field Taylor jet at index {n}")
        else:
            entry = pivot.inv() * rhs
        series.append(entry)
        yield entry


def field_coordinates(raw):
    """Build certified rational Euler equations for coordinates of F(alpha*z)."""
    poly, g = multiplication_generator(raw["modulus"])
    d = g.rows
    alpha = field_element(raw["argument"], g)
    if alpha.is_zero_matrix:
        raise ValueError("The theorem requires a nonzero algebraic argument")
    blocks = [[field_element(x, g) for x in p] for p in raw["operator"]]
    if (
        not blocks
        or any(not p for p in blocks)
        or not any(not b.is_zero_matrix for b in blocks[-1])
    ):
        raise ValueError("Invalid scalar equation over the field")
    initial = [field_element(x, g) for x in raw["initial"]]
    from quantitative.threshold import integer

    C, D = integer(raw["C"], 1), integer(raw["D"], 1)
    jet = field_jets(blocks, initial)
    for _ in range(max(1, len(initial))):
        next(jet)
    if len(blocks) == 1:
        return [[sp.S.Zero] for _ in range(d)], 1, 1, poly, g

    # Restrict the differentiated equation of F(alpha*z) to scalars in Q.
    order = len(blocks) - 1
    coeff = [
        sum((a * alpha ** (i - j) * Z**i for i, a in enumerate(p)), sp.zeros(d))
        for j, p in enumerate(blocks)
    ]
    conn = sp.zeros(d * order)
    for j in range(order - 1):
        conn[j * d : (j + 1) * d, (j + 1) * d : (j + 2) * d] = sp.eye(d)
    inv = coeff[-1].inv()
    for j in range(order):
        conn[-d:, j * d : (j + 1) * d] = cancel_matrix(-inv * coeff[j])

    ops = [scalar_output(conn, sp.eye(conn.rows)[j, :]) for j in range(d)]
    max_n = max([0, *(last_free_index(op) for op in ops)])
    jets = field_jets(blocks, initial)
    scaled = [(alpha**n * next(jets) * factorial(n))[:, 0] for n in range(max_n + 1)]
    out = []
    for j, op in enumerate(ops):
        packet = {
            "operator": [
                [str(p.nth(k)) for k in range(max(0, int(p.degree()) if p else 0) + 1)]
                for p in op
            ],
            "initial": [str(col[j]) for col in scaled],
        }
        out.append(euler_presentation(packet))
    # If the entire equation and initial values are rational, so are all a_n.
    rational_input = all(m == m[0, 0] * sp.eye(d) for p in blocks for m in p) and all(
        m == m[0, 0] * sp.eye(d) for m in initial
    )
    a_norm = max(
        1, int(sp.ceiling(max(sum(abs(x) for x in alpha.row(j)) for j in range(d))))
    )
    b = lcm(*(int(x.q) for x in alpha))
    if rational_input:
        return out, C * a_norm, D * b, poly, g
    # Bound multiplication by a_n using the embedding matrix, then multiply by alpha^n.
    root = 1 + max(abs(int(poly.nth(i))) for i in range(d))
    norm = factorial(d) * max(1, root) ** (d * d)
    disc = abs(int(poly.discriminant()))
    return out, norm**2 * C * a_norm, disc * D * b, poly, g


def characteristic_polynomial(generator):
    """Output rational coefficient polynomials in the coordinates of F(alpha)."""
    x = sp.Symbol("X")
    a = sp.symbols(f"a0:{generator.rows}")
    m = sum((v * generator**j for j, v in enumerate(a)), sp.zeros(generator.rows))
    return m.charpoly(x).all_coeffs()


def rational_field_system(raw):
    """Use a single small restriction of scalars when F has rational coefficients."""
    poly, g = multiplication_generator(raw["modulus"])
    alpha = field_element(raw["argument"], g)
    if alpha.is_zero_matrix:
        raise ValueError("The theorem requires a nonzero algebraic argument")

    def rational_data(x):
        m = field_element(x, g)
        if m != m[0, 0] * sp.eye(g.rows):
            raise TypeError("Nonrational field coefficient")
        return str(m[0, 0])

    try:
        func = {
            "operator": [[rational_data(c) for c in p] for p in raw["operator"]],
            "initial": [rational_data(c) for c in raw["initial"]],
        }
    except TypeError:
        return None
    from quantitative.threshold import integer

    C, D = integer(raw["C"], 1), integer(raw["D"], 1)
    small = euler_presentation(func)
    d, k = g.rows, len(small)
    result = sp.zeros(d * k)
    for j in range(k - 1):
        result[j * d : (j + 1) * d, (j + 1) * d : (j + 2) * d] = sp.eye(d)
    for j, p in enumerate(small):
        block = sum(
            (c * alpha**i * Z**i for (i,), c in sp.Poly(p, Z).terms()), sp.zeros(d)
        )
        result[-d:, j * d : (j + 1) * d] = block
    norm = max(
        1, int(sp.ceiling(max(sum(abs(v) for v in alpha.row(j)) for j in range(d))))
    )
    denominator = lcm(*(int(x.q) for x in alpha))
    # All coordinates of every Euler jet share the same denominator at each N.
    return result, C * norm * 2 ** (k - 1), D * denominator, poly, g
