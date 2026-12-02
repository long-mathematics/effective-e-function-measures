"""Exact rational systems, polynomial lattices and specialized E-value relations."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from itertools import combinations_with_replacement

import sympy as sp

from multiplicity import constant as mult

from .holonomic import coefficients, euler_presentation

z = mult.Z


def exact_int(tree):
    if tree["op"] == "int":
        return int(tree["value"])
    values = [exact_int(t) for t in tree.get("args", [])]
    if tree["op"] == "pow":
        return exact_int(tree["base"]) ** exact_int(tree["exponent"])
    if tree["op"] == "add":
        return sum(values)
    if tree["op"] == "mul":
        return int(sp.prod(values))
    if tree["op"] == "max":
        return max(values)
    raise ValueError("Unknown integer expression")


def order_loss(a):
    if a.is_diagonal():
        return max(
            [0, *[int(sp.ceiling(-mult.residue(a[i, i]))) for i in range(a.rows)]]
        )
    if mult.pole_order(a) <= 1:
        return int(
            sp.ceiling(
                max(sum(abs(mult.residue(v)) for v in a.row(i)) for i in range(a.rows))
            )
        )
    cert = mult.compute_certificate({"matrix": mult.matrix_json(a)})
    return exact_int(cert["local_data"]["R"])


def graph_cap(connection):
    """Degree bound for invariant rational graph coordinates on the twice-punctured sphere."""
    k = connection.rows
    if not any(z in v.free_symbols for v in connection):
        # Solutions of a constant system are exponential polynomials of degree < k.
        return 0 if connection.is_diagonalizable() else k * (k - 1)
    for v in connection:
        d = sp.Poly(sp.denom(sp.cancel(v)), z)
        if len(d.terms()) != 1:
            raise ValueError("Graph estimate requires a Laurent connection")
    y0 = -connection
    yi = mult.cancel_matrix(connection.subs(z, 1 / z) / z**2)
    return k * (order_loss(y0) + order_loss(yi))


def zero_cap(a, degree):
    if a.is_diagonal() and all(z not in v.free_symbols for v in a):
        # The common annihilator is a product of (D-lambda)^(degree+1).
        return (degree + 1) * len(set(a.diagonal())) - 1
    cert = mult.compute_certificate({"matrix": mult.matrix_json(a)})
    return a.rows * (degree + 1) + exact_int(cert["constant_expression"])


def lattice(columns):
    """Unimodular completion. First r columns span the saturated input subspace."""
    n = columns.rows
    if not columns.cols:
        return sp.eye(n), 0
    vectors = columns.columnspace()
    if not vectors:
        return sp.eye(n), 0
    r = len(vectors)
    work = sp.Matrix.hstack(*vectors)
    back = sp.eye(n)
    for k in range(r):
        col = work[k:, k]
        scale = sp.lcm([sp.denom(sp.cancel(v)) for v in col])
        p = [sp.cancel(v * scale) for v in col]
        pivot = next(i for i, v in enumerate(p) if v)
        if pivot:
            work.row_swap(k, k + pivot)
            back.col_swap(k, k + pivot)
            p[0], p[pivot] = p[pivot], p[0]
        for i in range(1, len(p)):
            if not p[i]:
                continue
            a, b = p[0], p[i]
            u, v, g = sp.gcdex(a, b, z)
            s, t = sp.cancel(a / g), sp.cancel(b / g)
            ra, rb = work[k, :], work[k + i, :]
            work[k, :], work[k + i, :] = (
                mult.cancel_matrix(u * ra + v * rb),
                mult.cancel_matrix(-t * ra + s * rb),
            )
            ca, cb = back[:, k], back[:, k + i]
            back[:, k], back[:, k + i] = (
                mult.cancel_matrix(s * ca + t * cb),
                mult.cancel_matrix(-v * ca + u * cb),
            )
            p[0], p[i] = g, 0
    return back, r


@dataclass
class System:
    a: sp.Matrix
    jet: Callable[[int], sp.Matrix]  # ordinary series coefficient, at self.center
    center: int = 0


def generated_system(a, initial, center=1):
    """Rational jets at an ordinary point using polynomial denominator clearing."""
    den, num, _ = mult.common_data(a)
    den = sp.Poly(den.as_expr().subs(z, z + center), z)
    m = num.applyfunc(lambda v: sp.Poly(v.subs(z, z + center), z).as_expr())
    top = max([0, *[int(sp.degree(v, z)) for v in m if v]])
    mats = [m.applyfunc(lambda v, i=i: v.coeff(z, i)) for i in range(top + 1)]
    if not den.nth(0):
        raise ValueError("Initial point is singular")
    values = [sp.Matrix(initial)]

    def jet(n):
        while len(values) <= n:
            i = len(values) - 1
            rhs = sum(
                (v * values[i - j] for j, v in enumerate(mats[: i + 1])),
                sp.zeros(a.rows, 1),
            )
            for j in range(1, min(i + 1, den.degree()) + 1):
                rhs -= den.nth(j) * (i - j + 1) * values[i - j + 1]
            values.append(rhs / ((i + 1) * den.nth(0)))
        return values[n]

    return System(a, jet, center)


def assignments(system):
    """Q[z] relations specialized with the saturated lattice, and its completion."""
    a, center = system.a, system.center
    # Euler systems have n*y_n = (z*A)*y_n. An analytic solution has
    # support only at the nonnegative integer eigenvalues of the residue.
    residue = mult.cancel_matrix(z * a)
    if center == 0 and all(not v.has(z) for v in residue):
        degrees = [
            int(v)
            for v in residue.charpoly().as_poly().ground_roots()
            if v.is_Integer and v >= 0
        ]
        actual = sum((system.jet(n) * z**n for n in degrees), sp.zeros(a.rows, 1))
        null = actual.T.nullspace()
        return lattice(sp.Matrix.hstack(*null) if null else sp.zeros(a.rows, 0))
    if a.is_diagonal() and all(not v.has(z) for v in a):
        # Group rational multiples of each distinct exponential. Their
        # independence over Q(z) follows by repeated application of D-lambda.
        eigenvalues = sorted(set(a.diagonal()))
        initial = system.jet(0)
        blocks = sp.Matrix(
            [
                [initial[j] if a[j, j] == v else 0 for j in range(a.rows)]
                for v in eigenvalues
            ]
        )
        null = blocks.nullspace()
        return lattice(sp.Matrix.hstack(*null) if null else sp.zeros(a.rows, 0))
    cap = graph_cap(a.T)
    bound = zero_cap(a.subs(z, z + center), cap)
    jets = [system.jet(i) for i in range(bound + 1)]
    k = a.rows
    mat = sp.Matrix(
        bound + 1,
        (cap + 1) * k,
        lambda i, j: jets[i - j // k][j % k] if i >= j // k else 0,
    )
    pols = [
        sp.Matrix(
            [
                sum(vec[i + k * l] * (z - center) ** l for l in range(cap + 1))
                for i in range(k)
            ]
        )
        for vec in mat.nullspace()
    ]
    return lattice(sp.Matrix.hstack(*pols) if pols else sp.zeros(k, 0))


def output_coordinates(system, rows):
    basis, r = assignments(system)
    # y -> basis^T*y, whose first r components vanish identically.
    return rows * basis.inv().T.subs(z, 1)[:, r:]


def monomials(k, degree):
    if k == 1:
        return [(degree,)]
    powers = []
    for indices in combinations_with_replacement(range(k - 1, -1, -1), degree):
        p = [0] * k
        for j in indices:
            p[j] += 1
        powers.append(tuple(p))
    return powers


def symmetric_matrix(a, powers):
    pos = {p: i for i, p in enumerate(powers)}
    entries = {}
    for i, p in enumerate(powers):
        for j, m in enumerate(p):
            if m:
                for h in range(a.rows):
                    if a[j, h]:
                        t = list(p)
                        t[j] -= 1
                        t[h] += 1
                        key = i, pos[tuple(t)]
                        entries[key] = entries.get(key, 0) + m * a[j, h]
    return sp.Matrix(sp.SparseMatrix(len(powers), len(powers), entries))


def product_jet(system, powers):
    zero = (0,) * system.a.rows
    parents = {}
    for p in powers:
        while p != zero and p not in parents:
            j = next(i for i, v in enumerate(p) if v)
            parent = p[:j] + (p[j] - 1,) + p[j + 1 :]
            parents[p] = (j, parent)
            p = parent
    ordered = sorted(parents, key=sum)
    series = {p: [] for p in [zero, *ordered]}
    inputs = []

    def jet(n):
        while len(inputs) <= n:
            m = len(inputs)
            inputs.append(system.jet(m))
            series[zero].append(sp.Integer(m == 0))
            for p in ordered:
                j, parent = parents[p]
                series[p].append(
                    sum(inputs[i][j] * series[parent][m - i] for i in range(m + 1))
                )
        return sp.Matrix([series[p][n] for p in powers])

    return jet


def scalar_system(functions):
    blocks = [sp.zeros(1)]
    getters = [lambda n: sp.Matrix([int(n == 0)])]
    offsets = []
    k = 1
    for f in functions:
        point = mult.rational(f.get("point", 1))
        presentation = euler_presentation(f)
        d = len(presentation)
        op = [mult.polynomial(p).as_expr() for p in f["operator"]]
        seq = coefficients(op, [mult.rational(v) for v in f["initial"]])
        terms = []

        def get(n, seq=seq, terms=terms, d=d, point=point):
            while len(terms) <= n:
                terms.append(next(seq))
            return sp.Matrix([terms[n] * point**n * n**j for j in range(d)])

        a = sp.zeros(d)
        for j in range(d - 1):
            a[j, j + 1] = 1 / z
        for j, v in enumerate(presentation):
            a[-1, j] = sp.cancel(v.subs(z, point * z) / z)
        blocks.append(a)
        offsets.append(k)
        getters.append(get)
        k += d
    sys = System(
        sp.diag(*blocks), lambda n: sp.Matrix.vstack(*(get(n) for get in getters))
    )
    rows = sp.eye(k)[[0, *offsets], :]
    return sys, rows
