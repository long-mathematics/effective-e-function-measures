"""CFR orbit quotients, invariant graph charts, and the rational slope maximizer."""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations

import sympy as sp

from multiplicity.constant import Z as z
from multiplicity.constant import cancel_matrix

from .systems import (
    System,
    assignments,
    generated_system,
    graph_cap,
    lattice,
    monomials,
    output_coordinates,
    product_jet,
    symmetric_matrix,
)


def orbit(a, selected, degree):
    dim = a.rows
    n = selected.rows
    powers = monomials(n * dim, degree)
    matrix = symmetric_matrix(sp.diag(*([-a.T] * n)), powers)
    initial = sp.Matrix([sp.prod(v**e for v, e in zip(selected, p)) for p in powers])
    sys = generated_system(matrix, initial)
    basis, killed = assignments(sys)
    transform = cancel_matrix(basis.inv())
    lift = basis[:, killed:]
    proj = transform[killed:, :]
    # The differential module acts on columns of polynomial coefficients.
    conn = cancel_matrix(proj * (lift.diff(z) + matrix.T * lift))
    return powers, conn, lift, proj, (initial.T * lift.subs(z, 1))


def quotient_datum(sys, selected, delta):
    a = sys.a
    n, k = selected.shape
    prev = orbit(a, selected, 1)
    degree = 2
    while True:
        cur = orbit(a, selected, degree)
        if prev[1].rows >= (1 - delta / n) * cur[1].rows:
            break
        prev = cur
        degree += 1
    powers, conn, _lift, proj, high_initial = cur
    lowpowers, low_conn, low_lift, _, low_initial = prev
    total = sp.diag(conn, *([low_conn] * n))
    beta = sp.diag(high_initial, *([low_initial] * n))
    coords = sp.symbols(f"f0:{k}")
    index = {p: i for i, p in enumerate(powers)}
    blocks = [sp.eye(conn.rows)]
    for i in range(n):
        mapping = sp.zeros(len(powers), len(lowpowers))
        for j, p in enumerate(lowpowers):
            for h in range(k):
                q = list(p)
                q[i * k + h] += 1
                mapping[index[tuple(q)], j] = coords[h]
        blocks.append(cancel_matrix(proj * mapping * low_lift))
    return degree, total, beta, sp.Matrix.hstack(*blocks), coords


def value_reducer(sys, coords, degree):
    """Specialized rational basis for polynomials in the coordinates at 1."""
    powers = [p for j in range(degree + 1) for p in monomials(len(coords), j)]
    higher = System(symmetric_matrix(sys.a, powers), product_jet(sys, powers))
    reduction = output_coordinates(higher, sp.eye(len(powers)))
    index = {p: i for i, p in enumerate(powers)}

    def reduce(expr):
        row = sp.zeros(1, reduction.cols)
        for p, coeff in sp.Poly(expr, *coords).terms():
            row += coeff * reduction[index[p], :]
        return [sp.expand(v) for v in row if v != 0]

    return reduce


def minors(matrix, k):
    if k == 0:
        yield sp.S.One
        return
    for rows in combinations(range(matrix.rows), k):
        for cols in combinations(range(matrix.cols), k):
            yield matrix.extract(rows, cols).det()


def chart(connection, r, pivots, bound):
    """The graph uses a denominator with D(1)=1 in powers of z-1."""
    params = []

    def unknown():
        s = sp.Dummy("c")
        params.append(s)
        return s

    den = sp.S.One + sum(unknown() * (z - 1) ** i for i in range(1, bound + 1))
    c = sp.zeros(connection.rows, r)
    for j, i in enumerate(pivots):
        c[i, j] = den
    other = [i for i in range(c.rows) if i not in pivots]
    for i in other:
        for j in range(r):
            c[i, j] = sum(unknown() * (z - 1) ** k for k in range(bound + 1))
    deriv = cancel_matrix(den * c.diff(z) - den.diff(z) * c + den * connection * c)
    eq = den * deriv - c * deriv.extract(pivots, range(r))
    constraints = []
    for i in other:
        for j in range(r):
            num = sp.fraction(sp.cancel(eq[i, j]))[0]
            constraints.extend(sp.Poly(num, z).all_coeffs())
    return params, c, den, constraints


def groebner(eq, params):
    eq = [sp.expand(v) for v in eq if v != 0]
    if any(v.is_number and v != 0 for v in eq):
        return None
    if not params:
        return [] if not eq else None
    gb = sp.groebner(eq, *params, domain=sp.QQ)
    return None if any(p.is_one for p in gb.polys) else list(gb)


def maximize(sys, conn, psi, coords):
    at = psi.subs(z, 1)
    size = conn.rows
    bound = graph_cap(conn)
    reduce = value_reducer(sys, coords, min(psi.rows, size))
    ranks = sorted(
        ((r, e) for r in range(1, size + 1) for e in range(1, min(psi.rows, r) + 1)),
        key=lambda v: (Fraction(v[0], v[1]), v[0]),
        reverse=True,
    )
    for r, e in ranks:
        for I in combinations(range(size), r):
            if r == size:
                if any(reduce(v) for v in minors(at, e + 1)) or not any(
                    reduce(v) for v in minors(at, e)
                ):
                    continue
                return sp.eye(size), e
            params, c, den, eq = chart(conn, r, I, bound)
            projected = at * c.subs(z, 1)
            vanish = [f for v in minors(projected, e + 1) for f in reduce(v)]
            survive = [f for v in minors(projected, e) for f in reduce(v)]
            for f in survive:
                u = sp.Dummy("inv")
                equations = eq + vanish + [u * f - 1]
                if groebner(equations, [u, *params]) is None:
                    continue
                # The space is unique at this winning pair. The denominator can
                # still contain a redundant common factor. Force least degree.
                for b in range(bound + 1):
                    constraints = [
                        sp.expand(den).coeff(z, j) for j in range(b + 1, bound + 1)
                    ]
                    system = equations + constraints
                    if groebner(system, [u, *params]) is None:
                        continue
                    # Each graph parameter is now a unique rational. Project its
                    # ideal to one variable and take the unique rational root.
                    values = {}
                    for var in params:
                        axes = [u, *[p for p in params if p != var], var]
                        gb = groebner(system, axes)
                        univ = next(
                            v for v in gb if v.has(var) and v.free_symbols <= {var}
                        )
                        roots = sp.Poly(univ, var).ground_roots()
                        common = [
                            x
                            for x in roots
                            if all(
                                sp.expand(v.subs(var, x)) == 0
                                for v in gb
                                if v.free_symbols <= {var}
                            )
                        ]
                        if len(common) != 1:
                            raise ArithmeticError(
                                "Failed unique rational graph recovery"
                            )
                        values[var] = common[0]
                    basis, nr = lattice(c.subs(values))
                    if nr != r:
                        raise ArithmeticError("Recovered graph lost rank")
                    return basis[:, :r], e
    raise ArithmeticError(
        "No admissible module; independence or input hypotheses failed"
    )
