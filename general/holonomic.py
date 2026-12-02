"""Convert a certified rational scalar E-function to an Euler system on C*.

Operators are lists of polynomials in ascending derivative order. Polynomials
are lists of rational coefficients in ascending power order. Jets at zero use
divided powers, so that the nth supplied value is the nth derivative at zero.
"""

from __future__ import annotations

from itertools import count
from math import factorial

import sympy as sp

from multiplicity.constant import Z, cancel_matrix, polynomial, rational


def coefficients(operator, initial):
    """Yield ordinary Taylor coefficients. Check all input recurrence equations."""
    n = sp.Dummy("n", integer=True)
    terms = {}
    for j, p in enumerate(operator):
        for (i,), c in sp.Poly(p, Z).terms():
            if c:
                shift = i - j
                terms[shift] = terms.get(shift, 0) + c * sp.prod(
                    n - a for a in range(j)
                )
    if not terms:
        raise ValueError("The zero operator does not specify a function")
    lead = min(terms)
    polys = {s: sp.Poly(v, n, domain=sp.QQ) for s, v in terms.items()}
    roots = polys[lead].ground_roots()
    last = max((int(x) for x in roots if x.is_Integer and x >= 0), default=-1)
    if len(initial) <= last:
        raise ValueError(f"The equation needs jets through index {last}")
    values = []
    for k in count():
        # coefficient of z^(k+lead); a negative output power vanishes identically.
        known = sum(
            p.eval(k + lead - s) * values[k + lead - s]
            for s, p in polys.items()
            if s != lead and k + lead >= s
        )
        pivot = polys[lead].eval(k)
        if k < len(initial):
            value = initial[k] / factorial(k)
            if pivot * value + known:
                raise ValueError(f"Initial data violate the ODE at Taylor index {k}")
        elif pivot:
            value = -known / pivot
        else:
            raise ValueError(f"Missing free Taylor coefficient at index {k}")
        values.append(value)
        yield value


def companion(operator):
    d = len(operator) - 1
    if d < 1:
        raise ValueError("Scalar companion requires positive order")
    a = sp.zeros(d)
    for j in range(d - 1):
        a[j, j + 1] = 1
    for j in range(d):
        a[d - 1, j] = sp.cancel(-operator[j] / operator[d])
    return a


def theta_rows(a, order):
    row = sp.eye(a.rows)[0, :]
    result = [row]
    for _ in range(order):
        row = cancel_matrix(Z * (row.diff(Z) + row * a))
        result.append(row)
    return result


def order_cap(a, row, point=0):
    """Ordinary Taylor order of any nonzero analytic output row*Y, Y'=aY."""
    r = row
    stack = sp.zeros(0, a.rows)
    for j in range(a.rows + 1):
        rows = stack.col_join(r)
        rel = rows.T.nullspace()
        if rel:
            v = rel[0]
            den = sp.lcm([sp.denom(sp.cancel(u)) for u in v])
            op = [sp.Poly(sp.cancel(u * den).subs(Z, Z + point), Z) for u in v]
            shifts = [
                (min(e[0] for e, c in p.terms()) - i, i)
                for i, p in enumerate(op)
                if not p.is_zero
            ]
            low = min(k for k, _ in shifts)
            var = sp.Dummy("order")
            ind = sum(
                op[i].nth(i + low) * sp.prod(var - h for h in range(i))
                for k, i in shifts
                if k == low
            )
            positive = [
                int(t)
                for t in sp.Poly(ind, var).ground_roots()
                if t.is_Integer and t >= 0
            ]
            return max(positive, default=-1)
        stack = rows
        r = cancel_matrix(r.diff(Z) + r * a)
    raise ArithmeticError("Output failed to satisfy a scalar equation")


def family_order_cap(a, rows):
    # All constant linear combinations use one common scalar annihilator.
    return order_cap(sp.diag(*([a] * len(rows))), sp.Matrix.hstack(*rows))


def euler_presentation(raw):
    op = [polynomial(p).as_expr() for p in raw["operator"]]
    if not op or not op[-1]:
        raise ValueError("Supply the highest nonzero derivative coefficient last")
    initial = [rational(v) for v in raw["initial"]]
    series = coefficients(op, initial)
    # Check even the supplied jets which are past the last exceptional index.
    for _ in range(max(1, len(initial))):
        next(series)
    if len(op) == 1:
        return [sp.S.Zero]  # Only solution is zero; theta f = 0.
    a = companion(op)
    # Cheap direct test. theta^d f is a rational combination of lower Euler jets.
    rows = theta_rows(a, a.rows)
    relation = cancel_matrix(rows[-1] * sp.Matrix.vstack(*rows[:-1]).inv())
    if all(sp.denom(v).is_number for v in relation):
        return list(relation)
    # For strict E-functions André's E-operator theorem guarantees some monic
    # Euler presentation with polynomial coefficients. Test *the specified
    # solution*, so extraneous factors of a supplied equation do not obstruct it.
    for total in count(1):
        for d in range(1, total + 1):
            degree = total - d
            rows = theta_rows(a, d)
            pairs = [(i, j) for i in range(d) for j in range(degree + 1)]
            trial = [Z**j * rows[i] for i, j in pairs] + [rows[-1]]
            cap = family_order_cap(a, trial)
            co = coefficients(op, initial)
            terms = [next(co) for _ in range(cap + 1)]
            mat = sp.Matrix(
                cap + 1,
                len(pairs),
                lambda n, k, pairs=pairs, terms=terms: (
                    (n - pairs[k][1]) ** pairs[k][0] * terms[n - pairs[k][1]]
                    if n >= pairs[k][1]
                    else 0
                ),
            )
            rhs = sp.Matrix(cap + 1, 1, lambda n, _, d=d, terms=terms: n**d * terms[n])
            solution = sp.linsolve((mat, rhs))
            if solution is sp.EmptySet:
                continue
            vector = next(iter(solution))
            symbols = set().union(*(v.free_symbols for v in vector))
            spec = {s: 0 for s in symbols}
            return [
                sum(
                    vector[k].subs(spec) * Z**j
                    for k, (i, j) in enumerate(pairs)
                    if i == index
                )
                for index in range(d)
            ]
