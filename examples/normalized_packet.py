"""Exact checks for the rank-18 system in notes/normalized-polyexponentials.md.

Run as python -m examples.normalized_packet. No numerical evaluation is used.
The polynomial identities check the connection, not the transcendence theorem.
"""

import argparse
import json
from math import comb
from pathlib import Path

import sympy as sp

from multiplicity import constant, optimized

HERE = Path(__file__).resolve().parent
RECORD = HERE / "normalized_packet.json"


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def system():
    """Return the constant and residue matrices for the unscaled system."""
    pairs = [(k, m) for k in range(1, 6) for m in range(6 - k)]
    labels = ["1", "Z3", "Z5"] + [f"P{k}_{m}" for k, m in pairs]
    position = {pair: i for i, pair in enumerate(pairs, 3)}
    N = sp.zeros(len(labels))
    D = sp.zeros(len(labels))
    N[1, position[1, 2]] = -3
    N[2, position[1, 4]] = -5
    for (k, m), i in position.items():
        D[i, i] = k
        if m:
            N[i, position[k + 1, m - 1]] = k
            N[i, position[k, m - 1]] = -k
    return labels, N, D


def check_identities(labels, N, D):
    x, u, z = sp.symbols("X u z")
    y = sp.symbols("Y1:6")
    # Direct finite log and binomial expansions, independent of the matrix rules.
    series = sum(v * u**j for j, v in enumerate(y, 1))
    powers = [sp.Poly(1, u)]
    for _ in range(5):
        powers.append(
            sp.Poly((powers[-1].as_expr() * series).expand(), u).rem(sp.Poly(u**6, u, domain="EX"))
        )
    values = [sp.Integer(1)]
    for r in (3, 5):
        values.append(-sum(sp.Rational(r, j) * powers[j].nth(r) for j in range(1, r + 1)))
    for k in range(1, 6):
        for m in range(6 - k):
            values.append(x**k * sum(comb(k + j - 1, j) * powers[j].nth(m) for j in range(m + 1)))
    expected = (N + z * D) * sp.Matrix(values)
    polys = []
    for label, v, rhs in zip(labels, values, expected, strict=True):
        lhs = z * x * sp.diff(v, x) + sum(
            w * sp.diff(v, t) for w, t in zip((x - 1, *y[:-1]), y, strict=True)
        )
        require(sp.expand(lhs - rhs) == 0, label)
        p = sp.Poly(v, x, *y, domain=sp.ZZ)
        for exponents in p.monoms():
            require(sum(exponents) <= 5, "total degree")
            require(sum(j * e for j, e in enumerate(exponents)) <= 5, "denominator weight")
        polys.append(p)
    columns = sorted(set().union(*(p.monoms() for p in polys)))
    rows = sp.Matrix([[p.coeff_monomial(m) for m in columns] for p in polys])
    require(rows.rank() == len(labels) == 18, "polynomial coordinate rank")
    norms = [sum(abs(int(c)) for c in p.coeffs()) for p in polys]
    require(norms[1:3] == [7, 31] and max(norms[3:]) == 12, "coefficient sums")
    require(N**6 == sp.zeros(18) and N**5 != sp.zeros(18), "nilpotence index")
    at_zero = sp.Matrix([p.as_expr().subs({x: 1, **dict.fromkeys(y, 0)}) for p in polys])
    require(N * at_zero == sp.zeros(18, 1), "initial data")
    return norms, list(map(int, at_zero))


def compute():
    labels, N, D = system()
    norms, initial = check_identities(labels, N, D)
    checks = {}
    for T in (1, 64):
        matrix = N / constant.Z - T * D
        source = {"matrix": constant.matrix_json(matrix)}
        cert = optimized.compute_certificate(source)
        checked = optimized.verify_certificate(cert, source)
        require(checked["verified"] and checked["dimension"] == 18, "multiplicity")
        require(
            checked["baseline_constant_integer"] == "451" and checked["constant_integer"] == "154",
            "multiplicity values",
        )
        checks[str(T)] = checked
    return {
        "system": "z dY/dz = (N - T z D) Y for the packet at -Tz",
        "labels": labels,
        "initial": initial,
        "D_diagonal": list(map(int, D.diagonal())),
        "N_zero_based_row_column_value": [
            [i, j, int(v)] for (i, j), v in sorted(N.todok().items())
        ],
        "nilpotence_index": 6,
        "polynomial_coefficient_sums": norms,
        "multiplicity_checks": checks,
        "scope": "Containing systems only. These are not Diophantine lower bounds.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, help="write a new record instead of checking the saved one"
    )
    args = parser.parse_args()
    result = json.dumps(compute(), indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        require(result == RECORD.read_text(), "stored packet differs from recomputation")
        print("Rank-18 packet, arithmetic data and both multiplicity checks passed.")
