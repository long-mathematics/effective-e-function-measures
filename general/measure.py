"""Compute an all-height E-value bound from certified ODE and arithmetic data."""

from __future__ import annotations

import argparse
import json
from math import comb, prod
from pathlib import Path

import sympy as sp

from multiplicity.constant import Z
from multiplicity.constant import rational as sym_rational
from quantitative.threshold import integer, rational

from .field import (
    characteristic_polynomial,
    field_coordinates,
    rational_field_system,
    rational_height,
)
from .holonomic import euler_presentation

MIN_SEED = 2**16
EPOCHS = 256


def polynomial_size(p):
    p = sp.Poly(p, Z, domain=sp.QQ)
    return max([1, len(p.all_coeffs()), *(rational_height(v) for v in p.all_coeffs())])


def circuit(seed):
    return {
        "numerator": 1,
        "denominator_base": 2,
        "exponent": {
            "operation": "iterate",
            "count": EPOCHS,
            "start": seed,
            "map": "x -> iterate(y -> tower(2,y), x^100, x)",
            "tower_convention": "tower(2,1)=2; tower(2,n+1)=2^tower(2,n)",
        },
    }


def scalar_size(raw):
    C, D = integer(raw["C"], 1), integer(raw["D"], 1)
    point = sym_rational(raw.get("point", 1))
    if point == 0:
        # At zero the value is exactly the initial coefficient, including for a
        # singular presentation. Still validate the equation and supplied jets.
        euler_presentation(raw)
        if raw["initial"]:
            size = rational_height(sym_rational(raw["initial"][0]))
        else:
            from multiplicity.constant import polynomial

            from .holonomic import coefficients

            size = rational_height(
                next(
                    coefficients([polynomial(p).as_expr() for p in raw["operator"]], [])
                )
            )
        return 1, size, size, size
    euler = euler_presentation(raw)
    size = max([len(euler), *(polynomial_size(p.subs(Z, point * Z)) for p in euler)])
    growth = C * max(1, int(sp.ceiling(abs(point)))) * 2 ** (len(euler) - 1)
    return len(euler), size, growth, D * int(point.q)


def compute(data):
    kind = data["kind"]
    eps = rational(data["epsilon"])
    if eps <= 0:
        raise ValueError("epsilon must be positive")
    size = max(MIN_SEED, eps.numerator, eps.denominator)
    metadata = {}
    if kind == "algebraic_argument":
        raw = data["function"]
        fast = rational_field_system(raw)
        if fast is None:
            blocks, C, D, poly, g = field_coordinates(raw)
            k = sum(map(len, blocks))
            degree_max = max(map(len, blocks))
            C *= 2 ** (degree_max - 1)
            systems_size = max(polynomial_size(p) for block in blocks for p in block)
        else:
            matrix, C, D, poly, g = fast
            k = matrix.rows
            systems_size = max(
                [1, *(polynomial_size(p) for p in matrix.todok().values())]
            )
        d = poly.degree()
        chi = characteristic_polynomial(g)
        symbols = sp.symbols(f"a0:{d}")
        coeff_size = max(
            rational_height(c) for p in chi for c in sp.Poly(p, *symbols).coeffs()
        )
        size = max(size, k, systems_size, C, D, coeff_size, d, comb(k + d, d))
        metadata.update(
            field_degree=d,
            rational_system_rank_before_relations=k,
            symmetric_power_dimension_bound=comb(k + d, d),
            coefficient_growth_bound=C,
            simultaneous_denominator_bound=D,
            characteristic_coefficients=[str(v) for v in chi],
        )
        coarse_exponent = d * (d + 1) + eps
        rank_exponent = "field_degree * coefficient_rank + epsilon"
        scope = (
            "every p/q, q >= 1, for a real irrational value at the selected embedding"
        )
    elif kind in {"linear", "polynomial", "roots"}:
        raw_functions = data["functions"]
        if not isinstance(raw_functions, list) or not raw_functions:
            raise ValueError("Supply a nonempty list of certified functions")
        dims, sizes, growth, den = zip(*(scalar_size(f) for f in raw_functions))
        k = 1 + sum(dims)
        size = max(size, k, max(sizes), max(growth), prod(den))
        m = len(dims)
        if kind == "linear":
            coarse_exponent = m + eps
            rank_exponent = "rank(1, selected values) - 1 + epsilon"
            scope = (
                "each nonzero value of an integer linear form, H = max abs coefficient"
            )
        elif kind == "polynomial":
            degree = integer(data["degree"])
            size = max(size, degree)
            coarse_exponent = comb(m + degree, degree) - 1 + eps
            rank_exponent = "rank(monomials of total degree <= degree) - 1 + epsilon"
            scope = (
                "each nonzero integer polynomial value of the indicated degree bound"
            )
        else:
            coarse_exponent = m * (m + 1) + eps
            rank_exponent = "degree * coefficient_rank + epsilon"
            scope = "every p/q, q >= 1, for every real irrational root of the monic polynomial"
        metadata.update(rational_system_rank_before_relations=k)
    else:
        raise ValueError(f"Unknown measure kind {kind!r}")
    return {
        "method": "a-priori-majorant-v1",
        "kind": kind,
        "epsilon": str(eps),
        "scope": scope,
        "rank_sensitive_exponent": rank_exponent,
        "unconditional_rank_upper_exponent": str(coarse_exponent),
        "seed": size,
        "constant": circuit(size),
        "input_summary": metadata,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument(
        "--verify", type=Path, help="recompute and compare a saved result"
    )
    parser.add_argument(
        "--canonical",
        action="store_true",
        help="construct the module and compute its packet explicitly",
    )
    args = parser.parse_args()
    from .transfer import canonical_result

    method = canonical_result if args.canonical else compute
    result = method(json.loads(args.input.read_text()))
    if args.verify:
        if json.loads(args.verify.read_text()) != result:
            raise SystemExit("result does not match the certified input")
        print("Saved result matches the recomputed result.")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
