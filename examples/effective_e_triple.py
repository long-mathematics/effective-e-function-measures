#!/usr/bin/env python3
"""Exact, reproducible effectiveness test for the tuple (1, e, e^2).

Requires Python 3.11+ and only its standard library.

Run:
    python effective_e_triple.py --height 1000 --output effective_e_triple_results.json

GLOBAL MATHEMATICAL CERTIFICATE
==============================
For m >= 1 and j = 0,1,2, put
    Omega(t) = t(t-1)(t-2), p_mj(t) = t^j Omega(t)^m / m!,
    Q_mj(a) = sum_r p_mj^(r)(a), a=0,1,2.
All Q_mj(a) are integers: derivatives below m vanish at every node;
the remaining Taylor coefficients are multiplied by r!/m!.

Repeated integration by parts gives
    exp(-a) Q_mj(a) = integral_a^infinity exp(-t) p_mj(t) dt.
Taking successive differences of the three node rows expresses their
determinant as an integral over (0,1)x(1,2)x(2,infinity) with a positive
Vandermonde factor and a weight of constant sign (-1)^m. Thus the matrix
is nonsingular for EVERY m, not just the values checked below.

Since |Omega(t)| <= 1/2 on [0,2], exp(2)<8, and t^j<=4 there,
    |exp(i)Q_mj(0)-Q_mj(i)| <= 64/(2^m m!), i=1,2.
Also |t^j Omega(t)^m| <= (t+2)^(3m+j) for t>=0, so
    |Q_mj(0)| <= 8(3m+2)!/m!.

For a nonzero integer triple h of height H, choose the least m with
2^m m! >= 256H. Some integer Q-row dot h is nonzero, which implies
    |h0+h1 e+h2 e^2| >= m!/[16(3m+2)!].
Here m>=4 and minimality gives H > 2^(m-1)(m-1)!/256.

For p=2+epsilon > 2 define
    c_m = m! [2^(m-1)(m-1)!]^p / [16*256^p*(3m+2)!].
Then |h0+h1 e+h2 e^2| H^p > c_m, and
    c_(m+1)/c_m = (2m)^p/[3(3m+4)(3m+5)].
This ratio is strictly increasing in m and tends to infinity: its
logarithmic derivative is greater than epsilon/m. Hence the global
minimum over m>=4 occurs at the first m where the ratio is >=1.
For rational epsilon=a/b this comparison is exact integer arithmetic.

For epsilon=1 the minimum is at m=6 and equals
    1/16019107872768 > 2^(-44).
For epsilon=1/2 and 1/4, this program certifies constants 2^(-59) and
2^(-431), respectively, without relying on numerical logarithms.

STRUCTURAL CHECK
================
In the degree-3 CFR orbit datum, the largest maximal-slope module has
two blocks with connection diag(-4,-3,-2,-5,-4,-3). Its (r,e)=(6,2).
This is derived below from the ambient exponential weights. In a fixed
weight, the rational map L is injective. For weights of the same residue
modulo 3 its image supports are disjoint; consequently r<=3e. Equality
forces the image into the intersection of the three residue-class
supports, which consists precisely of the two interior rows. Their
preimage is the displayed rank-6 module and itself has slope 3.
The target projection is [I_3 I_3]. The coefficient vector
    p(z)=(3+z,4z,z-3,0,0,0)
has Padé remainder (3+z)+4z exp(z)+(z-3)exp(2z) of exact order 5.
Its first three connection derivatives at z=1 have target determinant 8.
They span the first rank-3 block, so rho=3 in the rank-6 system, while
the target rank remains 3. This checks the proposed rank mechanism;
it is not an implementation of the entire general effectivity algorithm.

FINITE SCAN CERTIFICATE
=======================
An exact rational Taylor enclosure gives fixed-point bounds for e,e^2.
For each (h1,h2), only the integers immediately surrounding
-(h1 e+h2 e^2) can have absolute remainder <1. All others satisfy the
claimed inequalities trivially. Sign symmetry halves the pair search.
The scan covers ALL nonzero triples in the stated height cube, despite
testing only these nearest-integer candidates individually. Reported
minimum intervals use exact integer arithmetic; decimal rendering is
only for presentation. The global proof above is independent of this scan.

Reference for the theorem being tested:
https://hexagonmath.org/2612.00136v1
"""

import argparse
import json
from decimal import Decimal, localcontext
from fractions import Fraction
from math import factorial
from pathlib import Path
from time import perf_counter


EXACT_C = Fraction(1, 16019107872768)


def multiply(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def evaluate(p, x):
    out = 0
    for a in reversed(p):
        out = out * x + a
    return out


def determinant3(a):
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def hermite_matrix(m):
    omega_power = [1]
    for _ in range(m):
        omega_power = multiply(omega_power, [0, 2, -3, 1])
    rows = []
    for j in range(3):
        p = [0] * j + omega_power
        # q - q' = p, so q = sum of all derivatives of p.
        q = [0] * len(p)
        for k in range(len(p) - 1, -1, -1):
            q[k] = p[k] + ((k + 1) * q[k + 1] if k + 1 < len(p) else 0)
        row = []
        for a in range(3):
            numerator = evaluate(q, a)
            assert numerator % factorial(m) == 0
            row.append(numerator // factorial(m))
        rows.append(row)
    return rows


def constant_certificate(epsilon):
    a, b = epsilon.numerator, epsilon.denominator
    assert a > 0 and b > 0

    def ratio_at_least_one(m):
        return (2 * m) ** (2 * b + a) >= (3 * (3 * m + 4) * (3 * m + 5)) ** b

    low = high = 4
    while not ratio_at_least_one(high):
        high *= 2
    while low < high:
        mid = (low + high) // 2
        if ratio_at_least_one(mid):
            high = mid
        else:
            low = mid + 1
    m = low
    assert ratio_at_least_one(m)
    assert m == 4 or not ratio_at_least_one(m - 1)
    # c_m^b is exactly numerator/denominator.
    numerator = factorial(m) ** b * (2 ** (m - 1) * factorial(m - 1)) ** (2 * b + a)
    denominator = 16 ** b * 256 ** (2 * b + a) * factorial(3 * m + 2) ** b
    bits = max(0, (denominator.bit_length() - numerator.bit_length() + b - 1) // b)
    while (numerator << (bits * b)) < denominator:
        bits += 1
    while bits > 0 and (numerator << ((bits - 1) * b)) >= denominator:
        bits -= 1
    assert (numerator << (bits * b)) >= denominator
    with localcontext() as ctx:
        ctx.prec = 50
        log10_optimal = (Decimal(numerator).log10() - Decimal(denominator).log10()) / b
        dyadic = Decimal(2) ** (-bits)
    out = {
        "epsilon": str(epsilon), "exponent": str(2 + epsilon),
        "minimizing_m": m, "certified_constant": f"2^-{bits}",
        "certified_constant_decimal": str(dyadic),
        "log10_of_optimized_constant": str(log10_optimal),
        "dyadic_bound_verified_by_integer_comparison": True,
    }
    if epsilon == 1:
        exact = Fraction(numerator, denominator)
        assert exact == EXACT_C
        out["optimized_constant_exact"] = str(exact)
    return out


def structural_certificate():
    degree = 3
    ambient = ([{"name": f"A{j}", "weight": degree + j, "row": j, "target": 0}
                for j in range(degree + 1)]
               + [{"name": f"B{j}", "weight": degree - 1 + j, "row": j, "target": 1}
                  for j in range(degree)]
               + [{"name": f"C{j}", "weight": degree - 1 + j, "row": j + 1, "target": 2}
                  for j in range(degree)])
    supports = {}
    for column in ambient:
        support = supports.setdefault(column["weight"], set())
        # This proves L is injective on each full weight space.
        assert column["row"] not in support
        support.add(column["row"])
    residue_supports = [set() for _ in range(3)]
    for weight, support in supports.items():
        assert not (residue_supports[weight % 3] & support)
        residue_supports[weight % 3] |= support
    maximal_image_rows = set.intersection(*residue_supports)
    assert maximal_image_rows == {1, 2}
    basis = sorted((column for column in ambient if column["row"] in maximal_image_rows),
                   key=lambda column: (column["row"], column["target"]))
    assert len(basis) == 3 * len(maximal_image_rows)
    weights = [column["weight"] for column in basis]
    assert weights == [4, 3, 2, 5, 4, 3]
    p = [[3, 1], [0, 4], [-3, 1], [0], [0], [0]]
    rows = []
    for _ in range(3):
        rows.append([evaluate(component, 1) for component in p])
        p = [[(k + 1) * component[k + 1] - w * component[k]
              if k + 1 < len(component) else -w * component[k]
              for k in range(len(component))]
             for w, component in zip(weights, p)]
    projected = [[row[i] + row[i + 3] for i in range(3)] for row in rows]
    assert determinant3(projected) == 8
    normalized_coefficients = []
    for n in range(7):
        coefficient = (3 if n == 0 else 1 if n == 1 else 0) + 4 * n - 3 * 2 ** n
        if n:
            coefficient += n * 2 ** (n - 1)
        normalized_coefficients.append(coefficient)
    assert normalized_coefficients[:5] == [0] * 5
    assert normalized_coefficients[5] == 4
    return {
        "auxiliary_degree": 3, "canonical_rank": 6, "pairing_rank": 2,
        "slope": 3, "minimal_rank_maximizer_rank": 3,
        "canonical_basis": [column["name"] for column in basis],
        "weight_image_supports": {str(w): sorted(s) for w, s in sorted(supports.items())},
        "residue_class_image_supports": [sorted(s) for s in residue_supports],
        "maximal_slope_image_rows": sorted(maximal_image_rows),
        "connection_diagonal": [-w for w in weights],
        "derivative_rows_at_one": rows, "projected_rows": projected,
        "projected_determinant": determinant3(projected),
        "pade_remainder_order": 5, "first_nonzero_taylor_coefficient": "1/30",
        "zero_remainder_dimension_rho": 3,
        "scope": "Structural rank test; global numeric bound is independently proved by Hermite integrals.",
    }


def ceil_div(a, b):
    return -((-a) // b)


def exponential_enclosure(digits=80, terms=120):
    lower = sum((Fraction(1, factorial(k)) for k in range(terms + 1)), Fraction(0))
    # Remaining terms are bounded by a geometric series whose ratio is 1/(terms+2).
    tail = Fraction(terms + 2, (terms + 1) ** 2 * factorial(terms))
    upper = lower + tail
    scale = 10 ** digits
    e_lo = lower.numerator * scale // lower.denominator
    e_hi = ceil_div(upper.numerator * scale, upper.denominator)
    assert e_hi - e_lo <= 2
    e2_lo = e_lo * e_lo // scale
    e2_hi = ceil_div(e_hi * e_hi, scale)
    return scale, e_lo, e_hi, e2_lo, e2_hi


def decimal_interval(lo, hi, scale):
    # Scientific strings use directed rounding so the displayed interval is certified too.
    with localcontext() as ctx:
        ctx.prec = 28
        ctx.rounding = "ROUND_FLOOR"
        lower = str(Decimal(lo) / scale)
        ctx.rounding = "ROUND_CEILING"
        upper = str(Decimal(hi) / scale)
    return [lower, upper]


def finite_scan(max_height, prefixes):
    scale, e_lo, e_hi, e2_lo, e2_hi = exponential_enclosure()
    records = {}
    for bound in prefixes:
        records[bound] = {
            "raw": {"lo": scale, "hi": scale, "second_lo": scale,
                    "lo_h": [1, 0, 0], "hi_h": [1, 0, 0]},
            "scaled": {"lo": scale, "hi": scale, "second_lo": scale,
                       "lo_h": [1, 0, 0], "hi_h": [1, 0, 0]},
        }
    pair_count = candidate_count = 0
    for h2 in range(max_height + 1):
        h1_values = range(1, max_height + 1) if h2 == 0 else range(-max_height, max_height + 1)
        for h1 in h1_values:
            pair_count += 1
            alo = h1 * (e_lo if h1 >= 0 else e_hi) + h2 * e2_lo
            ahi = h1 * (e_hi if h1 >= 0 else e_lo) + h2 * e2_hi
            first = max(-max_height, (-ahi) // scale)
            last = min(max_height, ceil_div(-alo, scale))
            for h0 in range(first, last + 1):
                lo = h0 * scale + alo
                hi = h0 * scale + ahi
                if lo > 0:
                    abs_lo, abs_hi = lo, hi
                elif hi < 0:
                    abs_lo, abs_hi = -hi, -lo
                else:
                    raise AssertionError("Precision did not certify nonvanishing; increase digits/terms.")
                height = max(abs(h0), abs(h1), h2)
                candidate_count += 1
                cube = height ** 3
                assert abs_lo * cube * EXACT_C.denominator >= scale * EXACT_C.numerator
                h = [h0, h1, h2]
                for bound in prefixes:
                    if height > bound:
                        continue
                    for label, multiplier in [("raw", 1), ("scaled", cube)]:
                        rec = records[bound][label]
                        value_lo, value_hi = abs_lo * multiplier, abs_hi * multiplier
                        if value_lo < rec["lo"]:
                            rec["second_lo"] = min(rec["second_lo"], rec["lo"])
                            rec["lo"], rec["lo_h"] = value_lo, h
                        elif value_lo < rec["second_lo"]:
                            rec["second_lo"] = value_lo
                        if value_hi < rec["hi"]:
                            rec["hi"], rec["hi_h"] = value_hi, h
    summaries = []
    for bound in prefixes:
        item = {"height_bound": bound, "nonzero_integer_triples_covered": (2 * bound + 1) ** 3 - 1}
        for label, description in [("raw", "minimum_absolute_linear_form"),
                                   ("scaled", "minimum_H_cubed_times_absolute_linear_form")]:
            rec = records[bound][label]
            assert rec["lo_h"] == rec["hi_h"]
            assert rec["second_lo"] > rec["hi"]
            item[description] = {
                "minimizing_coefficients_up_to_sign": rec["hi_h"],
                "minimizer_certified_unique_up_to_sign": True,
                "certified_interval": decimal_interval(rec["lo"], rec["hi"], scale),
                "scaled_integer_interval": [str(rec["lo"]), str(rec["hi"])],
            }
        summaries.append(item)
    return {
        "method": "Exact rational Taylor enclosure and nearest-integer candidate enumeration",
        "fixed_point_denominator": str(scale),
        "e_scaled_interval": [str(e_lo), str(e_hi)],
        "e_squared_scaled_interval": [str(e2_lo), str(e2_hi)],
        "pairs_examined_after_sign_symmetry": pair_count,
        "candidate_triples_examined_individually": candidate_count,
        "all_other_triples": "Their absolute remainder is at least 1, or they are pure nonzero integers.",
        "analytic_constant_inequality_verified": True,
        "summaries": summaries,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, default=1000)
    parser.add_argument("--output", default="effective_e_triple_results.json")
    args = parser.parse_args()
    if args.height < 2:
        parser.error("height must be at least 2")
    start = perf_counter()
    matrices = []
    for m in [1, 2, 4, 6, 7, 12]:
        matrix = hermite_matrix(m)
        det = determinant3(matrix)
        assert det != 0
        # An additional finite exact check; the all-m proof uses the integral argument.
        assert det == 2 * (-4) ** m
        assert all(abs(row[0]) * factorial(m) <= 8 * factorial(3 * m + 2) for row in matrix)
        matrices.append({"m": m, "matrix": matrix, "determinant": det})
    prefixes = sorted(set(x for x in [10, 100, 1000, args.height] if x <= args.height))
    result = {
        "claim": "For every nonzero integer triple, |h0+h1 e+h2 e^2| >= H^-3/16019107872768.",
        "global_proof": "See the source-file docstring. The finite scan is an independent check, not the all-height proof.",
        "constants": [constant_certificate(eps) for eps in [Fraction(1), Fraction(1, 2), Fraction(1, 4)]],
        "hermite_matrices": matrices,
        "canonical_subsystem_test": structural_certificate(),
        "finite_scan": finite_scan(args.height, prefixes),
    }
    result["elapsed_seconds"] = round(perf_counter() - start, 3)
    destination = Path(args.output)
    destination.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"output": str(destination.resolve()), "constants": result["constants"],
                      "structural_test": result["canonical_subsystem_test"],
                      "finite_scan_summaries": result["finite_scan"]["summaries"],
                      "pairs": result["finite_scan"]["pairs_examined_after_sign_symmetry"],
                      "candidates": result["finite_scan"]["candidate_triples_examined_individually"],
                      "elapsed_seconds": result["elapsed_seconds"]}, indent=2))


if __name__ == "__main__":
    main()
