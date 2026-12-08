#!/usr/bin/env python3
"""Exact finite tests for raw and normalized polyexponential families.

E_s(z) = sum_{n>=1} z^n/(n! n^s). For positive integer T, an alternating
Taylor tail after N>=T is bounded by its first term. All enclosures and
decisions below use exact rational or integer arithmetic. Decimal strings
are presentation approximations only.

The raw tuple is (1,E_3(-T),E_5(-T)). The normalized tuple is
(1,Z_3(-T),Z_5(-T)), where Z_r is the rational polynomial in the manuscript
that converges to zeta(r). Its value independence at all T is not assumed.

Finite-box coverage: normalize sign by h2>0, or h2=0<h1. For each pair,
certify the unique nearest integer to -(h1*a+h2*b), then clamp it to the
allowed interval [-H,H]. Every omitted non-nearest integer has error>1/2.
At height>=2 its error times height^(5/2)>1, while the pure integer vector
(1,0,0) gives1. Check all13 sign-normalized height-one vectors separately.
The raw absolute minimum is certified only after its upper bound is<1/2.
Exact interval separation also proves uniqueness up to sign.

These finite scans do not compute the general all-height constant c(T).
The tail comparisons transfer only the displayed finite-box statements.
Run without -O/-OO, since mathematical certificate checks use assertions.
"""

from __future__ import annotations

import argparse
import json
from decimal import Decimal, localcontext
from fractions import Fraction
from math import factorial, isqrt
from pathlib import Path
from time import perf_counter


Interval = tuple[Fraction, Fraction]


def fraction_data(value: Fraction) -> dict:
    return {"numerator": str(value.numerator), "denominator": str(value.denominator)}


def decimal_value(value: Fraction) -> str:
    with localcontext() as context:
        context.prec = 40
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def interval_data(interval: Interval) -> dict:
    return {"lower": fraction_data(interval[0]), "upper": fraction_data(interval[1]),
            "decimal_approximation": [decimal_value(x) for x in interval]}


def add(a: Interval, b: Interval) -> Interval:
    return a[0] + b[0], a[1] + b[1]


def multiply(a: Interval, b: Interval) -> Interval:
    products = [x*y for x in a for y in b]
    return min(products), max(products)


def coefficient(a: Interval, k: int) -> Interval:
    return (k*a[0], k*a[1]) if k >= 0 else (k*a[1], k*a[0])


def polynomial(values: dict[int, Interval], terms: list[tuple[int, tuple[int, ...]]]) -> Interval:
    result = Fraction(0), Fraction(0)
    for scalar, factors in terms:
        term = Fraction(1), Fraction(1)
        for j in factors:
            term = multiply(term, values[j])
        result = add(result, coefficient(term, scalar))
    return result


# In A_j=-E_j: Z_r=r[u^r]log(1+sum_{j>=1}A_j u^j).
Z3_TERMS = [(3, (3,)), (-3, (1, 2)), (1, (1, 1, 1))]
Z5_TERMS = [(5, (5,)), (-5, (1, 4)), (-5, (2, 3)),
            (5, (1, 1, 3)), (5, (1, 2, 2)),
            (-5, (1, 1, 1, 2)), (1, (1, 1, 1, 1, 1))]


def e_interval(T: int, s: int, digits: int) -> tuple[Interval, dict]:
    assert T >= 1 and s >= 1
    tolerance = Fraction(1, 10**(digits + 20))
    n = 1
    term = partial = Fraction(-T)
    while True:
        following = term * (-T) * n**s / (n+1)**(s+1)
        if n >= T and abs(following) <= tolerance:
            break
        partial += following
        term = following
        n += 1
    interval = min(partial, partial+following), max(partial, partial+following)
    assert interval[1] < 0
    return interval, {"s": s, "terms": n, "first_omitted_term_abs": fraction_data(abs(following))}


def fixed_interval(interval: Interval, scale: int) -> tuple[int, int]:
    low = interval[0].numerator * scale // interval[0].denominator
    high = -((-interval[1].numerator * scale) // interval[1].denominator)
    assert Fraction(low, scale) <= interval[0] <= interval[1] <= Fraction(high, scale)
    return low, high


def normalized_sign(h: tuple[int, int, int]) -> bool:
    h0, h1, h2 = h
    return h2 > 0 or (h2 == 0 and h1 > 0) or (h2 == h1 == 0 and h0 > 0)


def finite_scan(a: Interval, b: Interval, bound: int, digits: int) -> dict:
    scale = 10**digits
    alo, ahi = fixed_interval(a, scale)
    blo, bhi = fixed_interval(b, scale)
    candidates = {(h0, h1, h2) for h0 in range(-1, 2)
                  for h1 in range(-1, 2) for h2 in range(-1, 2)
                  if normalized_sign((h0, h1, h2))}
    assert len(candidates) == 13
    pairs = outside = 0
    for h2 in range(bound+1):
        h1_values = range(1, bound+1) if h2 == 0 else range(-bound, bound+1)
        for h1 in h1_values:
            pairs += 1
            low = h1*(alo if h1 >= 0 else ahi) + h2*blo
            high = h1*(ahi if h1 >= 0 else alo) + h2*bhi
            nearest = (scale-low-high) // (2*scale)
            if not (-scale < 2*(low+nearest*scale) <= 2*(high+nearest*scale) < scale):
                raise ArithmeticError("Nearest integer undecided: increase --digits")
            outside += int(abs(nearest) > bound)
            h0 = min(bound, max(-bound, nearest))
            candidates.add((h0, h1, h2))
    assert pairs == 2*bound**2+2*bound
    records = []
    for h0, h1, h2 in sorted(candidates):
        height = max(abs(h0), abs(h1), abs(h2))
        low = h0*scale + h1*(alo if h1 >= 0 else ahi) + h2*(blo if h2 >= 0 else bhi)
        high = h0*scale + h1*(ahi if h1 >= 0 else alo) + h2*(bhi if h2 >= 0 else blo)
        if low <= 0 <= high:
            raise ArithmeticError("Zero undecided: increase --digits")
        abslo, abshi = (low, high) if low > 0 else (-high, -low)
        records.append({"h": [h0, h1, h2], "height": height,
                        "lo": abslo, "hi": abshi,
                        "scaled_lo": abslo**2*height**5,
                        "scaled_hi": abshi**2*height**5})
    absolute = min(records, key=lambda x: x["hi"])
    scaled = min(records, key=lambda x: x["scaled_hi"])
    assert 2*absolute["hi"] < scale
    assert scaled["scaled_hi"] <= scale**2
    assert absolute["hi"] < min(r["lo"] for r in records if r["h"] != absolute["h"])
    assert scaled["scaled_hi"] < min(r["scaled_lo"] for r in records if r["h"] != scaled["h"])
    global_scaled_lower = isqrt(min(r["scaled_lo"] for r in records))
    assert global_scaled_lower > 0
    with localcontext() as context:
        context.prec = 40
        scaled_decimals = [str(Decimal(scaled[key]).sqrt()/Decimal(scale))
                           for key in ["scaled_lo", "scaled_hi"]]
    return {
        "height_bound": bound,
        "nonzero_triples_covered": (2*bound+1)**3-1,
        "sign_normalized_pairs": pairs,
        "nearest_integer_ambiguities": 0,
        "nearest_integers_outside_box": outside,
        "distinct_candidates_evaluated": len(records),
        "minimum_absolute": {"h": absolute["h"], "unique_up_to_sign": True,
                             "interval": interval_data((Fraction(absolute["lo"], scale),
                                                         Fraction(absolute["hi"], scale)))},
        "minimum_scaled": {"h": scaled["h"], "unique_up_to_sign": True,
                           "squared_interval": interval_data((Fraction(scaled["scaled_lo"], scale**2),
                                                                Fraction(scaled["scaled_hi"], scale**2))),
                           "decimal_approximation": scaled_decimals},
        "certified_finite_scaled_lower_bound": fraction_data(Fraction(global_scaled_lower, scale)),
        "fixed_point_denominator": str(scale),
    }


def rational_from_data(data: dict) -> Fraction:
    return Fraction(int(data["numerator"]), int(data["denominator"]))


def compare_tail(scan: dict, pair_tail: Fraction, bound: int) -> dict:
    minimum = rational_from_data(scan["minimum_absolute"]["interval"]["lower"])
    error = bound*pair_tail
    return {"pair_tail_upper_bound": fraction_data(pair_tail),
            "worst_box_error_upper_bound": fraction_data(error),
            "worst_box_error_decimal_approximation": decimal_value(error),
            "finite_box_transfer_certified": minimum > error,
            "transferred_absolute_lower_bound": fraction_data(minimum-error) if minimum > error else None,
            "scope": "Only the stated height box. No all-height c(T) was computed."}


def run(T_values: list[int], bound: int, digits: int) -> dict:
    assert bound >= 2 and digits >= 30 and all(T >= 1 for T in T_values)
    start = perf_counter()
    exp_one_lower = sum((Fraction(1, factorial(n)) for n in range(13)), Fraction(0))
    rows = []
    for T in sorted(set(T_values)):
        values, certificates = {}, []
        for s in range(1, 6):
            values[s], certificate = e_interval(T, s, digits)
            certificates.append(certificate)
        A = {j: coefficient(values[j], -1) for j in values}
        z3, z5 = polynomial(A, Z3_TERMS), polynomial(A, Z5_TERMS)
        raw = finite_scan(values[3], values[5], bound, digits)
        normalized = finite_scan(z3, z5, bound, digits)
        exponential_upper = exp_one_lower**(-T)
        raw_tail = exponential_upper*(Fraction(1, T**3)+Fraction(1, T**5))
        # log(T)<=ceil(log2 T) for positive integers T; this is an exact integer calculation.
        logarithm_majorant = (T-1).bit_length()+5
        normalized_tail = (36*logarithm_majorant**2+400*logarithm_majorant**4)*exponential_upper/T
        row = {"T": T,
               "certified_input": {"raw_growth_C": T, "raw_common_denominator_D": 1024,
                                   "raw_ambient_rank": 7, "selected_dimension": 3,
                                   "normalized_growth_C": max(31, 5*T),
                                   "normalized_common_denominator_D": 1024,
                                   "normalized_ambient_dimension_upper_bound": 462,
                                   "normalized_ambient_basis_may_have_relations": False,
                                   "normalized_explicit_packet_rank": 18},
               "taylor_certificates": certificates,
               "raw_values": {"E3": interval_data(values[3]), "E5": interval_data(values[5])},
               "normalized_values": {"Z3": interval_data(z3), "Z5": interval_data(z5)},
               "raw_scan": raw, "normalized_scan": normalized,
               "raw_gamma_polynomial_transfer": compare_tail(raw, raw_tail, bound),
               "normalized_zeta_transfer": compare_tail(normalized, normalized_tail, bound)}
        transfer = row["normalized_zeta_transfer"]
        transfer["gap_27_over_million_certified"] = bool(
            transfer["finite_box_transfer_certified"] and
            rational_from_data(transfer["transferred_absolute_lower_bound"]) > Fraction(27, 10**6)
        )
        if T in (32, 64) and bound == 100:
            assert transfer["gap_27_over_million_certified"]
        rows.append(row)
    return {"definition": "E_s(z)=sum_{n>=1} z^n/(n! n^s)",
            "scope": "Exact finite-box computations and certified tail comparisons only",
            "all_height_constants_computed": False,
            "normalized_value_independence_assumed": False,
            "decimal_output": "Presentation approximations; all decisions use exact integers or fractions",
            "height_bound": bound, "digits": digits,
            "exp_one_lower_bound": fraction_data(exp_one_lower),
            "parameters": rows, "elapsed_seconds": perf_counter()-start}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parameters", nargs="+", type=int, default=[1, 2, 4, 8, 16, 32, 64])
    parser.add_argument("--height", type=int, default=100)
    parser.add_argument("--digits", type=int, default=70)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = run(args.parameters, args.height, args.digits)
    if args.output:
        args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({"height_bound": result["height_bound"],
                      "elapsed_seconds": result["elapsed_seconds"],
                      "all_height_constants_computed": False,
                      "parameters": [{"T": row["T"],
                                      "raw_scaled_min": row["raw_scan"]["minimum_scaled"]["decimal_approximation"][0],
                                      "raw_scaled_h": row["raw_scan"]["minimum_scaled"]["h"],
                                      "normalized_scaled_min": row["normalized_scan"]["minimum_scaled"]["decimal_approximation"][0],
                                      "normalized_scaled_h": row["normalized_scan"]["minimum_scaled"]["h"],
                                      "gamma_box_transfer": row["raw_gamma_polynomial_transfer"]["finite_box_transfer_certified"],
                                      "zeta_box_transfer": row["normalized_zeta_transfer"]["finite_box_transfer_certified"]}
                                     for row in result["parameters"]]}, indent=2))


if __name__ == "__main__":
    main()
