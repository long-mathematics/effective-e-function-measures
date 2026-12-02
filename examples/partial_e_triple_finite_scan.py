#!/usr/bin/env python3
"""Exact finite-height certificate for (1, e+e^2, e^3).

All decisions use exact integers or fractions. Decimal output is for
presentation only. The scan proves finite-box statements, never an
all-height lower bound. Separate sections check one finite symbolic Pade
example and record the arithmetic of analytic estimates supplied in chat.

Coverage argument:
* Replace h by -h so h2>0, or h2=0<h1, or h2=h1=0<h0.
* For each nonzero (h1,h2), certify the unique closest integer h0 to
  -(h1*(e+e^2)+h2*e^3), using rational enclosures of e.
* Every other h0 gives |L|>1/2. If H>=2 its scaled value
  |L| H^(5/2)>2*sqrt(2)>1, and cannot beat the recorded value <1.
* All height-one triples are checked separately. When h1=h2=0,
  the smallest absolute and scaled values are attained at h0=1.
* An out-of-box closest integer cannot create a missed smaller value:
  every allowed h0 is then a non-closest integer, handled above.

The rational lower endpoint for e is sum_{k=0}^N 1/k!, and the upper
endpoint adds 1/(N*N!). This bounds the positive tail geometrically.
To compare scaled values without square roots, compare |L|^2 H^5.
"""

from __future__ import annotations

import argparse
import json
from decimal import Decimal, localcontext
from fractions import Fraction
from heapq import heappush, heappushpop
from math import factorial
from pathlib import Path
from time import perf_counter


def analytic_certificate_metadata() -> dict:
    """Check arithmetic, without asserting a scan proves analytic inputs."""
    growth = Fraction(201, 200)
    error_decay = Fraction(91, 50)
    gap = error_decay - growth
    beta = 2 * growth**2 / gap
    target = Fraction(5, 2)
    assert gap == Fraction(163, 200)
    assert beta == Fraction(40401, 16300)
    assert beta < target
    return {
        "scope": (
            "Arithmetic checks conditional on analytic estimates established "
            "separately in chat. The finite-height scan does not establish "
            "these analytic estimates or the all-height conclusion."
        ),
        "analytic_input_status": "Analytic assumptions verified in chat, not inferred from scan",
        "analytic_inputs": {
            "M0": "2^(10000000)",
            "validity_range": "M >= M0",
            "auxiliary_scale": "M^M",
            "coefficient_bound_A": "(M^M)^(201/200)",
            "error_bound_E": "(M^M)^(-91/50)",
            "claimed_effective_constant_c": "2^(-2^(10000025))",
            "claimed_all_height_conclusion": (
                "|h0+h1(e+e^2)+h2e^3| >= c*H^(-5/2) "
                "for every nonzero integer triple, H=max(|h0|,|h1|,|h2|)"
            ),
        },
        "exact_arithmetic_verified_by_this_script": {
            "growth": str(growth),
            "error_decay": str(error_decay),
            "gap_error_decay_minus_growth": str(gap),
            "beta_formula": "2*growth^2/gap",
            "beta": str(beta),
            "target_exponent": str(target),
            "positive_margin_target_minus_beta": str(target - beta),
            "beta_less_than_target": True,
        },
        "all_height_proof_verified_by_finite_scan": False,
    }


def tiny_pade_certificate() -> dict:
    """Verify derivatives and jet rows using only integer arithmetic."""
    # Each polynomial is represented by (constant coefficient, z coefficient).
    aa = [(32, 12), (11, 3), (5, 3)]
    bb = [(0, 0), (-27, 27), (27, 27), (0, 0)]
    cc = [(-5, 3), (-11, 3), (-32, 12)]

    def derivative_at_zero(poly: tuple[int, int], exponent: int, order: int) -> int:
        constant, linear = poly
        value = constant * exponent**order
        if order:
            value += order * linear * exponent**(order - 1)
        return value

    derivatives = []
    for j in range(1, 4):
        derivatives.append([
            derivative_at_zero(aa[j - 1], 0, order)
            + derivative_at_zero(bb[j], 1, order)
            + derivative_at_zero(bb[j - 1], 2, order)
            + derivative_at_zero(cc[j - 1], 3, order)
            for order in range(9)
        ])
    assert all(all(value == 0 for value in row[:5]) for row in derivatives)
    orders = [next(i for i, value in enumerate(row) if value) for row in derivatives]
    assert orders == [5, 7, 5]

    def delta(poly: tuple[int, int], weight: int) -> tuple[int, int]:
        constant, linear = poly
        return linear - weight * constant, -weight * linear

    jets = []
    active_a, active_b, active_c = aa[:], bb[1:3], cc[:]
    for _ in range(3):
        jets.append([
            sum(sum(poly) for poly in active_a),
            sum(sum(poly) for poly in active_b),
            sum(sum(poly) for poly in active_c),
        ])
        active_a = [delta(poly, j) for j, poly in enumerate(active_a, 1)]
        active_b = [delta(poly, j - 1) for j, poly in enumerate(active_b, 1)]
        active_c = [delta(poly, j - 3) for j, poly in enumerate(active_c, 1)]
    assert jets == [[66, 54, -30], [-78, 0, 6], [118, 0, 2]]
    determinant = (
        jets[0][0] * (jets[1][1] * jets[2][2] - jets[1][2] * jets[2][1])
        - jets[0][1] * (jets[1][0] * jets[2][2] - jets[1][2] * jets[2][0])
        + jets[0][2] * (jets[1][0] * jets[2][1] - jets[1][1] * jets[2][0])
    )
    assert determinant == 46656
    return {
        "scope": "One finite exact symbolic example; not a proof of estimates for every M",
        "A": ["12z+32", "3z+11", "3z+5"],
        "B": ["27z-27", "27z+27"],
        "C": ["3z-5", "3z-11", "12z-32"],
        "boundaries": "B0=B3=0",
        "remainders": "R_j=A_j+exp(z)*B_j+exp(2z)*B_(j-1)+exp(3z)*C_j, j=1,2,3",
        "derivatives_at_zero_orders_0_through_8": derivatives,
        "all_remainders_vanish_to_order_at_least_5": True,
        "exact_vanishing_orders": orders,
        "first_nonzero_taylor_coefficients": [
            str(Fraction(row[order], factorial(order)))
            for row, order in zip(derivatives, orders)
        ],
        "jet_operators": {
            "A_j": "d/dz-j",
            "B_j": "d/dz-(j-1)",
            "C_j": "d/dz-(j-3)",
        },
        "jet_coefficient_rows_at_1": jets,
        "jet_determinant": determinant,
        "jet_matrix_nonsingular": True,
    }


def scan(prefixes: list[int], taylor_order: int) -> dict:
    start = perf_counter()
    prefixes = sorted(set(prefixes))
    assert prefixes and min(prefixes) >= 2
    bound = max(prefixes)
    assert taylor_order >= 1

    fact = factorial(taylor_order)
    series_num = sum(fact // factorial(k) for k in range(taylor_order + 1))
    eden = taylor_order * fact
    elo = taylor_order * series_num
    ehi = elo + 1
    denominator = eden**3
    a_lo = (elo * eden + elo * elo) * eden
    a_hi = (ehi * eden + ehi * ehi) * eden
    b_lo, b_hi = elo**3, ehi**3
    a_mid2, b_mid2 = a_lo + a_hi, b_lo + b_hi

    states = {
        prefix: {
            "candidates": 0,
            "closest_candidates": 0,
            "best_scaled": None,
            "best_absolute": None,
            "small_scaled": [],
            "small_absolute": [],
            "minimum_scaled_lower_squared_numerator": None,
        }
        for prefix in prefixes
    }

    def keep_small(heap: list, key: int, record: dict) -> None:
        item = (-key, tuple(record["h"]), record)
        if len(heap) < 8:
            heappush(heap, item)
        elif key < -heap[0][0]:
            heappushpop(heap, item)

    def take(h0: int, h1: int, h2: int, *, closest: bool) -> None:
        height = max(abs(h0), abs(h1), abs(h2))
        if not height or height > bound:
            return
        left = (
            h0 * denominator
            + h1 * (a_lo if h1 >= 0 else a_hi)
            + h2 * (b_lo if h2 >= 0 else b_hi)
        )
        right = (
            h0 * denominator
            + h1 * (a_hi if h1 >= 0 else a_lo)
            + h2 * (b_hi if h2 >= 0 else b_lo)
        )
        if left <= 0 <= right:
            raise ArithmeticError("Increase Taylor order: zero not separated")
        low, high = min(abs(left), abs(right)), max(abs(left), abs(right))
        scaled_low, scaled_high = low * low * height**5, high * high * height**5
        record = {
            "h": [h0, h1, h2],
            "height": height,
            "signed_interval_numerators": [left, right],
            "absolute_interval_numerators": [low, high],
            "scaled_squared_interval_numerators": [scaled_low, scaled_high],
        }
        for prefix in prefixes:
            if height > prefix:
                continue
            state = states[prefix]
            state["candidates"] += 1
            state["closest_candidates"] += int(closest)
            previous = state["minimum_scaled_lower_squared_numerator"]
            state["minimum_scaled_lower_squared_numerator"] = (
                scaled_low if previous is None else min(previous, scaled_low)
            )
            current = state["best_scaled"]
            if current is None or scaled_high < current["scaled_squared_interval_numerators"][1]:
                state["best_scaled"] = record
            current = state["best_absolute"]
            if current is None or high < current["absolute_interval_numerators"][1]:
                state["best_absolute"] = record
            keep_small(state["small_scaled"], scaled_low, record)
            keep_small(state["small_absolute"], low, record)

    for h0 in range(-1, 2):
        for h1 in range(-1, 2):
            for h2 in range(-1, 2):
                if h2 > 0 or (h2 == 0 and h1 > 0) or (h2 == h1 == 0 and h0 > 0):
                    take(h0, h1, h2, closest=False)

    pairs_checked = 0
    least_nearest_margin = None
    for h2 in range(bound + 1):
        for h1 in range(1 if h2 == 0 else -bound, bound + 1):
            pairs_checked += 1
            midpoint_numerator = h1 * a_mid2 + h2 * b_mid2
            nearest = (midpoint_numerator + denominator) // (2 * denominator)
            t_lo = h1 * (a_lo if h1 >= 0 else a_hi) + h2 * b_lo
            t_hi = h1 * (a_hi if h1 >= 0 else a_lo) + h2 * b_hi
            margin = min(
                2 * t_lo - (2 * nearest - 1) * denominator,
                (2 * nearest + 1) * denominator - 2 * t_hi,
            )
            if margin <= 0:
                raise ArithmeticError("Increase Taylor order: nearest integer not certified")
            least_nearest_margin = margin if least_nearest_margin is None else min(least_nearest_margin, margin)
            take(-nearest, h1, h2, closest=True)

    def present(record: dict) -> dict:
        result = dict(record)
        with localcontext() as context:
            context.prec = 65
            dd = Decimal(denominator)
            result["signed_interval_decimal"] = [
                str(Decimal(n) / dd) for n in record["signed_interval_numerators"]
            ]
            result["absolute_interval_decimal"] = [
                str(Decimal(n) / dd) for n in record["absolute_interval_numerators"]
            ]
            result["scaled_interval_decimal"] = [
                str(Decimal(n).sqrt() / dd)
                for n in record["scaled_squared_interval_numerators"]
            ]
        return result

    summaries = []
    for prefix in prefixes:
        state = states[prefix]
        scaled = state["best_scaled"]
        absolute = state["best_absolute"]
        other_scaled = [item[2] for item in state["small_scaled"] if item[2]["h"] != scaled["h"]]
        other_absolute = [item[2] for item in state["small_absolute"] if item[2]["h"] != absolute["h"]]
        scaled_unique = scaled["scaled_squared_interval_numerators"][1] < min(
            r["scaled_squared_interval_numerators"][0] for r in other_scaled
        )
        absolute_unique = absolute["absolute_interval_numerators"][1] < min(
            r["absolute_interval_numerators"][0] for r in other_absolute
        )
        less_than_one = scaled["scaled_squared_interval_numerators"][1] < denominator**2
        absolute_less_than_half = 2 * absolute["absolute_interval_numerators"][1] < denominator
        rational_gap = (
            10000 * state["minimum_scaled_lower_squared_numerator"]
            > 73**2 * denominator**2
        )
        assert scaled_unique and absolute_unique and less_than_one and absolute_less_than_half and rational_gap
        summaries.append({
            "height_bound": prefix,
            "nonzero_integer_triples_in_box": (2 * prefix + 1)**3 - 1,
            "sign_normalized_triples_in_box": ((2 * prefix + 1)**3 - 1) // 2,
            "sign_normalized_nonzero_h1_h2_pairs": 2 * prefix**2 + 2 * prefix,
            "height_one_candidates_checked": 13,
            "closest_candidates_inside_box": state["closest_candidates"],
            "total_candidates_checked": state["candidates"],
            "unique_scaled_minimum_up_to_sign_certified": scaled_unique,
            "unique_absolute_minimum_up_to_sign_certified": absolute_unique,
            "scaled_minimum_below_one_certified": less_than_one,
            "absolute_minimum_below_half_certified": absolute_less_than_half,
            "uniform_finite_box_gap_73_over_100_certified": rational_gap,
            "minimum_scaled": present(scaled),
            "minimum_absolute": present(absolute),
        })

    return {
        "statement": "Finite-box certificate only: |h0+h1(e+e^2)+h2e^3| H^(5/2) > 73/100 for 1<=H<=B",
        "decimal_output_note": "Decimal strings are rounded presentation approximations. All certificates use the exact integer numerators and denominators, not the decimal strings.",
        "taylor_order": taylor_order,
        "e_interval": {"lower_numerator": elo, "upper_numerator": ehi, "denominator": eden},
        "linear_form_interval_denominator": denominator,
        "scaled_squared_interval_denominator": denominator**2,
        "pairs_checked": pairs_checked,
        "nearest_integer_ambiguities": 0,
        "minimum_nearest_integer_margin_numerator_over_2D": least_nearest_margin,
        "elapsed_seconds": perf_counter() - start,
        "prefix_results": summaries,
        "tiny_pade_certificate": tiny_pade_certificate(),
        "all_height_analytic_certificate_metadata": analytic_certificate_metadata(),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefixes", nargs="+", type=int, default=[10, 100, 1000])
    parser.add_argument("--taylor-order", type=int, default=35)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = scan(args.prefixes, args.taylor_order)
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "pairs_checked": result["pairs_checked"],
        "nearest_integer_ambiguities": result["nearest_integer_ambiguities"],
        "elapsed_seconds": result["elapsed_seconds"],
        "tiny_pade_exact_orders": result["tiny_pade_certificate"]["exact_vanishing_orders"],
        "tiny_pade_jet_determinant": result["tiny_pade_certificate"]["jet_determinant"],
        "analytic_arithmetic_beta": result["all_height_analytic_certificate_metadata"]["exact_arithmetic_verified_by_this_script"]["beta"],
        "all_height_proof_verified_by_finite_scan": False,
        "prefix_results": [{
            "B": row["height_bound"],
            "total_candidates": row["total_candidates_checked"],
            "scaled_h": row["minimum_scaled"]["h"],
            "scaled_interval": row["minimum_scaled"]["scaled_interval_decimal"],
            "absolute_h": row["minimum_absolute"]["h"],
            "absolute_interval": row["minimum_absolute"]["absolute_interval_decimal"],
            "gap_0.73_certified": row["uniform_finite_box_gap_73_over_100_certified"],
        } for row in result["prefix_results"]],
    }, indent=2))


if __name__ == "__main__":
    main()
