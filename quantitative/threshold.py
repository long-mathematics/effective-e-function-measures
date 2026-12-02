"""Optimize the final numerical thresholds from an already certified form packet.

This module does NOT construct a differential module, certify E-function data,
or compute an all-height constant for the Bessel/polyexponential examples.
Its input consists of finite exact numerical bounds supplied by that earlier
work. All conclusions are conditional on the stated forms-interface premises.

Commands (Python standard library only)::

    python3 -m quantitative.threshold compute input.json --output result.json
    python3 -m quantitative.threshold verify result.json --input input.json

Input: {"parameters": {...}, "Q_candidates": [positive integers, ...]}.
Required parameters are n,r,e,c1,c2,d_B,d_beta,C0,C1,A1,A2,r0,epsilon.
Optional parameters: s (default r), delta, eta. Integers or literal rational
strings are accepted; floating point and symbolic expressions are rejected.
The guaranteed canonical Q is added to the finite candidate list. The smallest
M_star is selected, with ties resolved by Q. No global optimum is asserted.

The returned rational constant has numerator 1 and an EXACT integer-expression
tree for its denominator. That denominator is intentionally not materialized.
Threshold comparisons, integer roots, floors, ceilings, and baseline comparisons
use exact integer arithmetic. The separate verifier checks boundary predicates,
identities, and the final expression; it does not rerun the threshold searches.
"""

from __future__ import annotations

import argparse
from copy import deepcopy
from fractions import Fraction
import json
from math import factorial, isqrt
from pathlib import Path
import re
import sys
from typing import Any


# Arbitrary finite exact integer bounds are valid inputs. Python's optional
# decimal conversion limit must not silently restrict this mathematical domain.
# The grammar below remains strict; no input text is evaluated as code.
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


SCHEMA = "conditional-e-function-threshold-certificate-v1"
RATIONAL_PATTERN = re.compile(r"[+-]?\d+(?:/[+-]?\d+)?\Z", re.ASCII)
INTEGER_PATTERN = re.compile(r"(?:0|[1-9]\d*)\Z", re.ASCII)
REQUIRED_INTEGERS = ("n", "r", "e", "c1", "c2", "d_B", "d_beta", "C0", "C1", "A1", "A2")
REQUIRED_RATIONALS = ("r0", "epsilon")
OPTIONAL_PARAMETERS = ("s", "delta", "eta")
SCOPE = {
    "conditional_input": "The fixed-module forms interface and all numerical bounds are supplied and certified separately",
    "computed_here": "Exact thresholds, a finite Q comparison, and the determinant-endgame rational constant",
    "canonical_module_computed": False,
    "E_function_input_certified": False,
    "all_height_Bessel_or_polyexponential_constant_computed": False,
    "optimization_scope": "Provided finite Q list together with the guaranteed canonical Q, for fixed delta and eta",
    "global_optimum_claimed": False,
    "integer_expression_semantics": "int, mul, pow and max are exact operations on nonnegative integers",
}


class CertificateError(ValueError):
    """Invalid input or a failed exact certificate assertion."""


def check(condition: bool, message: str) -> None:
    if not condition:
        raise CertificateError(message)


def rational(value: Any) -> Fraction:
    if type(value) is int:
        return Fraction(value)
    check(type(value) is str and RATIONAL_PATTERN.fullmatch(value) is not None,
          "Expected an integer or literal rational string")
    parts = value.split("/")
    numerator = int(parts[0])
    denominator = int(parts[1]) if len(parts) == 2 else 1
    check(denominator != 0, "A rational denominator is zero")
    return Fraction(numerator, denominator)


def integer(value: Any, minimum: int = 0) -> int:
    result = rational(value)
    check(result.denominator == 1 and result >= minimum,
          f"Expected an integer at least {minimum}")
    return result.numerator


def positive_decimal(value: Any, minimum: int = 1) -> int:
    check(type(value) is str and INTEGER_PATTERN.fullmatch(value) is not None,
          "Certificate integers must be canonical nonnegative decimal strings")
    result = int(value)
    check(result >= minimum, f"Certificate integer must be at least {minimum}")
    return result


def ceil_fraction(value: Fraction) -> int:
    return -((-value.numerator) // value.denominator)


def normalize_input(data: Any) -> tuple[dict, list[int]]:
    check(type(data) is dict and set(data) <= {"parameters", "Q_candidates", "label", "description"}
          and "parameters" in data, "Input must contain parameters and optional Q_candidates/metadata")
    supplied = data["parameters"]
    expected = set(REQUIRED_INTEGERS + REQUIRED_RATIONALS)
    check(type(supplied) is dict and expected <= set(supplied)
          and set(supplied) <= expected | set(OPTIONAL_PARAMETERS),
          "Missing or unknown numerical parameter")
    p = {key: integer(supplied[key], 0 if key == "c2" else 1)
         for key in REQUIRED_INTEGERS}
    check(p["c1"] >= 2, "c1 must be at least 2")
    p.update({key: rational(supplied[key]) for key in REQUIRED_RATIONALS})
    check(0 < p["r0"] < 1 and p["epsilon"] > 0, "Need 0<r0<1 and epsilon>0")
    p["s"] = integer(supplied.get("s", p["r"]), p["r"])
    n, d, epsilon = p["n"], p["n"] + 1, p["epsilon"]
    delta_max = epsilon / (n + d * (n + epsilon))
    loss = max(Fraction(0), n + 1 - Fraction(p["r"], p["e"]))
    check(loss < delta_max, "The given module slope leaves no admissible delta in this endgame")
    p["delta"] = rational(supplied["delta"]) if "delta" in supplied else (loss + delta_max) / 2
    check(0 < p["delta"] <= Fraction(1, 2) and p["delta"] < delta_max,
          "delta is outside the proved open normalization/endgame range")
    check(Fraction(p["r"], p["e"]) >= n + 1 - p["delta"],
          "The supplied module slope is too small for delta")
    a, b = 1 - d * p["delta"], n * (1 + p["delta"])
    default_eta = ((n + epsilon) * a / b - 1) / 2
    p["eta"] = rational(supplied["eta"]) if "eta" in supplied else default_eta
    check(p["eta"] > 0 and (1 + p["eta"]) * b / a <= n + epsilon,
          "eta is outside the proved endgame range")
    choices = data.get("Q_candidates", [])
    check(type(choices) is list, "Q_candidates must be a finite list")
    choices = [integer(q, 1) for q in choices]
    canonical = ceil_fraction(2 * (p["e"] + 1) / p["delta"])
    choices = sorted(set(choices + [canonical]))
    return p, choices


def parameter_json(p: dict) -> dict:
    return {key: str(p[key]) for key in sorted(p)}


def ceil_nth_root(value: int, degree: int) -> int:
    """Least nonnegative integer x with x**degree>=value, by integer Newton."""
    check(value >= 0 and degree >= 1, "Invalid integer root")
    if value <= 1 or degree == 1:
        return value
    if degree >= value.bit_length():
        return 2
    x = 1 << ((value.bit_length() + degree - 1) // degree)
    while True:
        y = ((degree - 1) * x + value // pow(x, degree - 1)) // degree
        if y >= x:
            break
        x = y
    # Integer Newton descends to the floor root. These exact final predicates
    # also make the output convention explicit at perfect powers.
    while pow(x, degree) > value:
        x -= 1
    while pow(x + 1, degree) <= value:
        x += 1
    return x if pow(x, degree) == value else x + 1


def power_predicate(m: int, sigma: Fraction, factor: Fraction) -> bool:
    check(m >= 1 and sigma > 0 and factor > 0, "Invalid rational-power predicate")
    return pow(m, sigma.numerator) * pow(factor.denominator, sigma.denominator) >= pow(factor.numerator, sigma.denominator)


def power_threshold(sigma: Fraction, factor: Fraction) -> int:
    """Exact equivalent of monotone search: ceiling of an integer root."""
    check(sigma > 0 and factor > 0, "Power threshold requires positive arguments")
    if factor <= 1:
        return 1
    numerator = pow(factor.numerator, sigma.denominator)
    denominator = pow(factor.denominator, sigma.denominator)
    target = (numerator + denominator - 1) // denominator
    return ceil_nth_root(target, sigma.numerator)


def step_predicate(j: int, eta: Fraction) -> bool:
    check(j >= 3 and eta > 0, "Invalid step-growth predicate")
    u, v = eta.numerator, eta.denominator
    return pow(j, v * j) <= pow(j - 1, (u + v) * (j - 1))


def step_threshold(eta: Fraction) -> int:
    lower, upper = 2, 3
    while not step_predicate(upper, eta):
        lower, upper = upper, 2 * upper
    while upper - lower > 1:
        middle = (lower + upper) // 2
        if step_predicate(middle, eta):
            upper = middle
        else:
            lower = middle
    return upper


def cofactor_bound(n: int) -> int:
    check(n >= 1, "The determinant dimension must be positive")
    divisor = 1 << (n - 1)
    bound = min(factorial(n), divisor * (isqrt(pow(n, n)) // divisor))
    check(bound >= 1, "The cofactor bound must be positive")
    return bound


def ast_int(value: int) -> dict:
    check(type(value) is int and value >= 0, "Negative/nonintegral expression leaf")
    return {"op": "int", "value": str(value)}


def ast_power(base: int, exponent: int) -> dict:
    return {"op": "pow", "base": ast_int(base), "exponent": ast_int(exponent)}


def denominator_expression(m_star: int, b: Fraction, gamma: Fraction, n: int) -> dict:
    j = cofactor_bound(n)
    return {"op": "max", "args": [
        {"op": "mul", "args": [ast_int(2 * j), ast_power(m_star, ceil_fraction(m_star * b))]},
        {"op": "mul", "args": [ast_int(2 * j), ast_power(2 * n * j, ceil_fraction(gamma))]},
    ]}


def candidate_data(p: dict, q: int) -> dict:
    delta, n, e, r = p["delta"], p["n"], p["e"], p["r"]
    alpha = Fraction(r, e) - Fraction(1, q)
    t, nu = Fraction(e, q) + delta / 8, alpha - delta / 8
    sigma_h, sigma_e = delta - t, nu - 1 - t - n + 2 * delta
    answer = {"Q": q, "alpha": str(alpha), "t": str(t), "nu": str(nu),
              "sigma_H": str(sigma_h), "sigma_E": str(sigma_e)}
    if sigma_h <= 0 or sigma_e <= 0:
        answer.update({"status": "inadmissible", "reason": "Both rational margins must be strictly positive"})
        return answer
    c = e * p["c2"] + p["c1"]
    f = 1 - Fraction(1, alpha.denominator)
    m_rank = ceil_fraction(Fraction(p["c1"] + p["c2"] - n) / (alpha - n))
    m_cutoff = ceil_fraction(8 * (c - 1 + e * f) / delta)
    m_linear = max(2, m_rank, m_cutoff)
    r_b = p["d_B"] / p["r0"]
    g_h = p["d_beta"] * p["A1"] * r_b * pow(p["C0"], q)
    g_e = p["d_beta"] * p["A2"] * r_b * pow(p["C0"], q) * pow(3 * p["C1"], r)
    answer.update({"status": "admissible", "fractional_part_cap": str(f),
                   "R_B": str(r_b), "G_H": str(g_h), "G_E": str(g_e),
                   "rank_cutoff": str(m_rank), "derivative_cutoff": str(m_cutoff),
                   "M_linear": str(m_linear)})
    return answer


def candidate_boundary(p: dict, base: dict, m_h: int, m_e: int, step: int) -> dict:
    m_one = max(int(base["M_linear"]), m_h, m_e)
    m_star = max(m_one, 2, step - 1)
    alpha = Fraction(base["alpha"])
    k = (alpha * m_one).__floor__()
    c = p["e"] * p["c2"] + p["c1"]
    k_zero = p["r"] * m_one - p["e"] * k + c - 1
    answer = deepcopy(base)
    answer.update({"height_power_threshold": str(m_h), "error_power_threshold": str(m_e),
                   "M1": str(m_one), "M1_bit_length": m_one.bit_length(),
                   "M_star": str(m_star), "M_star_bit_length": m_star.bit_length(),
                   "at_M1": {"K": str(k), "k0": str(k_zero),
                             "rank_slack": str(k - p["n"] * (m_one - 1) - p["c2"] - p["c1"]),
                             "Siegel_slack": str(p["r"] * m_one * base["Q"] - p["e"] * k * base["Q"] - p["e"] * m_one)}})
    return answer


def baseline_data(p: dict, optimized_m: int, optimized_star: int) -> dict:
    """Prior certified formulas, retained only as a labelled comparison."""
    e, r, n, delta = p["e"], p["r"], p["n"], p["delta"]
    q = 2 * e * p["s"] + ceil_fraction(2 * (e + 1) / delta)
    c, radius_factor = e * p["c2"] + p["c1"], ceil_fraction(p["d_B"] / p["r0"])
    j = ceil_fraction(8 / delta)
    g = max(p["d_beta"] * p["A1"] * radius_factor * pow(p["C0"], q),
            2 * p["d_beta"] * p["A2"] * radius_factor * pow(p["C0"], q) * pow(3 * p["C1"], r), 1)
    m_one = max(2, 2 * e * p["s"] * (p["c1"] + p["c2"] + 2),
                2 * (e + e * p["c2"] + p["c1"] + 1),
                ceil_fraction(8 * (e + c) / delta), j, pow(g, j))
    m_star = max(m_one, 3, 1 + ceil_fraction(4 / delta))
    d, a, b = n + 1, 1 - (n + 1) * delta, n * (1 + delta)
    gamma = n * (1 + delta) ** 2 / a
    admissible = d * delta < 1 and gamma <= n + p["epsilon"]
    constant = None
    if admissible:
        coefficient = 2 * factorial(d)
        constant = {"numerator": "1", "denominator": {"op": "max", "args": [
            {"op": "mul", "args": [ast_int(coefficient), ast_power(m_star, m_star * ceil_fraction(b))]},
            ast_power(coefficient, ceil_fraction(gamma) + 1),
        ]}}
    return {"label": "Previous sufficient threshold and determinant formulas; not an optimal baseline",
            "Q": q, "power": j, "common_factor": str(g),
            "M1": str(m_one), "M1_bit_length": m_one.bit_length(),
            "M_star": str(m_star), "M_star_bit_length": m_star.bit_length(),
            "old_endgame_admissible_for_same_delta": admissible,
            "old_gamma": str(gamma), "constant_if_admissible": constant,
            "optimized_M1_no_larger": optimized_m <= m_one,
            "optimized_M_star_no_larger": optimized_star <= m_star}


def endgame_data(p: dict, step: int) -> dict:
    n, delta, eta = p["n"], p["delta"], p["eta"]
    a, b = 1 - (n + 1) * delta, n * (1 + delta)
    gamma = (1 + eta) * b / a
    j = cofactor_bound(n)
    return {"a": str(a), "b": str(b), "gamma": str(gamma),
            "target_exponent": str(n + p["epsilon"]),
            "step_threshold_J_eta": str(step), "step_cutoff_J_eta_minus_one": str(step - 1),
            "cofactor_bound_J_n": str(j), "D0": str(j), "D1": str(n * j),
            "constant_convention": "c_eff is 1 divided by the displayed exact integer-expression denominator"}


def compute(data: Any) -> dict:
    p, choices = normalize_input(data)
    step = step_threshold(p["eta"])
    candidates = []
    for q in choices:
        base = candidate_data(p, q)
        if base["status"] == "admissible":
            m_h = power_threshold(Fraction(base["sigma_H"]), Fraction(base["G_H"]))
            m_e = power_threshold(Fraction(base["sigma_E"]), Fraction(base["G_E"]))
            base = candidate_boundary(p, base, m_h, m_e, step)
        candidates.append(base)
    available = [entry for entry in candidates if entry["status"] == "admissible"]
    check(bool(available), "No admissible Q candidate")
    selected = min(available, key=lambda row: (int(row["M_star"]), row["Q"]))
    m_star, m_one = int(selected["M_star"]), int(selected["M1"])
    endgame = endgame_data(p, step)
    answer = {"schema": SCHEMA, "scope": deepcopy(SCOPE), "parameters": parameter_json(p),
              "Q_candidates": choices,
              "canonical_Q": ceil_fraction(2 * (p["e"] + 1) / p["delta"]),
              "candidates": candidates, "selection_rule": "Smallest M_star; ties use the smaller Q",
              "selected_Q": selected["Q"], "selected_M1": str(m_one), "selected_M_star": str(m_star),
              "endgame": endgame,
              "constant": {"numerator": "1", "denominator": denominator_expression(m_star, Fraction(endgame["b"]), Fraction(endgame["gamma"]), p["n"])},
              "baseline": baseline_data(p, m_one, m_star)}
    verify(data, answer)
    return answer


def verify(data: Any, certificate: Any) -> bool:
    """Check identities and minimal boundary predicates without rerunning searches."""
    p, choices = normalize_input(data)
    check(type(certificate) is dict and certificate.get("schema") == SCHEMA, "Wrong certificate schema")
    check(certificate.get("scope") == SCOPE and certificate.get("parameters") == parameter_json(p),
          "Scope or numerical input does not match")
    check(certificate.get("Q_candidates") == choices
          and certificate.get("canonical_Q") == ceil_fraction(2 * (p["e"] + 1) / p["delta"]),
          "Candidate list does not match the input")
    endgame = certificate.get("endgame")
    check(type(endgame) is dict, "Missing endgame data")
    step = positive_decimal(endgame.get("step_threshold_J_eta"), 3)
    check(step_predicate(step, p["eta"]) and (step == 3 or not step_predicate(step - 1, p["eta"])),
          "Incorrect least step-growth threshold")
    check(endgame == endgame_data(p, step), "Incorrect endgame arithmetic")
    rows = certificate.get("candidates")
    check(type(rows) is list and len(rows) == len(choices), "Wrong number of candidate certificates")
    available = []
    for q, row in zip(choices, rows):
        base = candidate_data(p, q)
        if base["status"] == "inadmissible":
            check(row == base, "Incorrect inadmissible candidate")
            continue
        check(type(row) is dict, "Malformed candidate")
        m_h, m_e = positive_decimal(row.get("height_power_threshold")), positive_decimal(row.get("error_power_threshold"))
        for m, sigma, factor in ((m_h, Fraction(base["sigma_H"]), Fraction(base["G_H"])),
                                 (m_e, Fraction(base["sigma_E"]), Fraction(base["G_E"]))):
            check(power_predicate(m, sigma, factor) and (m == 1 or not power_predicate(m - 1, sigma, factor)),
                  "A rational-power threshold or its predecessor test fails")
        check(row == candidate_boundary(p, base, m_h, m_e, step), "Incorrect candidate boundary arithmetic")
        m_one = int(row["M1"])
        k, k_zero = int(row["at_M1"]["K"]), int(row["at_M1"]["k0"])
        check(int(row["at_M1"]["rank_slack"]) >= 0 and int(row["at_M1"]["Siegel_slack"]) >= 0,
              "Rank or Siegel inequality fails at M1")
        check(1 <= k <= p["r"] * m_one and Fraction(base["nu"]) * m_one <= k
              and 0 <= k_zero <= Fraction(base["t"]) * m_one < m_one,
              "Derivative/order cutoff inequalities fail at M1")
        available.append(row)
    check(bool(available), "No admissible candidate")
    selected = min(available, key=lambda row: (int(row["M_star"]), row["Q"]))
    m_star, m_one = int(selected["M_star"]), int(selected["M1"])
    check(certificate.get("selection_rule") == "Smallest M_star; ties use the smaller Q"
          and certificate.get("selected_Q") == selected["Q"]
          and certificate.get("selected_M1") == str(m_one)
          and certificate.get("selected_M_star") == str(m_star), "Incorrect finite-candidate selection")
    expected_constant = {"numerator": "1", "denominator": denominator_expression(m_star, Fraction(endgame["b"]), Fraction(endgame["gamma"]), p["n"])}
    check(certificate.get("constant") == expected_constant, "Incorrect exact rational constant")
    check(certificate.get("baseline") == baseline_data(p, m_one, m_star), "Incorrect baseline comparison")
    expected_keys = {"schema", "scope", "parameters", "Q_candidates", "canonical_Q", "candidates", "selection_rule", "selected_Q", "selected_M1", "selected_M_star", "endgame", "constant", "baseline"}
    check(set(certificate) == expected_keys, "Unexpected certificate fields")
    return True


def load_json(path: str | Path) -> Any:
    return json.loads(Path(path).read_text())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    make = commands.add_parser("compute", help="Optimize a conditional numerical packet")
    make.add_argument("input")
    make.add_argument("--output", required=True)
    audit = commands.add_parser("verify", help="Check identities and exact boundary certificates")
    audit.add_argument("certificate")
    audit.add_argument("--input", required=True)
    args = parser.parse_args()
    try:
        data = load_json(args.input)
        if args.command == "compute":
            certificate = compute(data)
            destination = Path(args.output)
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_text(json.dumps(certificate, indent=2, sort_keys=True) + "\n")
            row = next(row for row in certificate["candidates"] if row["Q"] == certificate["selected_Q"])
            print(json.dumps({"verified": True, "conditional": True, "selected_Q": certificate["selected_Q"],
                              "M1_bit_length": row["M1_bit_length"], "certificate": str(destination)}, sort_keys=True))
        else:
            verify(data, load_json(args.certificate))
            print(json.dumps({"verified": True, "conditional": True, "certificate": args.certificate}, sort_keys=True))
    except (CertificateError, OSError, json.JSONDecodeError) as exc:
        parser.exit(2, f"error: {exc}\n")


if __name__ == "__main__":
    main()
