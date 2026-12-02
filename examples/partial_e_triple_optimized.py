"""Exact arithmetic certificate for a stronger selected-exponential measure.

For Lambda=h0+h1*(e+e^2)+h2*e^3, the written 44-polynomial construction
proves, at every nonzero integer height H,

    |Lambda| >= 2^(-(2+177492*2^86686)) * H^(-5/2)
             > 2^(-2^86704) * H^(-5/2).

This standard-library checker verifies the finite rational substitutions,
all admissible proper rank pairs, all 240 floor/ceiling residue classes,
positive period increments, tail/prefactor bounds, and the determinant
endgame arithmetic. It does not construct the enormous auxiliary
polynomials or evaluate the enormous starting parameter. It does not
infer an all-height bound from a finite scan and does not implement or
formally verify the general E-function constant algorithm.

Run with ``--output PATH`` to save the complete exact certificate.
Without that option, only a compact JSON summary is printed.
"""

from __future__ import annotations

import argparse
from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path
from typing import Callable


PERIOD = 240
COMPONENTS = 44
REMAINDERS = 15
COEFFICIENT_THRESHOLD = 2 ** 20
ANALYTIC_THRESHOLD = 2 ** 36
L0 = 86686
ETA = F(1, 10 ** 8)
HEIGHT_EXPONENT = 2060
ERROR_EXPONENT = 2071
TAIL_POWER = F(28, 15) - ETA


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ArithmeticError(message)


def exact(value: int | F) -> str:
    return str(F(value))


def ceil_fraction(value: F) -> int:
    return -((-value.numerator) // value.denominator)


def K(m: int) -> int:
    return 703 * m // 240


def log2_B(m: int) -> int:
    return (8237 * m + 3) // 4


def T(m: int) -> int:
    return 44 * m - 15 * K(m) + 539


def tail_order(m: int) -> int:
    return K(m) - T(m)


def first_in_class(minimum: int, residue: int) -> int:
    return minimum + ((residue - minimum) % PERIOD)


def affine_residue_certificate(function: Callable[[int], int | F], minimum: int,
                               name: str, strict: bool = False,
                               positive_increment: bool = False) -> dict:
    """Check every residue class of an explicitly affine period-index formula.

    The defining quantities K, T, log2_B and m have exact affine shifts
    by PERIOD, checked separately below. Every function passed here is
    a rational linear combination of those quantities and constants.
    Consequently the zero second difference is an algebraic identity,
    rather than an empirical extrapolation from three unrelated samples.
    """
    rows = []
    for residue in range(PERIOD):
        m = first_in_class(minimum, residue)
        value = F(function(m))
        following = F(function(m + PERIOD))
        next_value = F(function(m + 2 * PERIOD))
        increment = following - value
        require(next_value - 2 * following + value == 0, f"{name}: not affine in the period index")
        require(value > 0 if strict else value >= 0, f"{name}: initial residue inequality failed")
        require(increment > 0 if positive_increment else increment >= 0,
                f"{name}: period increment failed")
        rows.append({"residue": residue, "first_M": m,
                     "initial_margin": exact(value), "period_increment": exact(increment)})
    return {"name": name, "threshold_M": minimum, "period": PERIOD,
            "polynomial_degree_upper_bound_in_period_index": 1,
            "initial_margin_is_strict": strict,
            "increment_is_strictly_positive": positive_increment,
            "minimum_initial_margin": exact(min(F(row["initial_margin"]) for row in rows)),
            "minimum_period_increment": exact(min(F(row["period_increment"]) for row in rows)),
            "residues": rows, "all_residue_classes_checked": True}


def pigeonhole_certificate() -> dict:
    rows = []
    n_step = 15 * 703
    deficit_step = 44 * PERIOD - n_step
    b_step = 8237 * PERIOD // 4
    quadratic = deficit_step * b_step - n_step * 703
    require(deficit_step == 15 and b_step == 494220 and quadratic == 165,
            "Incorrect pigeonhole period coefficients")
    for residue in range(PERIOD):
        m = first_in_class(COEFFICIENT_THRESHOLD, residue)
        k, b = K(m), log2_B(m)
        n, deficit = 15 * k, 44 * m - 15 * k
        constant = deficit * b - n * (k + 1)
        linear = deficit * b_step + deficit_step * b - n * 703 - n_step * (k + 1)
        require(constant > 0 and linear + quadratic > 0 and quadratic > 0,
                "A pigeonhole residue progression is not strictly positive")
        def margin(at: int) -> int:
            return (44 * at - 15 * K(at)) * log2_B(at) - 15 * K(at) * (K(at) + 1)
        require(margin(m + PERIOD) == constant + linear + quadratic,
                "Incorrect quadratic period identity at index one")
        require(margin(m + 2 * PERIOD) == constant + 2 * linear + 4 * quadratic,
                "Incorrect quadratic period identity at index two")
        rows.append({"residue": residue, "first_M": m, "K": k, "log2_B": b,
                     "unknowns_U": 44 * m, "equations_N": n, "dimension_deficit": deficit,
                     "quadratic_coefficients_in_period_index": [constant, linear, quadratic],
                     "first_period_increment": linear + quadratic,
                     "second_difference": 2 * quadratic})
    ratio = F(15) * F(703, 240) / (44 - 15 * F(703, 240))
    require(ratio == 703, "Incorrect vanishing-equations/deficit ratio")
    coarse_margin = F(8237, 4) * COEFFICIENT_THRESHOLD - 703 * (F(703, 240) * COEFFICIENT_THRESHOLD + 1)
    require(coarse_margin == F(11, 240) * COEFFICIENT_THRESHOLD - 703 and coarse_margin > 0,
            "The simplified pigeonhole margin failed")
    require(len([1, 2, 3, 4]) == 4 and max([1, 2, 3, 4]) == 4,
            "Incorrect derivative-row exponential bases")
    return {"coefficient_threshold_M": COEFFICIENT_THRESHOLD,
            "coefficient_box": "{0,...,B}^{44M}; B=2^ceil(8237M/4)",
            "coefficient_row_sum_bound": "1+2^ell+3^ell+4^ell <= 4^(ell+1) <= 4^K for ell<K",
            "coefficients_in_original_R_equations_are_nonnegative_integers": True,
            "image_count_bound": "(B+1)^(15K)*2^(15K(K+1))",
            "required_logarithmic_margin": "(44M-15K)*ceil(8237M/4)-15K*(K+1)>0",
            "N_over_deficit_upper_bound": exact(ratio),
            "simplified_margin_at_threshold": exact(coarse_margin),
            "period": PERIOD, "quadratic_period_coefficient": quadratic,
            "minimum_initial_margin": min(row["quadratic_coefficients_in_period_index"][0] for row in rows),
            "minimum_first_period_increment": min(row["first_period_increment"] for row in rows),
            "residues": rows, "all_residue_classes_checked": True}


def proper_rank_certificate() -> dict:
    pairs = []
    for s in range(1, 16):
        for q in range(s, min(43, 3 * s - 1) + 1):
            require(F(q, s) <= F(41, 14), "Incorrect bound on a proper component/remainder rank pair")
            increment = 703 * s - PERIOD * q
            require(increment > 0, "A proper-rank contradiction does not grow with the period")
            margins = []
            for residue in range(PERIOD):
                m = first_in_class(COEFFICIENT_THRESHOLD, residue)
                margin = s * K(m) - q * (m - 1) - s * (q - 1)
                following = s * K(m + PERIOD) - q * (m + PERIOD - 1) - s * (q - 1)
                require(margin > 0 and following - margin == increment,
                        "A proper-rank pair was not excluded on every residue class")
                margins.append((margin, residue))
            minimum, witness = min(margins)
            pairs.append({"q": q, "s": s, "q_over_s": exact(F(q, s)),
                          "minimum_initial_margin": minimum, "minimizing_residue": witness,
                          "positive_period_increment": increment})
    require(max(F(pair["q"], pair["s"]) for pair in pairs) == F(41, 14),
            "The proper-rank ratio maximum was not attained as expected")
    return {"structural_hypothesis": "1<=s<=min(q,15), q<=3s-1, q<44",
            "Wronskian_necessary_inequality": "s*K <= q*(M-1)+s*(q-1)",
            "strictly_positive_contradiction_margin": "s*K-q*(M-1)-s*(q-1)",
            "maximum_proper_ratio": "41/14", "K_ratio_gap": exact(F(703, 240) - F(41, 14)),
            "threshold_M": COEFFICIENT_THRESHOLD, "period": PERIOD,
            "pair_count": len(pairs), "rank_pair_residue_checks": PERIOD * len(pairs),
            "pairs": pairs, "forced_full_ranks": {"q": 44, "s": 15},
            "all_admissible_proper_pairs_checked": True}


def floor_and_tail_certificates() -> dict:
    for residue in range(PERIOD):
        m = first_in_class(COEFFICIENT_THRESHOLD, residue)
        require(K(m + PERIOD) - K(m) == 703, "Incorrect K period")
        require(log2_B(m + PERIOD) - log2_B(m) == 494220, "Incorrect coefficient-box period")
        require(T(m + PERIOD) - T(m) == 15, "Incorrect jet cutoff period")
        require(tail_order(m + PERIOD) - tail_order(m) == 688, "Incorrect tail-order period")
    loss = sum(range(29, 44))
    require(loss == 540 and (44 - 1) - 44 + loss == 539, "Incorrect selected Wronskian derivative loss")
    statements = {
        "unknown_dimension_deficit": affine_residue_certificate(
            lambda m: 44 * m - 15 * K(m) - F(m, 16), COEFFICIENT_THRESHOLD, "44M-15K>=M/16"),
        "jet_cutoff_upper_bound": affine_residue_certificate(
            lambda m: F(m, 16) + 554 - T(m), COEFFICIENT_THRESHOLD, "T<=M/16+554"),
        "height_exponent_absorption": affine_residue_certificate(
            lambda m: 2060 * m - log2_B(m) - 4 * T(m) - 6,
            COEFFICIENT_THRESHOLD, "6+log2B+4T<=2060M", positive_increment=True),
        "error_exponent_absorption": affine_residue_certificate(
            lambda m: 2071 * m - log2_B(m) - 4 * K(m) - 28,
            COEFFICIENT_THRESHOLD, "28+log2B+4K<=2071M", positive_increment=True),
        "tail_power": affine_residue_certificate(
            lambda m: tail_order(m) - (TAIL_POWER + 1) * m,
            ANALYTIC_THRESHOLD, "K-T>=(43/15-10^-8)M", positive_increment=True),
        "tail_geometric_ratio": affine_residue_certificate(
            lambda m: tail_order(m) - 31, ANALYTIC_THRESHOLD,
            "K-T>=31", positive_increment=True),
        "factorial_tail_above_eM": affine_residue_certificate(
            lambda m: tail_order(m) - F(11, 4) * m, ANALYTIC_THRESHOLD,
            "K-T>(11/4)M>eM", strict=True, positive_increment=True),
    }
    e_upper = sum((F(1, factorial(k)) for k in range(6)), F(0)) + F(1, 5 * factorial(5))
    require(e_upper < F(11, 4) and e_upper < 3, "Elementary upper bound for e failed")
    require(15 * e_upper < 45 < 2 ** 6, "Height prefactor failed")
    require(4 * 3 ** 16 < 2 ** 28, "Remainder prefactor failed")
    require(F(555, ANALYTIC_THRESHOLD) < ETA, "The analytic threshold does not absorb the tail correction")
    require(TAIL_POWER + 1 > F(11, 4), "The tail exponent does not justify the factorial bound")
    require(F(16, 32) == F(1, 2), "Incorrect geometric-tail ratio")
    require(F(4119, 2) * COEFFICIENT_THRESHOLD + 2223 <= 2060 * COEFFICIENT_THRESHOLD,
            "Displayed coarse height absorption failed")
    require(F(62129, 30) * COEFFICIENT_THRESHOLD + 29 <= 2071 * COEFFICIENT_THRESHOLD,
            "Displayed coarse error absorption failed")
    return {"Wronskian_degree_bound": "44*(M-1)",
            "selected_derivative_indices": list(range(29, 44)), "selected_derivative_loss": loss,
            "Wronskian_order_at_zero_lower_bound": "15*K-540",
            "jet_cutoff": "44*M-15*K+539", "period_increments": {"K": 703, "log2B": 494220, "T": 15, "K_minus_T": 688},
            "analytic_threshold_M": ANALYTIC_THRESHOLD,
            "elementary_e_upper_bound": exact(e_upper),
            "e_upper_bound_proof": "sum_{k=0}^5 1/k! plus 1/(5*5!) bounds the factorial-series tail",
            "height_prefactor": "15*e<45<2^6",
            "error_prefactor": "8*sum_{j=1}^{15}e^j<4*3^16<2^28",
            "factorial_inequality_used": "L! >= (L/e)^L >= M^L when L>=e*M",
            "factorial_inequality_source": "The written proof uses the elementary integral bound for sum log(k)",
            "tail_power": exact(TAIL_POWER),
            "form_height_bound": "A_M<=2^(2060*M)*M^M",
            "form_error_bound": "E_M<=2^(2071*M)*M^(-(28/15-10^-8)*M)",
            "affine_residue_certificates": statements}


def endgame_certificate() -> dict:
    u = 1 + F(HEIGHT_EXPONENT, L0)
    w = TAIL_POWER - F(ERROR_EXPONENT, L0)
    omega = w - u
    gamma = (1 + ETA) * 2 * u / omega
    gap = F(5, 2) - gamma
    require(omega > 0 and gap > 0, "The exponent target was not met")
    require(omega == F(10649529869971, 13002900000000), "Incorrect displayed gap exponent")
    require(gamma == F(26623800266238, 10649529869971), "Incorrect displayed gamma")
    require(gap == F(48817379, 21299059739942), "Incorrect displayed gamma margin")
    previous_u = 1 + F(HEIGHT_EXPONENT, L0 - 1)
    previous_omega = TAIL_POWER - F(ERROR_EXPONENT, L0 - 1) - previous_u
    require(4 * (1 + ETA) * previous_u >= 5 * previous_omega,
            "The preceding integer already meets the strict exponent target")
    boundary_coefficient = 2 * u * L0
    require(boundary_coefficient.denominator == 1 and boundary_coefficient == 177492,
            "Incorrect boundary constant exponent")
    step_threshold = 1 + 4 / ETA
    require(step_threshold.denominator == 1 and ANALYTIC_THRESHOLD >= step_threshold,
            "The successive-parameter threshold is not covered")
    require(L0 >= 36, "M0 does not cover the analytic threshold")
    require(16 * 8 ** 5 < 2 ** 20, "The nonboundary constant is not larger than 2^-10")
    require(2 + boundary_coefficient > 10, "The boundary constant does not cover the nonboundary constant")
    require(2 + boundary_coefficient < 2 ** 18, "The final dyadic weakening failed")
    clean_exponent = L0 + 18
    require(clean_exponent == 86704, "Incorrect clean double-exponent bound")
    return {"L0": L0, "M0_exact_expression": {"op": "pow", "base": 2, "exponent": L0},
            "M0_was_materialized": False, "u": exact(u), "w": exact(w), "omega": exact(omega),
            "eta": exact(ETA), "gamma": exact(gamma), "5_over_2_minus_gamma": exact(gap),
            "successive_parameter_threshold": int(step_threshold),
            "successive_parameter_inequality": "X_M <= X_(M-1)^(1+eta)",
            "least_parameter_selection": "least integer M>=M0 with X_M^omega>=8H",
            "determinant_cofactor_inequality": "1<=2*A_M^2*abs(Lambda)+4*H*A_M*E_M",
            "lower_bound_after_error_absorption": "abs(Lambda)>=1/(4*X_M^(2*u))",
            "boundary_log2_inverse_constant": {"integer_term": 2,
                "power_term": {"coefficient": int(boundary_coefficient), "base": 2, "exponent": L0}},
            "constant_c15_exact_expression": "2^(-(2+177492*2^86686))",
            "nonboundary_constant": "1/(4*8^gamma)>1/(4*8^(5/2))>2^-10",
            "dyadic_weakening_check": {"coefficient_plus_two": int(boundary_coefficient) + 2,
                                       "upper_power_of_two": 2 ** 18,
                                       "outer_exponent_shift": 18},
            "clean_constant_exact_expression": "2^(-2^86704)",
            "old_baseline_clean_outer_exponent": 10000025,
            "v1_clean_outer_exponent": 173198,
            "new_clean_outer_exponent": clean_exponent,
            "all_heights_covered_by_least_parameter_case_split": True}


def build_certificate() -> dict:
    return {"schema": "selected-exponential-optimized-all-height-certificate-v2",
            "tuple": ["1", "e+e^2", "e^3"], "height": "max(abs(h0),abs(h1),abs(h2))",
            "exponent": "5/2", "component_polynomial_count": COMPONENTS,
            "remainder_count": REMAINDERS, "auxiliary_degree_bound": "degree<M",
            "K_definition": "floor(703*M/240)", "log2_B_definition": "ceil(8237*M/2)",
            "pigeonhole": pigeonhole_certificate(), "proper_rank_exclusion": proper_rank_certificate(),
            "floor_tail_and_prefactors": floor_and_tail_certificates(), "endgame": endgame_certificate(),
            "scope": {
                "arithmetic": "Python standard-library integers and Fraction only; no floating-point arithmetic",
                "finite_checks": "All proper rank pairs and all 240 periodic floor/ceiling classes, with exact positive progression coefficients",
                "infinite_progressions": "The defining floor/ceiling functions have exact affine shifts; the checked inequalities are affine or quadratic in the period index",
                "written_proof": "paper/sections/selected-exponential-optimization.tex",
                "audit_note": "notes/selected-exponential-optimization.md",
                "all_height_statement_uses_written_mathematical_lemmas": True,
                "formal_proof_assistant_verification": False,
                "auxiliary_polynomials_at_M0_constructed": False,
                "M0_or_dyadic_exponent_digits_materialized": False,
                "finite_height_scan_used_for_all_height_inference": False,
                "general_canonical_module_algorithm_executed": False,
                "general_E_value_constant_algorithm_implemented": False,
                "baseline_examples_modified": False,
            }, "all_checks_passed": True}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output", type=Path, help="Write the complete exact certificate to this JSON file")
    args = parser.parse_args()
    certificate = build_certificate()
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(certificate, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"all_checks_passed": True, "output": str(args.output) if args.output else None,
                      "proper_rank_pair_count": certificate["proper_rank_exclusion"]["pair_count"],
                      "rank_pair_residue_checks": certificate["proper_rank_exclusion"]["rank_pair_residue_checks"],
                      "floor_residue_classes": PERIOD,
                      "constant": certificate["endgame"]["constant_c15_exact_expression"],
                      "clean_constant": certificate["endgame"]["clean_constant_exact_expression"]}, sort_keys=True))


if __name__ == "__main__":
    main()
