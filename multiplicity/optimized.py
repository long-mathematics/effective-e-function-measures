"""Sharper exact multiplicity certificates, preserving the audited v1 routine.

Commands::

    python3 -m multiplicity.optimized compute input.json --output certificate.json
    python3 -m multiplicity.optimized verify certificate.json --input input.json
    python3 -m multiplicity.optimized materialize certificate.json --max-bits 4096

Input is the same strict rational coefficient-array format as constant.py.
The v1 certificate is embedded and independently verified. New candidates
retain ord_0(D), the signed trace residue, and the empty-family case;
simple poles additionally use exterior residue spectra. Regular higher-pole
systems use an Euler-scaled inverse gauge and exact indicial-root enclosures.
Diagonal irregular systems use exact residues and the dimension of their
zero-exponential sector. A genuinely nondiagonal irregular system retains
the explicit BCY fallback, represented by an exact arithmetic expression.

All root enclosures use the public exact Poly.intervals API over QQ, never
floating-point nroots. Floors apply to an INTEGER multiplicity budget, not
to an asserted real inequality S <= m*mu+floor(B). The rank interface is
unchanged: one-based columns 1 <= k < tau+c have rank q-rho.

This implements only the multiplicity subroutine, not the final selected
E-value Diophantine constant. The written proof is in the repository's
multiplicity optimization audit. The verifier checks exact substitutions
and identities; it does not re-prove that mathematical argument or BCY.
"""

from __future__ import annotations

import argparse
from copy import deepcopy
import json
from pathlib import Path
from typing import Any

import sympy as sp

from . import constant as base


Z, X = base.Z, base.X
CertificateError = base.CertificateError
MaterializationTooLarge = base.MaterializationTooLarge
materialize = base.materialize
SCHEMA = "rational-system-multiplicity-optimized-certificate-v2"
SCOPE = deepcopy(base.SCOPE)
SCOPE.update({
    "integer_multiplicity_budget": "Every integer L<=S satisfies L<=m*mu+c-1; no real bound S<=m*mu+c-1 is inferred by flooring",
    "baseline_preserved": "constant.py and its v1 certificate format are unchanged",
    "root_enclosures": "Exact rational real intervals and complex rectangles from SymPy Poly.intervals(all=True,eps=1/(8*q))",
    "root_verification": "Recompute the deterministic exact root-enclosure certificate; no floating-point roots",
    "global_optimality_claimed": False,
})
SOURCES = deepcopy(base.SOURCES)
SOURCES["optimized_minor_bound"] = {
    "proof_note": "notes/multiplicity-optimization-audit.md",
    "retained_bound": "K=max(d*h,floor((q-1)*R+trace+(d+kappa+1-ord0D)*h)); c=max(2,1+K)",
    "spectral_bound": "K=d*h+floor(upper_bound(sum max(Re residue_eigenvalue,0)))",
    "diagonal_bound": "K=d*h+floor(max_{0<=e<=nilsson_sector_dimension}(s_e-(ord0D-1)*e*(e-1)/2))",
}


def root_enclosures(polynomial: sp.Poly) -> dict:
    """Finite exact rational certificate for every root, with multiplicity."""
    polynomial = sp.Poly(polynomial.as_expr(), X, domain=sp.QQ).monic()
    degree = int(polynomial.degree())
    base.check(degree >= 1, "Root certificate needs positive degree")
    epsilon = sp.Rational(1, 8 * degree)
    records = []
    square_free = polynomial.sqf_list()[1]
    # Poly.intervals(all=True) does not support every nonsquarefree input.
    # Exact square-free decomposition supplies a finite public-API route,
    # with multiplicities restored explicitly rather than discarded.
    for factor, factor_multiplicity in square_free:
        real_roots, complex_roots = factor.intervals(all=True, eps=epsilon)
        for (lower, upper), multiplicity in real_roots:
            records.append({"kind": "real", "real_interval": [str(lower), str(upper)],
                            "imaginary_interval": ["0", "0"],
                            "multiplicity": int(multiplicity * factor_multiplicity)})
        for (lower, upper), multiplicity in complex_roots:
            real_lower, imaginary_lower = lower.as_real_imag()
            real_upper, imaginary_upper = upper.as_real_imag()
            base.check(all(value.is_Rational for value in
                           (real_lower, imaginary_lower, real_upper, imaginary_upper)),
                       "The exact root isolator returned nonrational rectangle endpoints")
            records.append({"kind": "complex", "real_interval": [str(real_lower), str(real_upper)],
                            "imaginary_interval": [str(imaginary_lower), str(imaginary_upper)],
                            "multiplicity": int(multiplicity * factor_multiplicity)})
    base.check(sum(record["multiplicity"] for record in records) == degree,
               "The root enclosures do not account for every root")
    for record in records:
        lo, hi = map(base.rational, record["real_interval"])
        ilo, ihi = map(base.rational, record["imaginary_interval"])
        base.check(lo <= hi and ilo <= ihi and record["multiplicity"] >= 1,
                   "Malformed exact root enclosure")
    real_lowers = [base.rational(record["real_interval"][0]) for record in records]
    real_uppers = [base.rational(record["real_interval"][1]) for record in records]
    lower_sum = sum((record["multiplicity"] * max(sp.Rational(0), lower)
                     for record, lower in zip(records, real_lowers)), sp.Rational(0))
    upper_sum = sum((record["multiplicity"] * max(sp.Rational(0), upper)
                     for record, upper in zip(records, real_uppers)), sp.Rational(0))
    rule = "sum_positive_endpoints"
    if all(lower >= 0 for lower in real_lowers):
        lower_sum = upper_sum = -polynomial.all_coeffs()[1]
        rule = "all_real_parts_nonnegative_use_exact_trace"
    elif all(upper <= 0 for upper in real_uppers):
        lower_sum = upper_sum = sp.Rational(0)
        rule = "all_real_parts_nonpositive"
    return {
        "polynomial": base.poly_json(polynomial.as_expr(), X), "degree": degree,
        "algorithm": "SymPy Poly.sqf_list then Poly.intervals(all=True,eps=1/(8*degree)) over QQ",
        "square_free_factors": [{"polynomial": base.poly_json(factor.as_expr(), X),
                                  "multiplicity": int(multiplicity)}
                                 for factor, multiplicity in square_free],
        "epsilon": str(epsilon), "enclosures": records,
        "all_roots_counted_with_multiplicity": degree,
        "minimum_real_lower_bound": str(min(real_lowers)),
        "positive_real_sum_lower_bound": str(lower_sum),
        "positive_real_sum_upper_bound": str(upper_sum),
        "positive_real_sum_rule": rule,
        "floor_of_positive_real_sum_upper_bound": str(int(sp.floor(upper_sum))),
        "floor_of_actual_positive_real_sum_is_certified": int(sp.floor(lower_sum)) == int(sp.floor(upper_sum)),
    }


def _candidate(name: str, expression: dict, details: dict, priority: int = 0) -> dict:
    base.validate_expression(expression)
    return {"name": name, "priority": priority, "constant_expression": expression,
            "constant_integer": expression["value"] if expression["op"] == "int" else None,
            "details": details}


def retained_candidate(q: int, r_value: dict, trace: sp.Rational, d: int,
                       kappa: int, order_d: int, name: str) -> dict:
    h = q * (q - 1) // 2
    coefficient = d + kappa + 1 - order_d
    base.check(coefficient >= 0, "The uniform mu-bound has a negative coefficient")
    empty_budget = d * h
    if r_value["op"] == "int":
        bound = (q - 1) * int(r_value["value"]) + trace + coefficient * h
        floor_bound = int(sp.floor(bound))
        budget = max(empty_budget, floor_bound)
        expression = base.integer_expression(max(2, 1 + budget))
        details = {"empty_family_budget": empty_budget, "nonempty_real_budget": str(bound),
                   "nonempty_integer_budget": floor_bound, "combined_integer_budget": budget,
                   "signed_trace_retained_exactly": True,
                   "formula": "max(2,1+max(d*h,floor((q-1)*R+trace+(d+kappa+1-ord0D)*h)))"}
    else:
        # Only the compressed fallback permits this documented weakening.
        # It avoids adding signed leaves to the audited nonnegative AST.
        signed_offset = int(sp.floor(trace + coefficient * h))
        used_offset = max(0, signed_offset)
        nonempty = base.expr_add(base.expr_mul(base.integer_expression(q - 1), r_value),
                                 base.integer_expression(used_offset))
        budget = base.expr_max(base.integer_expression(empty_budget), nonempty)
        expression = base.expr_max(base.integer_expression(2),
                                   base.expr_add(base.integer_expression(1), budget))
        details = {"empty_family_budget": empty_budget,
                   "signed_integer_offset": signed_offset, "nonnegative_offset_used": used_offset,
                   "compressed_only_nonnegative_weakening": used_offset != signed_offset,
                   "nonempty_budget_expression": nonempty,
                   "formula": "max(2,1+max(d*h,(q-1)*R+max(0,floor(trace+(d+kappa+1-ord0D)*h))))"}
    return _candidate(name, expression, details, priority=20)


def _spectral_data(matrix: sp.MatrixBase) -> dict:
    residue_matrix = matrix.applyfunc(base.residue)
    polynomial = sp.Poly(residue_matrix.charpoly(X).as_expr(), X, domain=sp.QQ)
    return {"residue_matrix": [[str(value) for value in residue_matrix.row(i)]
                               for i in range(matrix.rows)],
            "root_certificate": root_enclosures(polynomial)}


def _spectral_candidate(data: dict, d: int, h: int) -> dict:
    spectral_floor = int(data["root_certificate"]["floor_of_positive_real_sum_upper_bound"])
    budget = d * h + spectral_floor
    return _candidate("simple_pole_exterior_spectrum", base.integer_expression(max(2, 1 + budget)),
                      {"degree_budget": d * h, "spectral_integer_budget": spectral_floor,
                       "combined_integer_budget": budget,
                       "floor_is_after_sum": True,
                       "formula": "max(2,1+d*h+floor(positive_real_sum_upper_bound))"})


def _diagonal_data(matrix: sp.MatrixBase, order_d: int) -> dict:
    q = matrix.rows
    base.check(matrix.is_diagonal(), "Diagonal branch used for a nondiagonal matrix")
    residues = [base.residue(matrix[i, i]) for i in range(q)]
    entry_poles = [base.pole_order(sp.Matrix([[matrix[i, i]]])) for i in range(q)]
    nilsson_dimension = sum(pole <= 1 for pole in entry_poles)
    descending = sorted(residues, reverse=True)
    sums = [sp.Rational(0)]
    for value in descending:
        sums.append(sums[-1] + value)
    exterior = [sums[e] - (order_d - 1) * e * (e - 1) // 2
                for e in range(nilsson_dimension + 1)]
    maximum = max(exterior)
    return {"diagonal_residues": [str(value) for value in residues],
            "diagonal_pole_orders": entry_poles,
            "nilsson_sector_dimension_upper_bound": nilsson_dimension,
            "descending_residues": [str(value) for value in descending],
            "largest_residue_partial_sums": [str(value) for value in sums],
            "allowed_exterior_dimensions": list(range(nilsson_dimension + 1)),
            "exterior_budgets": [str(value) for value in exterior],
            "maximum_exterior_real_budget": str(maximum),
            "maximum_exterior_integer_budget": int(sp.floor(maximum)),
            "nonzero_exponential_cancellation_creates_no_Nilsson_term": True}


def _diagonal_candidate(data: dict, d: int, h: int) -> dict:
    budget = d * h + data["maximum_exterior_integer_budget"]
    return _candidate("diagonal_irregular_exterior", base.integer_expression(max(2, 1 + budget)),
                      {"degree_budget": d * h,
                       "exterior_integer_budget": data["maximum_exterior_integer_budget"],
                       "combined_integer_budget": budget,
                       "formula": "max(2,1+d*h+floor(max_allowed_e(s_e-(ord0D-1)*binomial(e,2))))"})


def _euler_data(matrix: sp.MatrixBase, baseline_local: dict) -> dict:
    q = matrix.rows
    cyclic = baseline_local["cyclic"]
    inverse = base.read_matrix(cyclic["inverse_gauge"], q, q)
    coefficients = [base.rational_function(value) for value in
                    cyclic["scalar_coefficients_a0_through_aqminus1"]]
    inverse_euler = base.cancel_matrix(inverse * sp.diag(*(Z ** -j for j in range(q))))
    orders = [[base.valuation(inverse_euler[i, j]) for j in range(q)] for i in range(q)]
    minimum_order = min(value for row in orders for value in row if value is not None)
    euler = sp.zeros(q)
    for j in range(q - 1):
        euler[j, j] = j
        euler[j, j + 1] = 1
    euler[q - 1, q - 1] = q - 1
    for j, coefficient in enumerate(coefficients):
        euler[q - 1, j] -= Z ** (q - j) * coefficient
    euler = base.cancel_matrix(euler)
    base.check(all((order := base.valuation(value)) is None or order >= 0 for value in euler),
               "Euler-scaled scalar system is not Fuchsian")
    base.check(base.matrix_equal(matrix * inverse_euler - inverse_euler.diff(Z),
                                 inverse_euler * euler / Z), "Euler inverse-gauge identity failed")
    residue_matrix = euler.applyfunc(base.regular_value)
    polynomial = sp.Poly(residue_matrix.charpoly(X).as_expr(), X, domain=sp.QQ)
    base.check(base.poly_json(polynomial.as_expr(), X) ==
               baseline_local["regular_singular_data"]["indicial_polynomial"],
               "Euler residue and scalar indicial polynomial disagree")
    roots = root_enclosures(polynomial)
    lower = base.rational(roots["minimum_real_lower_bound"])
    bound = max(0, int(sp.ceiling(-lower - minimum_order)))
    return {"inverse_Euler_gauge": base.matrix_json(inverse_euler),
            "inverse_Euler_gauge_convention": "H=G^(-t)*diag(1,z^-1,...,z^(-(q-1))); Y=H*(y,z*y',...)^t",
            "entry_orders_at_zero": [["infinity" if value is None else value for value in row] for row in orders],
            "minimum_nonzero_entry_order": minimum_order,
            "Euler_matrix_B": base.matrix_json(euler),
            "Euler_system_convention": "z*V'=B(z)*V, with B holomorphic at zero",
            "Euler_residue_matrix": [[str(value) for value in residue_matrix.row(i)] for i in range(q)],
            "root_certificate": roots, "R_integer": bound, "kappa": 0,
            "formula_R": "max(0,ceil(-minimum_real_lower_bound-minimum_nonzero_entry_order))"}


def _make_local_and_candidates(matrix: sp.MatrixBase, baseline: dict) -> tuple[dict, list[dict]]:
    """Finite bound arithmetic. The verifier first validates the base identities."""
    q = matrix.rows
    common = baseline["common_data"]
    d, h = common["d_step"], common["h"]
    denominator = base.polynomial(common["D"])
    order_d = base.valuation(denominator.as_expr())
    pole = base.pole_order(matrix)
    base.check(order_d == pole, "Minimal-denominator order differs from the pole order")
    trace = base.rational(common["residue_trace_at_zero"])
    local = {"pole_order_at_zero": pole, "order_D_at_zero_retained": order_d}
    candidates = [_candidate("audited_v1_baseline", deepcopy(baseline["constant_expression"]),
                             {"schema": base.SCHEMA}, priority=100)]
    if pole == 0:
        local.update(branch="ordinary_unchanged", R=base.integer_expression(0), kappa=0)
        candidates.append(_candidate("ordinary_unchanged", deepcopy(baseline["constant_expression"]),
                                     {"formula": "max(2,1+(d+1)*binomial(q,2))"}))
    elif pole == 1:
        spectral = _spectral_data(matrix)
        local.update(branch="simple_pole_optimized", spectral_data=spectral,
                     R=deepcopy(baseline["local_data"]["R"]), kappa=0)
        candidates.append(retained_candidate(q, local["R"], trace, d, 0, order_d,
                                               "retained_denominator_and_trace"))
        candidates.append(_spectral_candidate(spectral, d, h))
    elif matrix.is_diagonal():
        diagonal = _diagonal_data(matrix, order_d)
        local.update(branch="diagonal_irregular_exact", diagonal_data=diagonal,
                     BCY_bound_used_by_optimized_candidate=False)
        candidates.append(_diagonal_candidate(diagonal, d, h))
    elif baseline["local_data"]["branch"] == "cyclic_fuchs":
        euler = _euler_data(matrix, baseline["local_data"])
        local.update(branch="cyclic_fuchs_optimized", Euler_data=euler,
                     R=base.integer_expression(euler["R_integer"]), kappa=0)
        candidates.append(retained_candidate(q, baseline["local_data"]["R"], trace, d, 0, order_d,
                                               "baseline_local_order_retained_denominator"))
        candidates.append(retained_candidate(q, local["R"], trace, d, 0, order_d,
                                               "Euler_gauge_retained_denominator"))
    else:
        base.check(baseline["local_data"]["branch"] == "bcy_irregular", "Unexpected baseline branch")
        local.update(branch="bcy_irregular_optimized", R=deepcopy(baseline["local_data"]["R"]),
                     kappa=pole - 1, BCY_data=deepcopy(baseline["local_data"]["BCY_data"]))
        candidates.append(retained_candidate(q, local["R"], trace, d, pole - 1, order_d,
                                               "retained_BCY_nonnegative_expression"))
    return local, candidates


def _choose(candidates: list[dict]) -> tuple[dict, dict]:
    finite = [candidate for candidate in candidates if candidate["constant_integer"] is not None]
    baseline = candidates[0]
    if finite:
        chosen = min(finite, key=lambda candidate: (int(candidate["constant_integer"]),
                                                    candidate["priority"], candidate["name"]))
        value = int(chosen["constant_integer"])
        if baseline["constant_integer"] is not None:
            old = int(baseline["constant_integer"])
            base.check(value <= old, "Optimized finite bound exceeds the available baseline")
            comparison = {"method": "exact_integer_comparison", "not_larger_than_baseline": True,
                          "strictly_smaller_than_baseline": value < old}
        else:
            bits = max(1, value.bit_length())
            try:
                old = base.materialize(baseline["constant_expression"], max_bits=bits)
            except MaterializationTooLarge:
                comparison = {"method": "baseline_exceeds_finite_candidate_bit_budget",
                              "bit_budget": bits, "not_larger_than_baseline": True,
                              "strictly_smaller_than_baseline": True}
            else:
                if old < value:
                    chosen = baseline
                comparison = {"method": "capped_exact_integer_comparison", "bit_budget": bits,
                              "not_larger_than_baseline": True,
                              "strictly_smaller_than_baseline": value < old}
        return chosen, comparison
    base.check(len(candidates) == 2 and candidates[1]["name"] == "retained_BCY_nonnegative_expression",
               "No proved comparison rule for compressed candidates")
    return candidates[1], {"method": "termwise_bound_from_q_minus_one_and_smaller_nonnegative_offset",
                            "not_larger_than_baseline": True,
                            "strictly_smaller_than_baseline": None}


def compute_certificate(input_data: dict) -> dict:
    baseline = base.compute_certificate(input_data)
    matrix = base.input_matrix(baseline["input"])
    local, candidates = _make_local_and_candidates(matrix, baseline)
    selected, comparison = _choose(candidates)
    certificate = {
        "schema": SCHEMA, "input": deepcopy(baseline["input"]), "dimension": matrix.rows,
        "common_data": deepcopy(baseline["common_data"]),
        "baseline_certificate": baseline, "local_data": local, "candidates": candidates,
        "selected_candidate": selected["name"],
        "constant_expression": deepcopy(selected["constant_expression"]),
        "constant_integer": selected["constant_integer"], "baseline_comparison": comparison,
        "source_references": deepcopy(SOURCES), "scope": deepcopy(SCOPE),
    }
    verify_certificate(certificate)
    return certificate


def verify_certificate(certificate: Any, input_data: dict | None = None) -> dict:
    """Verify identities and recompute exact root bounds, without producing a gauge."""
    base.check(type(certificate) is dict and certificate.get("schema") == SCHEMA, "Unknown optimized certificate schema")
    matrix = base.input_matrix(certificate["input"])
    baseline = certificate["baseline_certificate"]
    base.verify_certificate(baseline, certificate["input"])
    if input_data is not None:
        base.check(base.matrix_equal(matrix, base.input_matrix(input_data)), "Certificate does not match supplied input")
    base.check(certificate.get("dimension") == matrix.rows and certificate.get("common_data") == baseline["common_data"],
               "Incorrect optimized dimension or common data")
    # The baseline verifier checked the supplied cyclic columns, scalar
    # annihilator, inverse gauge, differential identity, and Fuchs test.
    # This stage checks the Euler identity and deterministic root enclosures;
    # it never calls compute_certificate or reconstructs the cyclic vector.
    expected_local, expected_candidates = _make_local_and_candidates(matrix, baseline)
    base.check(certificate.get("local_data") == expected_local, "Incorrect optimized local data or root certificate")
    base.check(certificate.get("candidates") == expected_candidates, "Incorrect candidate formula or integer budget")
    selected, comparison = _choose(expected_candidates)
    base.check(certificate.get("selected_candidate") == selected["name"], "Incorrect candidate selection")
    base.validate_expression(certificate.get("constant_expression"))
    base.check(certificate["constant_expression"] == selected["constant_expression"]
               and certificate.get("constant_integer") == selected["constant_integer"], "Incorrect optimized constant")
    base.check(certificate.get("baseline_comparison") == comparison, "Incorrect baseline comparison")
    base.check(certificate.get("source_references") == SOURCES and certificate.get("scope") == SCOPE,
               "Incorrect optimized source or scope metadata")
    return {"verified": True, "dimension": matrix.rows, "branch": expected_local["branch"],
            "selected_candidate": selected["name"], "constant_integer": selected["constant_integer"],
            "baseline_constant_integer": baseline["constant_integer"],
            "constant_is_exact_compressed_expression": selected["constant_integer"] is None,
            "not_larger_than_baseline": True}


def _load(path: Path) -> dict:
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    compute = commands.add_parser("compute", help="Compute an optimized exact certificate")
    compute.add_argument("input", type=Path)
    compute.add_argument("--output", type=Path, required=True)
    verify = commands.add_parser("verify", help="Verify exact identities, root enclosures, and budgets")
    verify.add_argument("certificate", type=Path)
    verify.add_argument("--input", type=Path)
    expand = commands.add_parser("materialize", help="Expand the exact integer within a bit budget")
    expand.add_argument("certificate", type=Path)
    expand.add_argument("--max-bits", type=int, default=4096)
    args = parser.parse_args()
    try:
        if args.command == "compute":
            certificate = compute_certificate(_load(args.input))
            args.output.write_text(json.dumps(certificate, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            print(json.dumps({"output": str(args.output), **verify_certificate(certificate)}, sort_keys=True))
        elif args.command == "verify":
            print(json.dumps(verify_certificate(_load(args.certificate), _load(args.input) if args.input else None), sort_keys=True))
        else:
            certificate = _load(args.certificate)
            verify_certificate(certificate)
            print(materialize(certificate["constant_expression"], args.max_bits))
    except (CertificateError, MaterializationTooLarge, KeyError, TypeError, ValueError, json.JSONDecodeError) as error:
        parser.exit(2, f"Certificate error: {error}\n")


if __name__ == "__main__":
    main()
