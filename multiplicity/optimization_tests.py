"""Exact tests and reproducible before/after certificates for optimized.py.

Run ``python3 -m multiplicity.optimization_tests``. Add
``--write-certificates multiplicity/optimized_certificates`` to write the
input/certificate pairs and summary. The audited v1 fixtures are read for
comparison and are never changed. These are finite symbolic/software tests,
not execution of the full E-function Diophantine-constant algorithm.
"""

from __future__ import annotations

import argparse
from copy import deepcopy
import json
from pathlib import Path
import sys
import unittest

import sympy as sp

from . import constant as base
from . import optimized as opt
from .tests import cases as baseline_cases, jets


Z = base.Z
CertificateError = base.CertificateError
MaterializationTooLarge = base.MaterializationTooLarge
BASELINE_DIRECTORY = Path(__file__).parent / "certificates"
EXPECTED_LEGACY_CONSTANTS = {
    "zero_rank2": "2", "constant_rank3": "4",
    "euler_positive_large": "1000001", "euler_negative_large": "2",
    "bessel_rank5": "11", "polyexponential_rank7_T1": "22",
    "polyexponential_rank7_T64": "22", "regular_higher_pole2": "2",
    "regular_higher_pole3": "3", "regular_inverse_gauge_pole": "9",
    "irregular_scalar": "2", "irregular_diagonal_rank2": "2",
    "irregular_rational_height": "2",
}


def cases() -> dict[str, tuple[sp.Matrix, str | None]]:
    result = {name: (matrix, EXPECTED_LEGACY_CONSTANTS[name])
              for name, (matrix, _, _) in baseline_cases().items()}
    result.update({
        "spectral_fractional_floor": (sp.diag(sp.Rational(3, 5), sp.Rational(7, 10),
                                             sp.Rational(4, 5)) / Z, "3"),
        "spectral_negative_complex": (sp.Matrix([[-1, -2], [2, -1]]) / Z, "2"),
        "spectral_mixed_complex": (sp.diag(sp.Matrix([[sp.Rational(1, 2), -1],
                                                       [1, sp.Rational(1, 2)]]), -3) / Z, "2"),
        "spectral_nonrational_real": (sp.Matrix([[0, 1], [2, 0]]) / Z, "2"),
        "scalar_fractional_positive": (sp.Matrix([[sp.Rational(7, 2) / Z]]), "4"),
        "irregular_nondiagonal": (sp.Matrix([[0, 1], [Z ** -3, 0]]), None),
        "irregular_nondiagonal_negative_trace": (sp.Matrix([[-5 / Z, 1], [Z ** -3, 0]]), None),
        "diagonal_irregular_no_Nilsson_sector":
            (sp.diag(100 / Z + Z ** -2, -2 / Z + Z ** -3), "3"),
    })
    return result


def proof_ingredient_checks() -> dict:
    # A singular spectral bound cannot replace the ordinary-origin bound.
    # The three remainders 1, exp(z)-1, (exp(z)-1)^2 have orders0,1,2;
    # m=0, mu=e=3, tau=0 requires all three independent columns.
    ordinary = sp.diag(0, 1, 2)
    ordinary_columns = jets(ordinary, sp.ones(3, 1), 1, 3)
    ordinary_rank = sp.Matrix.hstack(*ordinary_columns).rank()
    if ordinary_rank != 3 or sp.Matrix.hstack(*ordinary_columns[:1]).rank() != 1:
        raise AssertionError("The ordinary-origin rank counterexample failed")

    # Floor only after summing: individual floors are all zero, whereas
    # floor(3/5+7/10+4/5)=2. At tau1, c2 gives two columns and fails.
    fractions = [sp.Rational(3, 5), sp.Rational(7, 10), sp.Rational(4, 5)]
    spectral = sp.diag(*fractions) / Z
    fractional_columns = jets(spectral, sp.ones(3, 1), 1, 3)
    full_rank = sp.Matrix.hstack(*fractional_columns).rank()
    short_rank = sp.Matrix.hstack(*fractional_columns[:2]).rank()
    total_order = sum(fractions, sp.Rational(0))
    if total_order != sp.Rational(21, 10) or full_rank != 3 or short_rank != 2:
        raise AssertionError("The fractional spectral floor counterexample failed")
    if not (total_order > 2 and int(sp.floor(total_order)) == 2):
        raise AssertionError("The real-order versus integer-budget distinction failed")

    # Scalar sharpness at the strict cutoff: a=7/2, floor(a)=3,
    # p=(z-1)^2, m2, S=7/2, tau0. First nonzero jet has index2.
    scalar = sp.Matrix([[sp.Rational(7, 2) / Z]])
    scalar_columns = jets(scalar, sp.Matrix([(Z - 1) ** 2]), 1, 3)
    values = [column[0] for column in scalar_columns]
    if values != [0, 0, 2]:
        raise AssertionError("The scalar strict-column boundary failed")

    # The Euler inverse gauge is necessary. For this displayed basis the
    # scalar roots are (1+-sqrt5)/2, while the second system coordinate
    # contains z^-3*y' and has lower order (1-sqrt5)/2-4.
    golden_system = sp.Matrix([[0, Z ** 3], [Z ** -5, -3 / Z]])
    for exponent in ((1 + sp.sqrt(5)) / 2, (1 - sp.sqrt(5)) / 2):
        residual = sp.simplify(exponent * (exponent - 1) - 1)
        if residual != 0:
            raise AssertionError("The independent golden-ratio indicial check failed")
    inverse_gauge = sp.diag(1, Z ** -3)
    scalar_companion = sp.Matrix([[0, 1], [Z ** -2, 0]])
    if not base.matrix_equal(golden_system * inverse_gauge - inverse_gauge.diff(Z),
                             inverse_gauge * scalar_companion):
        raise AssertionError("The independent inverse-gauge identity failed")

    return {
        "ordinary_origin_cannot_use_singular_formula": {
            "A": "diag(0,1,2)", "p": "(1,1,1)^t", "m": 0, "mu": 3, "e": 3,
            "selected_remainder_orders": [0, 1, 2], "S": 3, "tau": 0,
            "rank_of_first_column": 1, "rank_of_first_three_columns": 3,
            "constant_at_least": 4,
        },
        "fractional_spectral_integer_budget": {
            "residues": [str(value) for value in fractions], "m": 0, "mu": 3, "e": 3,
            "S": str(total_order), "tau": 1, "floor_of_sum": 2, "sum_of_individual_floors": 0,
            "rank_with_c2": short_rank, "rank_with_c3": full_rank,
            "real_S_exceeds_m_mu_plus_c_minus_1": True,
            "integer_floor_S_equals_m_mu_plus_c_minus_1": True,
        },
        "scalar_strict_index": {"A": "(7/2)/z", "p": "(z-1)^2", "m": 2,
                                "mu": 1, "S": "7/2", "tau": 0, "constant": 4,
                                "jets_at_one_indices_0_through_2": [0, 0, 2]},
        "Euler_inverse_gauge_loss": {"scalar_operator": "partial^2-z^-2",
                                     "indicial_polynomial": "X^2-X-1",
                                     "inverse_scalar_gauge": "diag(1,z^-3)",
                                     "inverse_Euler_gauge": "diag(1,z^-4)",
                                     "minimum_entry_order": -4},
        "all_checks_passed": True,
    }


class OptimizedMultiplicityCertificates(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.case_data = cases()
        cls.certificates = {
            name: opt.compute_certificate({"matrix": base.matrix_json(matrix)})
            for name, (matrix, _) in cls.case_data.items()
        }

    def test_expected_constants_and_exact_verification(self) -> None:
        for name, (matrix, expected) in self.case_data.items():
            with self.subTest(case=name):
                certificate = self.certificates[name]
                result = opt.verify_certificate(certificate, {"matrix": base.matrix_json(matrix)})
                self.assertTrue(result["verified"])
                self.assertTrue(result["not_larger_than_baseline"])
                self.assertEqual(certificate["constant_integer"], expected)
                if expected is not None:
                    self.assertEqual(opt.materialize(certificate["constant_expression"]), int(expected))

    def test_all_thirteen_audited_v1_certificates_are_unchanged(self) -> None:
        for name in EXPECTED_LEGACY_CONSTANTS:
            with self.subTest(case=name):
                recorded = json.loads((BASELINE_DIRECTORY / f"{name}.certificate.json").read_text(encoding="utf-8"))
                self.assertEqual(self.certificates[name]["baseline_certificate"], recorded)
                self.assertTrue(base.verify_certificate(recorded)["verified"])

    def test_repeated_eigenvalue_multiplicities_are_preserved(self) -> None:
        bessel = self.certificates["bessel_rank5"]["local_data"]["spectral_data"]["root_certificate"]
        values = {tuple(record["real_interval"]): record["multiplicity"] for record in bessel["enclosures"]}
        self.assertEqual(values, {("-1", "-1"): 2, ("0", "0"): 3})
        poly = self.certificates["polyexponential_rank7_T64"]["local_data"]["spectral_data"]["root_certificate"]
        self.assertEqual(poly["all_roots_counted_with_multiplicity"], 7)
        self.assertEqual(poly["enclosures"][0]["multiplicity"], 7)
        self.assertEqual(poly["positive_real_sum_upper_bound"], "0")

    def test_fractional_floor_is_after_the_sum(self) -> None:
        roots = self.certificates["spectral_fractional_floor"]["local_data"]["spectral_data"]["root_certificate"]
        self.assertEqual(roots["positive_real_sum_upper_bound"], "21/10")
        self.assertEqual(roots["floor_of_positive_real_sum_upper_bound"], "2")
        self.assertTrue(roots["floor_of_actual_positive_real_sum_is_certified"])
        self.assertTrue(proof_ingredient_checks()["fractional_spectral_integer_budget"]["real_S_exceeds_m_mu_plus_c_minus_1"])

    def test_complex_and_irrational_roots_have_exact_rational_enclosures(self) -> None:
        for name in ("spectral_negative_complex", "spectral_mixed_complex", "spectral_nonrational_real"):
            with self.subTest(case=name):
                roots = self.certificates[name]["local_data"]["spectral_data"]["root_certificate"]
                for record in roots["enclosures"]:
                    for value in record["real_interval"] + record["imaginary_interval"]:
                        self.assertTrue(base.rational(value).is_Rational)
                self.assertEqual(sum(record["multiplicity"] for record in roots["enclosures"]), roots["degree"])
        negative = self.certificates["spectral_negative_complex"]["local_data"]["spectral_data"]["root_certificate"]
        self.assertEqual(negative["positive_real_sum_upper_bound"], "0")
        self.assertTrue(any(record["kind"] == "complex" for record in negative["enclosures"]))

    def test_Euler_scaled_inverse_gauges_give_sharper_local_orders(self) -> None:
        expectations = {"regular_higher_pole2": (0, 1), "regular_higher_pole3": (0, 2),
                        "regular_inverse_gauge_pole": (-4, 5)}
        for name, (minimum, r_value) in expectations.items():
            with self.subTest(case=name):
                data = self.certificates[name]["local_data"]["Euler_data"]
                self.assertEqual(data["minimum_nonzero_entry_order"], minimum)
                self.assertEqual(data["R_integer"], r_value)
                self.assertEqual(data["kappa"], 0)

    def test_diagonal_irregular_Nilsson_sector_and_scalar_shortcut(self) -> None:
        for name in ("irregular_scalar", "irregular_rational_height", "diagonal_irregular_no_Nilsson_sector"):
            with self.subTest(case=name):
                local = self.certificates[name]["local_data"]
                self.assertFalse(local["BCY_bound_used_by_optimized_candidate"])
                self.assertEqual(local["diagonal_data"]["nilsson_sector_dimension_upper_bound"], 0)
                self.assertEqual(local["diagonal_data"]["allowed_exterior_dimensions"], [0])
                self.assertNotIn("R", local)  # No false assertion that the irregular order loss is zero.
        mixed = self.certificates["irregular_diagonal_rank2"]["local_data"]["diagonal_data"]
        self.assertEqual(mixed["nilsson_sector_dimension_upper_bound"], 1)

    def test_genuinely_nondiagonal_irregular_fallback_stays_exact(self) -> None:
        for name in ("irregular_nondiagonal", "irregular_nondiagonal_negative_trace"):
            with self.subTest(case=name):
                certificate = self.certificates[name]
                self.assertEqual(certificate["local_data"]["branch"], "bcy_irregular_optimized")
                self.assertIsNone(certificate["constant_integer"])
                with self.assertRaises(MaterializationTooLarge):
                    opt.materialize(certificate["constant_expression"], max_bits=4096)
        negative = self.certificates["irregular_nondiagonal_negative_trace"]
        details = next(candidate["details"] for candidate in negative["candidates"]
                       if candidate["name"] == "retained_BCY_nonnegative_expression")
        self.assertEqual(details["signed_integer_offset"], -2)
        self.assertEqual(details["nonnegative_offset_used"], 0)
        self.assertTrue(details["compressed_only_nonnegative_weakening"])

    def test_tampered_root_endpoint_and_multiplicity_are_rejected(self) -> None:
        certificate = deepcopy(self.certificates["spectral_fractional_floor"])
        certificate["local_data"]["spectral_data"]["root_certificate"]["enclosures"][0]["real_interval"][1] = "0"
        with self.assertRaises(CertificateError):
            opt.verify_certificate(certificate)
        certificate = deepcopy(self.certificates["bessel_rank5"])
        certificate["local_data"]["spectral_data"]["root_certificate"]["enclosures"][0]["multiplicity"] = 1
        with self.assertRaises(CertificateError):
            opt.verify_certificate(certificate)

    def test_tampered_Euler_gauge_and_local_order_are_rejected(self) -> None:
        certificate = deepcopy(self.certificates["regular_inverse_gauge_pole"])
        certificate["local_data"]["Euler_data"]["inverse_Euler_gauge"][1][1]["numerator"] = ["0"]
        with self.assertRaises(CertificateError):
            opt.verify_certificate(certificate)
        certificate = deepcopy(self.certificates["regular_higher_pole3"])
        certificate["local_data"]["Euler_data"]["R_integer"] = 1
        with self.assertRaises(CertificateError):
            opt.verify_certificate(certificate)

    def test_tampered_constant_Nilsson_dimension_and_input_are_rejected(self) -> None:
        certificate = deepcopy(self.certificates["bessel_rank5"])
        certificate["constant_integer"] = "10"
        certificate["constant_expression"] = base.integer_expression(10)
        with self.assertRaises(CertificateError):
            opt.verify_certificate(certificate)
        certificate = deepcopy(self.certificates["irregular_diagonal_rank2"])
        certificate["local_data"]["diagonal_data"]["nilsson_sector_dimension_upper_bound"] = 0
        with self.assertRaises(CertificateError):
            opt.verify_certificate(certificate)
        with self.assertRaises(CertificateError):
            opt.verify_certificate(self.certificates["zero_rank2"], {"matrix": base.matrix_json(sp.eye(2))})

    def test_baseline_identity_tampering_is_still_rejected(self) -> None:
        certificate = deepcopy(self.certificates["regular_higher_pole2"])
        certificate["baseline_certificate"]["local_data"]["cyclic"]["inverse_gauge"][0][0]["numerator"] = ["2"]
        with self.assertRaises(CertificateError):
            opt.verify_certificate(certificate)

    def test_scope_does_not_claim_a_real_floor_bound_or_final_Diophantine_constant(self) -> None:
        scope = self.certificates["spectral_fractional_floor"]["scope"]
        self.assertIn("Every integer L<=S", scope["integer_multiplicity_budget"])
        self.assertFalse(scope["all_height_Diophantine_constant_computed"])
        self.assertFalse(scope["global_optimality_claimed"])
        self.assertTrue(proof_ingredient_checks()["all_checks_passed"])


def write_certificates(destination: Path) -> dict:
    destination.mkdir(parents=True, exist_ok=True)
    summary = {"schema": "multiplicity-optimization-checks-v2", "cases": {},
               "tested_sympy_version": sp.__version__, "baseline_fixture_count": 13,
               "scope": "Optimized multiplicity constants and finite symbolic proof ingredients only"}
    for name, (matrix, expected_constant) in cases().items():
        input_data = {"matrix": base.matrix_json(matrix)}
        certificate = opt.compute_certificate(input_data)
        result = opt.verify_certificate(certificate, input_data)
        if result["constant_integer"] != expected_constant:
            raise AssertionError(f"Unexpected optimized constant for {name}")
        input_path = destination / f"{name}.input.json"
        certificate_path = destination / f"{name}.certificate.json"
        input_path.write_text(json.dumps(input_data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        certificate_path.write_text(json.dumps(certificate, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        summary["cases"][name] = {"input_file": input_path.name, "certificate_file": certificate_path.name,
                                  "baseline_comparison": certificate["baseline_comparison"], **result}
    summary["proof_ingredient_checks"] = proof_ingredient_checks()
    summary["case_count"] = len(summary["cases"])
    summary["all_checks_passed"] = True
    (destination / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-certificates", type=Path)
    args, remaining = parser.parse_known_args()
    result = unittest.main(module=__name__, argv=[sys.argv[0], *remaining], exit=False).result
    if not result.wasSuccessful():
        raise SystemExit(1)
    if args.write_certificates:
        summary = write_certificates(args.write_certificates)
        print(json.dumps({"written_to": str(args.write_certificates), "case_count": summary["case_count"],
                          "tested_sympy_version": sp.__version__, "all_checks_passed": True}, sort_keys=True))


if __name__ == "__main__":
    main()
