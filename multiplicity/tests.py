"""Deterministic branch, proof-ingredient, and tampering checks.

Run ``python3 -m multiplicity.tests``. Add ``--write-certificates DIR``
to regenerate the exact input/certificate pairs and a summary in DIR.
These tests check multiplicity constants and finite symbolic identities;
they do not run the general E-function Diophantine-constant algorithm.
"""

from __future__ import annotations

import argparse
from copy import deepcopy
import json
from math import factorial
from pathlib import Path
import sys
import unittest

import sympy as sp

from .constant import (
    CertificateError, MaterializationTooLarge, Z, compute_certificate,
    input_matrix, integer_expression, materialize, matrix_equal, matrix_json,
    nabla, pole_order, residue, valuation, verify_certificate, _power_capped,
)


def bessel_matrix() -> sp.Matrix:
    return sp.Matrix([
        [0, 0, 0, 0, 0],
        [0, 0, 1, 0, 0],
        [0, -1, -1 / Z, 0, 0],
        [0, 0, 0, 0, 1],
        [0, 0, 0, -4, -1 / Z],
    ])


def polyexponential_matrix(parameter: int = 1) -> sp.Matrix:
    result = sp.zeros(7)
    result[1, 1] = -parameter
    result[2, 0], result[2, 1] = -1 / Z, 1 / Z
    for j in range(3, 7):
        result[j, j - 1] = 1 / Z
    return result


def cases() -> dict[str, tuple[sp.Matrix, str, str | None]]:
    return {
        "zero_rank2": (sp.zeros(2), "ordinary", "2"),
        "constant_rank3": (sp.diag(0, 1, 2), "ordinary", "4"),
        "euler_positive_large": (sp.Matrix([[1000000 / Z]]), "simple_pole", "2000001"),
        "euler_negative_large": (sp.Matrix([[-1000000 / Z]]), "simple_pole", "1000001"),
        "bessel_rank5": (bessel_matrix(), "simple_pole", "26"),
        "polyexponential_rank7_T1": (polyexponential_matrix(), "simple_pole", "57"),
        "polyexponential_rank7_T64": (polyexponential_matrix(64), "simple_pole", "57"),
        "regular_higher_pole2": (sp.Matrix([[0, -1 / Z ** 2], [0, 0]]), "cyclic_fuchs", "9"),
        "regular_higher_pole3": (sp.Matrix([[0, -2 / Z ** 3], [0, 0]]), "cyclic_fuchs", "12"),
        "regular_inverse_gauge_pole": (sp.Matrix([[0, Z ** 3], [Z ** -5, -3 / Z]]), "cyclic_fuchs", "22"),
        "irregular_scalar": (sp.Matrix([[1 / Z ** 2]]), "bcy_irregular", None),
        "irregular_diagonal_rank2": (sp.diag(0, 1 / Z ** 2), "bcy_irregular", None),
        "irregular_rational_height": (
            sp.Matrix([[sp.Rational(1, 6) / Z ** 2 + sp.Rational(1, 10) / Z]]),
            "bcy_irregular", None),
    }


def jets(matrix: sp.MatrixBase, vector: sp.MatrixBase, point: int, count: int) -> list[sp.Matrix]:
    values = []
    current = vector
    for _ in range(count):
        values.append(current.applyfunc(lambda entry: sp.cancel(entry).subs(Z, point)))
        current = nabla(matrix, current)
    return values


def proof_ingredient_checks() -> dict:
    # A positive-rho Padé example exactly at m-c=tau for the original
    # interface. The order test uses factorial coefficients, not series().
    polynomial_p = 30240 - 15120 * Z + 3360 * Z ** 2 - 420 * Z ** 3 + 30 * Z ** 4 - Z ** 5
    polynomial_q = -polynomial_p.subs(Z, -Z)
    vector = sp.Matrix([polynomial_q, polynomial_p, 0])
    system = sp.diag(0, 1, 2)
    coefficients_p = [sp.expand(polynomial_p).coeff(Z, j) for j in range(6)]
    coefficients_q = [sp.expand(polynomial_q).coeff(Z, j) for j in range(6)]
    derivatives = [
        (factorial(k) * coefficients_q[k] if k < 6 else 0)
        + sum(factorial(k) // factorial(k - j) * coefficients_p[j] for j in range(min(5, k) + 1))
        for k in range(12)
    ]
    if not (all(value == 0 for value in derivatives[:11]) and derivatives[11] != 0):
        raise AssertionError("The independent factorial Padé-order check failed")
    values = jets(system, vector, 1, 4)
    determinant = sp.Matrix.hstack(*values[:2])[:2, :].det()
    if determinant != 1 or any(value[2] != 0 for value in values):
        raise AssertionError("The positive-rho rank certificate failed")

    # Euler example: the first nonzero jet has index3. Its generated
    # c=9 supports the direct rank estimate even though m-c is negative.
    euler_p = Z ** 2 * (Z - 1) ** 3
    euler_values = jets(sp.Matrix([[4 / Z]]), sp.Matrix([euler_p]), 1, 4)
    if [value[0] for value in euler_values] != [0, 0, 0, 6]:
        raise AssertionError("Euler derivative-index check failed")
    if valuation(Z ** 4 * euler_p) != 6:
        raise AssertionError("Euler selected remainder order is incorrect")

    # A rank-one cyclic module in a rank-two ordinary system.
    ordinary_p = Z ** 3 * (Z - 2) ** 2
    ordinary_vector = sp.Matrix([ordinary_p, 2 * ordinary_p])
    ordinary_values = jets(sp.zeros(2), ordinary_vector, 2, 4)
    if ordinary_values[0] != sp.zeros(2, 1) or ordinary_values[1] != sp.zeros(2, 1):
        raise AssertionError("Ordinary vanishing-jet check failed")
    if ordinary_values[2] != sp.Matrix([16, 32]):
        raise AssertionError("Ordinary first nonzero jet is incorrect")
    if sp.Matrix.hstack(*ordinary_values).rank() != 1:
        raise AssertionError("Ordinary positive-rho rank is incorrect")

    # A higher-pole gauge of the zero system. The local minor has order0,
    # while a selected remainder has order2; a complementary-minor loss
    # is indispensable in a correct proof of the multiplicity estimate.
    gauge_system = sp.Matrix([[0, -2 / Z ** 3], [0, 0]])
    fundamental = sp.Matrix([[1, Z ** -2], [0, 1]])
    gauge_vector = sp.Matrix([Z ** 2, -1])
    if not matrix_equal(fundamental.diff(Z), gauge_system * fundamental):
        raise AssertionError("Higher-pole gauge identity failed")
    if not matrix_equal(fundamental.T * gauge_vector, sp.Matrix([Z ** 2, 0])):
        raise AssertionError("Higher-pole remainder identity failed")
    if sp.Matrix.hstack(gauge_vector, nabla(gauge_system, gauge_vector)).rank() != 1:
        raise AssertionError("Higher-pole cyclic rank failed")

    # The irregular derivative loss is sharp. The selected Nilsson
    # remainder is1; exp(-1/z) is not treated as a high-order Nilsson germ.
    irregular_system = sp.diag(0, Z ** -2)
    irregular_vector = sp.Matrix([1, 1])
    irregular_minor = sp.Matrix.hstack(irregular_vector, nabla(irregular_system, irregular_vector)).det()
    if irregular_minor != Z ** -2:
        raise AssertionError("Irregular derivative-loss check failed")

    return {
        "pade_positive_rho": {
            "system": "diag(0,1,2)", "p0": str(polynomial_q), "p1": str(polynomial_p), "p2": "0",
            "degree_bound_m": 5, "cyclic_rank_mu": 2, "zero_remainder_dimension_rho": 1,
            "selected_remainder": "p0+p1*exp(z)", "derivatives_at_zero_0_through_11": [str(v) for v in derivatives],
            "selected_remainder_order": 11, "tau": 1, "returned_constant": 4,
            "tau_equals_m_minus_constant": True, "first_two_columns_minor_at_1": str(determinant),
            "rank_equals_q_minus_rho": True,
        },
        "euler_jet_index": {"A": "4/z", "p": "z^2*(z-1)^3", "m": 5, "S": 6, "mu": 1,
                            "tau": 0, "returned_constant": 9, "jets_at_1_indices_0_through_3": [0, 0, 0, 6],
                            "direct_bound_applies_without_upper_tau_restriction": True},
        "ordinary_positive_rho": {"A": "zero_rank2", "p": "z^3*(z-2)^2*(1,2)^t", "m": 5,
                                  "S": 3, "mu": 1, "rho": 1, "tau": 3, "returned_constant": 2,
                                  "first_nonzero_jet_index_at_2": 2, "first_nonzero_jet": [16, 32]},
        "regular_higher_pole_local_loss": {"A": "[[0,-2/z^3],[0,0]]", "p": "(z^2,-1)^t",
                                           "mu": 1, "rho": 1, "selected_remainder_order": 2,
                                           "nonzero_minor": "-1", "minor_order": 0},
        "irregular_local_loss": {"A": "diag(0,z^-2)", "p": "(1,1)^t", "selected_Nilsson_remainder": "1",
                                  "cyclic_minor": "z^-2", "minor_order": -2, "required_exponential_rank": 1,
                                  "flat_sectorial_expansion_misclassified_as_Nilsson": False},
        "all_checks_passed": True,
    }


class MultiplicityCertificates(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.case_data = cases()
        cls.certificates = {
            name: compute_certificate({"matrix": matrix_json(matrix)})
            for name, (matrix, _, _) in cls.case_data.items()
        }

    def test_expected_branches_and_small_constants(self) -> None:
        for name, (matrix, branch, value) in self.case_data.items():
            with self.subTest(case=name):
                certificate = self.certificates[name]
                verified = verify_certificate(certificate, {"matrix": matrix_json(matrix)})
                self.assertTrue(verified["verified"])
                self.assertEqual(verified["branch"], branch)
                self.assertEqual(certificate["constant_integer"], value)
                if value is not None:
                    self.assertEqual(materialize(certificate["constant_expression"]), int(value))

    def test_fuchs_gauges_have_expected_indicial_polynomials(self) -> None:
        expectations = {"regular_higher_pole2": (["0", "1", "1"], "2", "3", 0),
                        "regular_higher_pole3": (["0", "2", "1"], "3", "4", 0),
                        "regular_inverse_gauge_pole": (["-1", "-1", "1"], "2", "6", 3)}
        for name, (indicial, root_bound, r_value, gauge_pole) in expectations.items():
            local = self.certificates[name]["local_data"]
            self.assertEqual(local["regular_singular_data"]["indicial_polynomial"], indicial)
            self.assertEqual(local["regular_singular_data"]["integer_Cauchy_root_bound"], root_bound)
            self.assertEqual(local["regular_singular_data"]["inverse_gauge_pole_order"], gauge_pole)
            self.assertEqual(local["R"]["value"], r_value)

    def test_common_denominator_height_is_not_individual_denominator_maximum(self) -> None:
        certificate = self.certificates["irregular_rational_height"]
        local = certificate["local_data"]
        self.assertEqual(local["BCY_data"]["coefficient_denominator_lcm"], "30")
        self.assertEqual(local["BCY_data"]["H"], "30")
        self.assertEqual(certificate["common_data"]["residue_trace_at_zero"], "1/10")
        self.assertEqual(certificate["common_data"]["C"], "1")

    def test_exact_tower_stays_compressed_and_materialization_refuses(self) -> None:
        certificate = self.certificates["irregular_scalar"]
        bcy = certificate["local_data"]["BCY_data"]
        self.assertEqual(bcy["a"], "6")
        self.assertEqual(bcy["exponent_C_BCY"], {
            "op": "pow", "base": integer_expression(6),
            "exponent": {"op": "pow", "base": integer_expression(6), "exponent": integer_expression(8)}})
        self.assertIsNone(certificate["constant_integer"])
        self.assertLess(len(json.dumps(certificate)), 10000)
        with self.assertRaises(MaterializationTooLarge):
            materialize(certificate["constant_expression"], max_bits=4096)

    def test_materialization_checks_before_oversized_multiplication(self) -> None:
        for base, exponent, cap in ((99, 100, 100), (3, 3, 20)):
            # Fail if an oversized intermediate product is even attempted.
            # These cases exercise the squaring and result-multiply paths.
            class GuardedInteger(int):
                def __mul__(self, other):
                    result = int(self) * int(other)
                    if result > cap:
                        raise AssertionError("An oversized multiplication was attempted")
                    return GuardedInteger(result)

                __rmul__ = __mul__

            with self.subTest(base=base, exponent=exponent, cap=cap):
                with self.assertRaises(MaterializationTooLarge):
                    _power_capped(GuardedInteger(base), exponent, cap)
        expression = {"op": "pow", "base": integer_expression(2), "exponent": integer_expression(99)}
        self.assertEqual(materialize(expression, max_bits=100), 1 << 99)
        expression["exponent"] = integer_expression(100)
        with self.assertRaises(MaterializationTooLarge):
            materialize(expression, max_bits=100)

    def test_arbitrarily_long_literal_integer_coefficient(self) -> None:
        coefficient = "1" + "0" * 5000
        data = {"matrix": [[{"numerator": [coefficient], "denominator": [1]}]]}
        certificate = compute_certificate(data)
        self.assertEqual(certificate["input"]["matrix"][0][0]["numerator"], [coefficient])
        self.assertEqual(certificate["constant_integer"], "2")
        self.assertTrue(verify_certificate(certificate, data)["verified"])

    def test_tampered_constant_rejected(self) -> None:
        certificate = deepcopy(self.certificates["bessel_rank5"])
        certificate["constant_expression"] = integer_expression(25)
        certificate["constant_integer"] = "25"
        with self.assertRaises(CertificateError):
            verify_certificate(certificate)

    def test_tampered_gauge_rejected(self) -> None:
        certificate = deepcopy(self.certificates["regular_higher_pole2"])
        entry = certificate["local_data"]["cyclic"]["inverse_gauge"][0][0]
        entry["numerator"] = ["2"]
        with self.assertRaises(CertificateError):
            verify_certificate(certificate)

    def test_tampered_height_rejected(self) -> None:
        certificate = deepcopy(self.certificates["irregular_rational_height"])
        certificate["local_data"]["BCY_data"]["H"] = "10"
        with self.assertRaises(CertificateError):
            verify_certificate(certificate)

    def test_tampered_order_and_scalar_operator_rejected(self) -> None:
        certificate = deepcopy(self.certificates["euler_positive_large"])
        certificate["local_data"]["R"] = integer_expression(0)
        with self.assertRaises(CertificateError):
            verify_certificate(certificate)
        certificate = deepcopy(self.certificates["regular_inverse_gauge_pole"])
        certificate["local_data"]["regular_singular_data"]["inverse_gauge_pole_order"] = 0
        with self.assertRaises(CertificateError):
            verify_certificate(certificate)
        certificate = deepcopy(self.certificates["regular_higher_pole3"])
        coefficient = certificate["local_data"]["cyclic"]["scalar_coefficients_a0_through_aqminus1"][1]
        coefficient["numerator"] = ["0"]
        with self.assertRaises(CertificateError):
            verify_certificate(certificate)

    def test_input_pin_rejects_a_different_matrix(self) -> None:
        with self.assertRaises(CertificateError):
            verify_certificate(self.certificates["zero_rank2"], {"matrix": matrix_json(sp.eye(2))})

    def test_safe_coefficient_grammar_and_zero_denominators(self) -> None:
        invalid = ["1+1", "__import__('os')", "1.5", "1/0", True]
        for value in invalid:
            data = {"matrix": [[{"numerator": [value], "denominator": [1]}]]}
            with self.subTest(value=value), self.assertRaises(CertificateError):
                input_matrix(data)
        with self.assertRaises(CertificateError):
            input_matrix({"matrix": [[{"numerator": [1], "denominator": [0]}]]})

    def test_rational_cancellation_and_residue_normalization(self) -> None:
        data = {"matrix": [[{"numerator": [-1, 0, 1], "denominator": [-1, 1]}]]}
        certificate = compute_certificate(data)
        self.assertEqual(certificate["common_data"]["D"], ["1"])
        self.assertEqual(certificate["common_data"]["P"], [[["1", "1"]]])
        self.assertEqual(residue((1 + 3 * Z + 2 * Z ** 2) / (Z ** 3 * (1 + Z))), sp.Rational(0))
        self.assertEqual(residue((1 + 3 * Z + 3 * Z ** 2) / (Z ** 3 * (1 + Z))), sp.Rational(1))

    def test_independent_proof_ingredient_oracles(self) -> None:
        self.assertTrue(proof_ingredient_checks()["all_checks_passed"])


def write_certificates(destination: Path) -> dict:
    destination.mkdir(parents=True, exist_ok=True)
    summary = {"schema": "multiplicity-example-checks-v1", "cases": {}, "tested_sympy_version": sp.__version__,
               "scope": "Multiplicity constants and finite symbolic proof ingredients only"}
    for name, (matrix, expected_branch, expected_constant) in cases().items():
        input_data = {"matrix": matrix_json(matrix)}
        certificate = compute_certificate(input_data)
        input_path, certificate_path = destination / f"{name}.input.json", destination / f"{name}.certificate.json"
        input_path.write_text(json.dumps(input_data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        certificate_path.write_text(json.dumps(certificate, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        result = verify_certificate(certificate, input_data)
        if result["branch"] != expected_branch or result["constant_integer"] != expected_constant:
            raise AssertionError(f"Unexpected checked output for {name}")
        summary["cases"][name] = {"input_file": input_path.name, "certificate_file": certificate_path.name,
                                  **result}
    summary["proof_ingredient_checks"] = proof_ingredient_checks()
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
        print(json.dumps({"written_to": str(args.write_certificates), "case_count": len(summary["cases"]),
                          "tested_sympy_version": sp.__version__,
                          "all_checks_passed": True}, sort_keys=True))


if __name__ == "__main__":
    main()
