"""Focused exact tests and reproducible CONDITIONAL threshold certificates.

    python3 -m quantitative.tests
    python3 -m quantitative.tests --write-certificates tmp/checks/quantitative

The numerical packets are deliberately labelled conditional. They are not
certificates of auxiliary constants for any specific E-function tuple.
"""

from __future__ import annotations

import argparse
from copy import deepcopy
from fractions import Fraction
from itertools import permutations, product
import json
from math import factorial
from pathlib import Path
import unittest

from .threshold import (CertificateError, candidate_data, ceil_fraction,
                        ceil_nth_root, cofactor_bound, compute,
                        denominator_expression, normalize_input,
                        power_predicate, power_threshold, step_predicate,
                        step_threshold, verify)


def numerical_packet(delta: str, choices: list[int]) -> dict:
    return {
        "label": "Conditional n=2 numerical forms packet",
        "description": "Synthetic numerical bounds for testing the optimizer; no concrete E-functions or canonical module are certified",
        "parameters": {"n": 2, "r": 3, "e": 1, "s": 3, "c1": 4, "c2": 0,
                       "d_B": 1, "d_beta": 1, "C0": 2, "C1": 1, "A1": 1, "A2": 1,
                       "r0": "1/2", "epsilon": "1/2", "delta": delta},
        "Q_candidates": choices,
    }


PACKETS = {
    "conditional_n1_direct_factorials": {
        "label": "Conditional n=1 numerical forms packet with a small threshold",
        "description": "Synthetic packet allowing independent direct factorial checks of the original height/error expressions",
        "parameters": {"n": 1, "r": 2, "e": 1, "s": 2, "c1": 2, "c2": 0,
                       "d_B": 1, "d_beta": 1, "C0": 1, "C1": 1, "A1": 1, "A2": 1,
                       "r0": "99/100", "epsilon": 10, "delta": "2/5"},
        "Q_candidates": [10],
    },
    "conditional_n2_delta_1_24": numerical_packet("1/24", [27, 40, 48, 52, 54, 55, 56, 58, 64, 80]),
    "conditional_n2_delta_1_20": numerical_packet("1/20", [22, 32, 40, 44, 45, 46, 47, 48, 64]),
    "conditional_n3_cofactor": {
        "label": "Conditional n=3 numerical forms packet",
        "description": "Synthetic packet exercising the cofactor bound J_3=4; no E-function input is certified",
        "parameters": {"n": 3, "r": 4, "e": 1, "s": 4, "c1": 2, "c2": 0,
                       "d_B": 1, "d_beta": 1, "C0": 1, "C1": 1, "A1": 1, "A2": 1,
                       "r0": "1/2", "epsilon": 1, "delta": "1/100"},
        "Q_candidates": [100, 200, 300, 400, 600],
    },
}


def determinant(matrix: list[list[int]]) -> int:
    """Independent small-matrix Leibniz calculation for the cube check."""
    n = len(matrix)
    answer = 0
    for permutation in permutations(range(n)):
        inversions = sum(permutation[i] > permutation[j] for i in range(n) for j in range(i + 1, n))
        term = -1 if inversions % 2 else 1
        for i in range(n):
            term *= matrix[i][permutation[i]]
        answer += term
    return answer


class ThresholdTests(unittest.TestCase):
    certificates: dict = {}

    @classmethod
    def setUpClass(cls) -> None:
        cls.certificates = {name: compute(packet) for name, packet in PACKETS.items()}

    def test_integer_root_against_direct_small_search(self) -> None:
        for degree in range(1, 10):
            root = 0
            for value in range(501):
                while root ** degree < value:
                    root += 1
                self.assertEqual(ceil_nth_root(value, degree), root)
        for degree in (2, 3, 7, 61):
            value = 1234567 ** degree
            self.assertEqual(ceil_nth_root(value, degree), 1234567)
            self.assertEqual(ceil_nth_root(value + 1, degree), 1234568)

    def test_rational_power_threshold_against_enumeration(self) -> None:
        for sigma, factor in ((Fraction(2, 3), Fraction(8, 5)),
                              (Fraction(3, 2), Fraction(27, 8)),
                              (Fraction(1, 4), Fraction(3, 2)),
                              (Fraction(7, 3), Fraction(8)),
                              (Fraction(2), Fraction(1, 3))):
            brute = 1
            while brute ** sigma.numerator * factor.denominator ** sigma.denominator < factor.numerator ** sigma.denominator:
                brute += 1
            self.assertEqual(power_threshold(sigma, factor), brute)
            self.assertTrue(power_predicate(brute, sigma, factor))

    def test_step_threshold_against_sequential_search(self) -> None:
        for eta in (Fraction(1, 2), Fraction(1, 10), Fraction(1, 40), Fraction(1, 168)):
            brute = 3
            while not step_predicate(brute, eta):
                brute += 1
            self.assertEqual(step_threshold(eta), brute)
            for j in range(brute, brute + 10):
                self.assertTrue(step_predicate(j, eta))

    def test_real_cube_cofactor_bound(self) -> None:
        maxima = {}
        for n in (1, 2, 3):
            maxima[n] = max(abs(determinant([list(entries[i*n:(i+1)*n]) for i in range(n)]))
                            for entries in product((-1, 1), repeat=n*n))
            self.assertEqual(cofactor_bound(n), maxima[n])
        self.assertEqual(maxima, {1: 1, 2: 2, 3: 4})
        # This explicit 5x5 vertex realizes the sharper bound 48, whereas
        # rounding Hadamard upward would give 56.
        vertex = [[1] * 5] + [[1] + [1 if i == j else -1 for j in range(4)] for i in range(4)]
        self.assertEqual(abs(determinant(vertex)), 48)
        self.assertEqual(cofactor_bound(5), 48)

    def test_whole_exponent_ceiling(self) -> None:
        expression = denominator_expression(3, Fraction(5, 2), Fraction(11, 3), 3)
        self.assertEqual(expression["args"][0]["args"][0]["value"], "8")
        self.assertEqual(expression["args"][0]["args"][1]["exponent"]["value"], "8")
        self.assertNotEqual(ceil_fraction(3 * Fraction(5, 2)), 3 * ceil_fraction(Fraction(5, 2)))
        self.assertEqual(expression["args"][1]["args"][1]["base"]["value"], "24")
        self.assertEqual(expression["args"][1]["args"][1]["exponent"]["value"], "4")

    def test_exact_floor_rank_cutoff(self) -> None:
        p, _ = normalize_input(PACKETS["conditional_n2_delta_1_24"])
        for q in (40, 55, 96):
            candidate = candidate_data(p, q)
            alpha, rank_cutoff = Fraction(candidate["alpha"]), int(candidate["rank_cutoff"])
            for m in range(1, max(3, rank_cutoff + 10)):
                actual = (alpha * m).__floor__() >= p["n"] * (m - 1) + p["c1"] + p["c2"]
                self.assertEqual(actual, m >= rank_cutoff)

    def test_original_factorial_bounds_at_and_after_threshold(self) -> None:
        certificate = self.certificates["conditional_n1_direct_factorials"]
        self.assertEqual(certificate["selected_M1"], "83")
        self.assertEqual(certificate["selected_Q"], 10)
        # Check the ORIGINAL factorial expressions, independently of the
        # simplified G_H/G_E inequalities used by the optimizer.
        for m in range(83, 106):
            k = (19 * m) // 10
            k_zero = 2 * m - k + 1
            height = factorial(m - 1) * factorial(k_zero) * Fraction(100, 99) ** k_zero
            error = height * m / factorial(k)
            self.assertLessEqual(height.numerator ** 5, m ** (7 * m) * height.denominator ** 5)
            self.assertLessEqual(error.numerator ** 5 * m ** m, error.denominator ** 5)
            self.assertGreaterEqual(k, m - 1 + 2)
            self.assertGreaterEqual(2 * m * 10 - k * 10 - m, 0)

    def test_conditional_benchmark_comparisons(self) -> None:
        certificate = self.certificates["conditional_n2_delta_1_24"]
        self.assertEqual(certificate["selected_Q"], 55)
        selected = next(row for row in certificate["candidates"] if row["Q"] == 55)
        self.assertEqual(selected["sigma_H"], "193/10560")
        self.assertEqual(selected["sigma_E"], "193/5280")
        self.assertEqual(selected["M1_bit_length"], 3065)
        self.assertTrue(certificate["baseline"]["old_endgame_admissible_for_same_delta"])
        self.assertTrue(certificate["baseline"]["optimized_M1_no_larger"])
        self.assertGreater(certificate["baseline"]["M1_bit_length"], 19000)

    def test_decoupled_delta_enlarges_the_proved_range(self) -> None:
        certificate = self.certificates["conditional_n2_delta_1_20"]
        self.assertEqual(certificate["parameters"]["eta"], "1/168")
        self.assertEqual(certificate["endgame"]["gamma"], "169/68")
        self.assertFalse(certificate["baseline"]["old_endgame_admissible_for_same_delta"])
        self.assertIsNone(certificate["baseline"]["constant_if_admissible"])
        self.assertLessEqual(Fraction(certificate["endgame"]["gamma"]), Fraction(5, 2))

    def test_scope_remains_conditional_and_finite(self) -> None:
        for name, certificate in self.certificates.items():
            self.assertTrue(verify(PACKETS[name], certificate))
            self.assertFalse(certificate["scope"]["canonical_module_computed"])
            self.assertFalse(certificate["scope"]["all_height_Bessel_or_polyexponential_constant_computed"])
            self.assertFalse(certificate["scope"]["global_optimum_claimed"])
        n3 = self.certificates["conditional_n3_cofactor"]
        self.assertEqual(n3["endgame"]["cofactor_bound_J_n"], "4")
        self.assertEqual(n3["selected_Q"], 600)

    def test_boundary_and_expression_tampering_rejected(self) -> None:
        name = "conditional_n2_delta_1_24"
        original = self.certificates[name]
        mutations = []
        wrong = deepcopy(original)
        wrong["constant"]["denominator"]["args"][0]["args"][1]["exponent"]["value"] = "1"
        mutations.append(wrong)
        wrong = deepcopy(original)
        wrong["selected_Q"] = 56
        mutations.append(wrong)
        wrong = deepcopy(original)
        row = next(row for row in wrong["candidates"] if row["Q"] == 55)
        row["height_power_threshold"] = str(int(row["height_power_threshold"]) - 1)
        mutations.append(wrong)
        wrong = deepcopy(original)
        wrong["endgame"]["step_threshold_J_eta"] = str(int(wrong["endgame"]["step_threshold_J_eta"]) - 1)
        mutations.append(wrong)
        wrong = deepcopy(original)
        wrong["endgame"]["cofactor_bound_J_n"] = "1"
        mutations.append(wrong)
        for bad in mutations:
            with self.assertRaises(CertificateError):
                verify(PACKETS[name], bad)

    def test_input_validation_and_default_delta(self) -> None:
        packet = deepcopy(PACKETS["conditional_n2_delta_1_24"])
        del packet["parameters"]["delta"]
        p, _ = normalize_input(packet)
        self.assertEqual(p["delta"], Fraction(1, 38))
        for key, value in (("r0", 0.5), ("c1", True), ("epsilon", "__import__('os')"),
                           ("delta", "1/19"), ("eta", 1), ("r", 2)):
            bad = deepcopy(packet)
            bad["parameters"][key] = value
            with self.assertRaises(CertificateError):
                normalize_input(bad)
        bad = deepcopy(packet)
        bad["Q_candidates"] = [0]
        with self.assertRaises(CertificateError):
            normalize_input(bad)


def write_certificates(directory: Path, certificates: dict) -> dict:
    directory.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, packet in PACKETS.items():
        certificate = certificates[name]
        (directory / f"{name}.input.json").write_text(json.dumps(packet, indent=2, sort_keys=True) + "\n")
        (directory / f"{name}.certificate.json").write_text(json.dumps(certificate, indent=2, sort_keys=True) + "\n")
        selected = next(row for row in certificate["candidates"] if row["Q"] == certificate["selected_Q"])
        rows.append({"name": name, "conditional": True, "selected_Q": certificate["selected_Q"],
                     "delta": certificate["parameters"]["delta"], "eta": certificate["parameters"]["eta"],
                     "J_eta": certificate["endgame"]["step_threshold_J_eta"],
                     "cofactor_bound": certificate["endgame"]["cofactor_bound_J_n"],
                     "M1_bit_length": selected["M1_bit_length"],
                     "baseline_M1_bit_length": certificate["baseline"]["M1_bit_length"],
                     "same_delta_baseline_endgame_valid": certificate["baseline"]["old_endgame_admissible_for_same_delta"]})
    summary = {"conditional_numerical_experiments_only": True, "number_of_packets": len(rows), "packets": rows}
    (directory / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-certificates", type=Path)
    args = parser.parse_args()
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(ThresholdTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    if not result.wasSuccessful():
        raise SystemExit(1)
    summary = {"tests": result.testsRun, "all_passed": True, "conditional_numerical_experiments_only": True}
    if args.write_certificates:
        summary.update(write_certificates(args.write_certificates, ThresholdTests.certificates))
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
