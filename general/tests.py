"""Regression checks for the general input, chart, transfer and cubic paths."""

import json
import unittest
from fractions import Fraction
from itertools import islice
from math import comb, factorial
from pathlib import Path

import sympy as sp

from examples.apery_cubic import apery_numbers, enclosure, finite_certificate
from general.canonical import linear_bound, minor_bounds
from general.field import (
    characteristic_polynomial,
    multiplication_generator,
)
from general.holonomic import coefficients, euler_presentation, order_cap
from general.measure import circuit, compute
from general.selection import chart, maximize
from general.systems import (
    System,
    generated_system,
    graph_cap,
    lattice,
    output_coordinates,
    scalar_system,
)
from general.transfer import canonical_result, field_system
from multiplicity.constant import Z as z
from quantitative.threshold import verify

REPO = Path(__file__).resolve().parents[1]
EXP = {"operator": [[-1], [1]], "initial": [1], "C": 1, "D": 1}
ONE = {"operator": [[0], [1]], "initial": [1], "C": 1, "D": 1}
CUBIC = json.loads((REPO / "examples/apery_cubic.input.json").read_text())


class Arithmetic(unittest.TestCase):
    def test_nonminimal_input(self):
        # (1+z)exp(z) comes with a spurious finite singularity at -1.
        f = {"operator": [[-2, -1], [1, 1]], "initial": [1]}
        rule = euler_presentation(f)
        for n in range(11):
            co = lambda k: sp.Rational(k + 1, factorial(k))
            self.assertEqual(
                n ** len(rule) * co(n),
                sum(
                    c * (n - p) ** k * co(n - p)
                    for k, v in enumerate(rule)
                    for (p,), c in sp.Poly(v, z).terms()
                    if p <= n
                ),
            )

    def test_scalar_free_jets(self):
        with self.assertRaises(ValueError):
            next(coefficients([-1, z], []))
        with self.assertRaises(ValueError):
            list(islice(coefficients([sp.S.Zero, sp.S.One], [sp.S.One, sp.S.One]), 2))
        self.assertEqual(order_cap(sp.zeros(1), sp.Matrix([[z**8]])), 8)

    def test_saturation(self):
        p = sp.Matrix([[z, 0], [1, z], [0, 1]])
        b, r = lattice(p * sp.diag(z - 1, z))
        self.assertEqual(r, 2)
        self.assertFalse(b.det().has(z))
        self.assertEqual((b.inv() * p)[r:, :], sp.zeros(1, 2))

    def test_value_vs_functional_coordinates(self):
        # A coordinate z*exp(z) has the same value at 1 as exp(z).
        a = sp.Matrix([[1, 0], [1, 1]])
        s = System(
            a,
            lambda n: sp.Matrix(
                [sp.Rational(1, factorial(n)), sp.Rational(n, factorial(n))]
            ),
        )
        r = output_coordinates(s, sp.eye(2))
        self.assertEqual(r.rank(), 1)
        self.assertEqual(r[0, :], r[1, :])

    def test_ordinary_germ(self):
        sys = generated_system(sp.Matrix([[1 / z]]), sp.Matrix([1]))
        self.assertEqual([sys.jet(n)[0] for n in range(5)], [1, 1, 0, 0, 0])

    def test_analytic_minor(self):
        sys, _ = scalar_system([EXP])
        v = sp.symbols("v:2")
        order, lower = minor_bounds(v[1] - 1, v, sys, 1, 1)
        self.assertEqual(order, 1)
        # Taylor through degree 3 gives e - 1 > 5/3 independently.
        self.assertTrue(0 < lower < sp.Rational(5, 3))

    def test_nonconstant_graph(self):
        a = sp.diag(-1 / z, 0)
        self.assertGreaterEqual(graph_cap(a), 1)
        params, c, _d, conditions = chart(a, 1, (1,), 1)
        # The invariant line (z,1) has denominator 1 and numerator 1+(z-1).
        sub = dict(zip(params, [0, 1, 1]))
        self.assertEqual(c.subs(sub), sp.Matrix([z, 1]))
        self.assertTrue(all(sp.simplify(s.subs(sub)) == 0 for s in conditions))

    def test_proper_slope_module(self):
        sys = System(sp.zeros(1), lambda n: sp.Matrix([int(n == 0)]))
        selected, e = maximize(
            sys, sp.diag(0, 1, 2), sp.Matrix([[1, 0, 1], [0, 1, 0]]), sp.symbols("f0:1")
        )
        self.assertEqual(e, 1)
        self.assertEqual(selected * selected.T, sp.diag(1, 0, 1))

    def test_dependent_tuple_and_endgame(self):
        s, rows = scalar_system([EXP, EXP])
        b = linear_bound(s, rows, 1, 1, Fraction(1))
        self.assertEqual(b["rank"], 2)
        self.assertEqual(b["coordinates"][1], b["coordinates"][2])
        m = b["module"]
        self.assertEqual((m["module_rank"], m["remainder_rank"]), (2, 1))
        self.assertTrue(verify(m["packet"], m["numerical_certificate"]))

    def test_polynomial_mode(self):
        a = canonical_result(
            {"kind": "polynomial", "degree": 1, "functions": [EXP], "epsilon": 1}
        )
        self.assertEqual(a["height_exponent"], "2")
        a = canonical_result(
            {"kind": "polynomial", "degree": 0, "functions": [EXP], "epsilon": "1/7"}
        )
        self.assertEqual(a["rank"], 1)

    def test_rational_root_factor(self):
        zero = {**ONE, "initial": [0]}
        minus_two = {**ONE, "initial": [-2], "C": 2}
        a = canonical_result(
            {"kind": "roots", "functions": [minus_two, zero], "epsilon": "1/2"}
        )
        self.assertEqual((a["coefficient_rank"], a["residual_degree"]), (1, 0))
        self.assertEqual(a["rational_gcd"], "X**2 - 2")
        self.assertEqual(a["constant"]["denominator"]["args"][-1]["value"], "8")

    def test_residual_root_transfer(self):
        # The polynomial X-e has trivial rational gcd and a transcendental real root.
        negative_exp = {**EXP, "initial": [-1]}
        a = canonical_result(
            {"kind": "roots", "functions": [negative_exp], "epsilon": 1}
        )
        self.assertEqual((a["coefficient_rank"], a["residual_degree"]), (2, 1))
        self.assertEqual((a["rational_gcd"], a["height_exponent"]), ("1", "3"))
        self.assertTrue(
            verify(a["module"]["packet"], a["module"]["numerical_certificate"])
        )

    def test_nonrational_coefficients(self):
        # F(z)=sqrt(2)*z, alpha=sqrt(2)/2, F(alpha)=1, counted twice.
        f = {
            "operator": [[0], [0], [1]],
            "initial": [0, [0, 1]],
            "modulus": [-2, 0, 1],
            "argument": [0, "1/2"],
            "C": 2,
            "D": 1,
        }
        a = canonical_result(
            {"kind": "algebraic_argument", "function": f, "epsilon": 1}
        )
        self.assertEqual(a["rational_gcd"], "X**2 - 2*X + 1")
        c = compute({"kind": "algebraic_argument", "function": f, "epsilon": 1})
        self.assertGreaterEqual(c["input_summary"]["simultaneous_denominator_bound"], 2)

    def test_field_operator_and_rescaling(self):
        # F'=sqrt(2)*F and alpha=sqrt(2)/2. The norm polynomial is (X-exp(z))^2.
        f = {
            "operator": [[[0, -1]], [1]],
            "initial": [1],
            "modulus": [-2, 0, 1],
            "argument": [0, "1/2"],
            "C": 2,
            "D": 1,
        }
        sys, rows, _, _ = field_system(f)
        for n in range(8):
            expected = [
                int(n == 0),
                sp.Rational(2**n, factorial(n)),
                sp.Rational(-2, factorial(n)),
            ]
            self.assertEqual(list(rows * sys.jet(n)), expected)

    def test_input_rejection(self):
        with self.assertRaises(ValueError):
            compute({**CUBIC, "epsilon": 0})
        with self.assertRaises(ValueError):
            compute({**CUBIC, "function": {**CUBIC["function"], "argument": 0}})
        with self.assertRaises(ValueError):
            multiplication_generator([-1, 0, 1])

    def test_apery_characteristic(self):
        g = multiplication_generator([-2, 0, 0, 1])[1]
        a, b, c = sp.symbols("a0:3")
        self.assertEqual(
            characteristic_polynomial(g),
            [
                1,
                -3 * a,
                3 * a * a - 6 * b * c,
                -(a**3) + 6 * a * b * c - 2 * b**3 - 4 * c**3,
            ],
        )
        self.assertEqual(g**3, 2 * sp.eye(3))
        # Independent Faddeev/Newton check via traces.
        u = a * sp.eye(3) + b * g + c * g**2
        s = [(u**i).trace() for i in (1, 2, 3)]
        self.assertEqual(
            sp.expand((s[0] ** 3 - 3 * s[0] * s[1] + 2 * s[2]) / 6),
            -characteristic_polynomial(g)[-1],
        )

    def test_apery_ode_and_coarse_constant(self):
        raw = CUBIC["function"]
        nums = list(apery_numbers(22))
        self.assertEqual(
            nums,
            [
                sum(comb(n, k) ** 2 * comb(n + k, k) ** 2 for k in range(n + 1))
                for n in range(23)
            ],
        )
        op = [
            sum(sp.Integer(c) * z**j for j, c in enumerate(p)) for p in raw["operator"]
        ]
        got = list(islice(coefficients(op, [sp.S.One]), 23))
        self.assertEqual([c * factorial(n) for n, c in enumerate(got)], nums)
        a = compute(CUBIC)
        self.assertEqual(
            a, json.loads((REPO / "examples/apery_cubic_results.json").read_text())
        )
        self.assertEqual(a["constant"], circuit(65536))
        self.assertEqual(a["unconditional_rank_upper_exponent"], "13")
        self.assertEqual(compute({**CUBIC, "epsilon": "1/100000"})["seed"], 100000)

    def test_apery_continued_fractions(self):
        a = finite_certificate(10**100)
        self.assertEqual(
            a,
            json.loads((REPO / "examples/apery_cubic_finite_results.json").read_text()),
        )
        c = Fraction(a["strict_lower_constant"])
        lo, hi, _ = enclosure(30)
        for q in range(1, 1001):
            p = (q * lo).__floor__()
            self.assertGreater(
                min(lo - Fraction(p, q), Fraction(p + 1, q) - hi) * q**12, c
            )
        self.assertLess(hi - lo, Fraction(1, 10**30))


if __name__ == "__main__":
    unittest.main()
