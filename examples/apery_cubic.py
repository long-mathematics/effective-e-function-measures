"""Exact arithmetic for the Apéry E-function at the real cube root of two."""

from __future__ import annotations

import argparse
import json
from fractions import Fraction as F
from math import factorial


def apery_numbers(order):
    a, b = 1, 5
    yield a
    for n in range(1, order + 1):
        yield b
        v, rem = divmod(
            (34 * n**3 + 51 * n * n + 27 * n + 5) * b - n**3 * a, (n + 1) ** 3
        )
        if rem:
            raise ArithmeticError("Nonintegral Apéry recurrence step")
        a, b = b, v


def cube_floor(n):
    """Return the nonnegative integer cube root rounded down."""
    lo, hi = 0, 1 << ((n.bit_length() + 2) // 3)
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if mid**3 <= n:
            lo = mid
        else:
            hi = mid
    return hi if hi**3 == n else lo


def enclosure(digits):
    if digits < 1:
        raise ValueError("digits must be positive")
    scale = 10 ** (digits + 30)
    l = cube_floor(2 * scale**3)
    al, au = F(l, scale), F(l + 1, scale)
    # A_n <= 34^n from positivity and the recurrence. 34 * cbrt(2) < 46.
    n, term = 0, F(1)
    while n < 92 or 2 * term >= F(1, scale):
        n += 1
        term *= F(46, n)
    # P(z) evaluated in Q[X]/(X^3-2), with a single denominator n!.
    den = factorial(n)
    weight = den
    sums = [0, 0, 0]
    for j, a in enumerate(apery_numbers(n)):
        sums[j % 3] += a * (1 << (j // 3)) * weight
        if j < n:
            weight //= j + 1

    def value(x):
        a, b, c = sums
        return (a + x * (b + x * c)) / den

    return value(al), value(au) + 2 * term, n


def finite_certificate(max_q, places=12):
    if max_q < 1 or places < 1:
        raise ValueError("max_q and places must be positive")
    digits = max(30, 2 * len(str(max_q)) + places + 10)
    lo, hi, terms = enclosure(digits)
    scale = 10**digits
    lo, hi = F((lo * scale).__floor__(), scale), F((hi * scale).__ceil__(), scale)
    nearest = (lo + F(1, 2)).__floor__()
    if (hi + F(1, 2)).__floor__() != nearest:
        raise ArithmeticError("Unresolved nearest integer")

    def distance(p, q):
        return max(F(0), lo - F(p, q), F(p, q) - hi)

    c = F((distance(nearest, 1) * 10**places).__floor__(), 10**places)
    if not 0 < c < F(1, 2):
        raise ArithmeticError("Insufficient precision for the height-one bound")
    x, y = lo, hi
    a0, a1, b0, b1 = 0, 1, 1, 0
    checked = 0
    while True:
        k = x.__floor__()
        if k != y.__floor__():
            raise ArithmeticError(
                "Enclosure endpoints disagree before denominator cutoff"
            )
        p, q = k * a1 + a0, k * b1 + b0
        if q > max_q:
            break
        if distance(p, q) * q**12 <= c:
            raise ArithmeticError(f"Proposed finite constant fails at {p}/{q}")
        checked += 1
        a0, a1, b0, b1 = a1, p, b1, q
        if x == k:
            raise ArithmeticError("Increase the working precision")
        x, y = 1 / (y - k), 1 / (x - k)
    return {
        "q_max": str(max_q),
        "strict_lower_constant": str(c),
        "denominator_exponent": 12,
        "nearest_integer": str(nearest),
        "lower_decimal_integer": str((lo * scale).__floor__()),
        "upper_decimal_integer": str((hi * scale).__ceil__()),
        "decimal_places": digits,
        "taylor_order": terms,
        "convergents_checked": checked,
        "first_denominator_above_cutoff": str(q),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-q", type=int, default=10**100)
    args = parser.parse_args()
    print(json.dumps(finite_certificate(args.max_q), indent=2))
