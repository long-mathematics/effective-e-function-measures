"""Independent exact audit of both T-families and the limiting height-100 box.

No imports from the certificate generator. Use common-denominator Taylor sums,
a cumulant recurrence and a direct positive Euler transform for the zeta values.
"""

import itertools
import json
from fractions import Fraction as Q
from math import factorial, lcm
from pathlib import Path

SCALE = 10**85
HEIGHT = 100
GAP = Q(27, 10**6)


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def rational(x):
    return Q(int(x["numerator"]), int(x["denominator"]))


def enclosed(pair, record):
    return rational(record["lower"]) <= pair[0] <= pair[1] <= rational(record["upper"])


def product(a, b):
    endpoints = [x * y for x in a for y in b]
    return min(endpoints), max(endpoints)


def family(T):
    # An even partial sum and the next (odd) one bracket the answer.
    n = 400
    L = lcm(*range(1, n + 1))
    den = factorial(n) * L**5
    power = den
    sums = [0] * 6
    for i in range(1, n + 1):
        power = power * (-T) // i
        for j in range(1, 6):
            sums[j] += power // (i**j)
    E, Z = {}, {}
    for j in range(1, 6):
        upper = Q(sums[j], den)
        E[j] = upper - Q(T ** (n + 1), factorial(n + 1) * (n + 1) ** j), upper
        # Differentiate the formal logarithm, then multiply by its argument.
        lo, hi = -j * E[j][1], -j * E[j][0]
        for i in range(1, j):
            a, b = product(Z[i], E[j - i])
            lo, hi = lo + a, hi + b
        Z[j] = lo, hi
    return E, Z


def zeta(s):
    # d_k = integral of (1-x)^k (-log x)^(s-1)/(s-1)! on (0,1).
    # The exact forward differences below are d_k, hence in [0,1].
    n = 270
    L = lcm(*range(1, n + 1)) ** s
    row = [L // j**s for j in range(1, n + 1)]
    total = 0
    while row:
        require(0 <= row[0] <= L, "Euler transform")
        total = 2 * total + row[0]
        row = [x - y for x, y in itertools.pairwise(row)]
    factor = Q(2 ** (s - 1), 2 ** (s - 1) - 1)
    lo = factor * Q(total, L * 2**n)
    return lo, lo + factor / 2**n


def fixed(pair):
    return int(pair[0] * SCALE // 1), -int(-pair[1] * SCALE // 1)


def minima(a, b):
    """Keep all h0 that could have |L| <= 1. Pure integers give both minima <= 1."""
    al, ah = fixed(a)
    bl, bh = fixed(b)
    records = []
    H = HEIGHT
    for j in range(H + 1):
        for i in range(-H if j else 0, H + 1):
            low = min(i * al, i * ah) + j * bl
            high = max(i * al, i * ah) + j * bh
            # h0*SCALE+high >= -SCALE and h0*SCALE+low <= SCALE
            first = max(-H, -((SCALE + high) // SCALE))
            last = min(H, (SCALE - low) // SCALE)
            for k in range(first, last + 1):
                if i == j == 0 and k <= 0:
                    continue
                x, y = k * SCALE + low, k * SCALE + high
                require(x > 0 or y < 0, "undecided sign")
                small, large = sorted((abs(x), abs(y)))
                weight = max(abs(i), j, abs(k)) ** 5
                records.append(
                    (small, large, small * small * weight, large * large * weight, (k, i, j))
                )
    results = []
    for column, den in ((0, SCALE), (2, SCALE**2)):
        best = min(records, key=lambda r: r[column + 1])
        require(
            best[column + 1] <= den
            and all(r[column] > best[column + 1] for r in records if r != best),
            "minimum not separated",
        )
        results.append((best[-1], (Q(best[column], den), Q(best[column + 1], den))))
    return results


def main():
    data = json.loads(Path(__file__).with_name("polyexponential_family_results.json").read_text())
    require([r["T"] for r in data["parameters"]] == [1, 2, 4, 8, 16, 32, 64], "parameter coverage")
    limiting = zeta(3), zeta(5)
    for row in data["parameters"]:
        T = row["T"]
        E, Z = family(T)
        for values, key, prefix in [(E, "raw", "E"), (Z, "normalized", "Z")]:
            for j in (3, 5):
                require(enclosed(values[j], row[key + "_values"][prefix + str(j)]), (T, key, j))
            scan = row[key + "_scan"]
            require(scan["height_bound"] == HEIGHT, (T, key))
            (v, _), (w, _) = minima(values[3], values[5])
            require(
                list(v) == scan["minimum_absolute"]["h"] and list(w) == scan["minimum_scaled"]["h"],
                (T, key, v, w),
            )
            for h, field, interval in (
                (v, "minimum_absolute", "interval"),
                (w, "minimum_scaled", "squared_interval"),
            ):
                lo = hi = Q(h[0])
                for coeff, j in zip(h[1:], (3, 5), strict=True):
                    x, y = product((coeff, coeff), values[j])
                    lo, hi = lo + x, hi + y
                bounds = sorted((abs(lo), abs(hi)))
                if field == "minimum_scaled":
                    bounds = [a * a * max(map(abs, h)) ** 5 for a in bounds]
                require(enclosed(bounds, scan[field][interval]), (T, key, field))
        err = sum(
            max(abs(x - y) for x in Z[j] for y in target)
            for j, target in zip((3, 5), limiting, strict=True)
        )
        require(err <= rational(row["normalized_zeta_transfer"]["pair_tail_upper_bound"]), T)
    (vector, (lower, upper)), (scaled, _) = minima(*limiting)
    require(lower > GAP and vector == (5, -24, 23) and scaled == (-1, 0, 1), "limiting box")
    require(
        27307532754543 < 10**18 * lower <= 10**18 * upper < 27307532754544,
        "limiting minimum enclosure",
    )
    print("14 raw/normalized scans matched. Direct zeta box passed, H <= 100.")
    print("Unique minimizers up to sign (absolute, scaled):", vector, scaled)


if __name__ == "__main__":
    main()
