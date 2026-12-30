#!/usr/bin/env python3
"""Exact factorization of the 720 transport determinants over Z[y], with orbits.

Put y = (t-1)^2/t.  Up to column scaling, C_t = ker H_t has the generator matrix
with columns (2y,y+1,y-1), (2y,y-1,y+1), (1,1,1), e1, e2, e3.  For a coordinate
assignment eta in S_6 let Q_eta express g_eta(1..3) in the basis g_eta(4..6), and

    T_eta = ( (Q_eta)[i,k] (rho_i - rho_{3+k}) ),   0 <= i, k < 3.

By Cramer's rule Q_eta = m_eta / piv_eta with 3-by-3 minors, so
det T_eta = det P_eta / piv_eta^9 with P_eta = ( m_eta[i,k] (rho_i - rho_{3+k}) ).
The script certifies the factorization of every det P_eta as an identity in Z[y]
by comparing both sides at more integers than the degree bound.  It uses only the
Python 3 standard library.  With --check it regenerates the certificate in memory
and compares it with the tracked file.
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path

HERE = Path(__file__).resolve()
OUTPUT = HERE.with_suffix(".json")
SCHEMA = "transport-determinant-factorization-v1"

# Copy permutations (1, (03)(12), (23), (02)(13), (01)(23), (021)) as images.
SIGMA = ((0, 1, 2, 3), (3, 2, 1, 0), (0, 1, 3, 2), (2, 3, 0, 1), (1, 0, 3, 2), (2, 0, 1, 3))

# The minors below have degree at most 3, so the 9-by-9 determinant has degree at most 27.
DEGREE_BOUND = 27
POINTS = tuple(y for y in range(-20, 21) if y not in (-3, -1, 0, 1, 3))
assert len(POINTS) > DEGREE_BOUND + 1

FACTORS = {
    "y": lambda y: y,
    "y-1": lambda y: y - 1,
    "y+1": lambda y: y + 1,
    "y^2+1": lambda y: y * y + 1,
    "f-": lambda y: 3 * y * y + 8 * y - 3,
    "f+": lambda y: 3 * y * y - 8 * y - 3,
    "f0": lambda y: y**4 - 34 * y * y + 1,
}
DEGREES = {"y": 1, "y-1": 1, "y+1": 1, "y^2+1": 2, "f-": 2, "f+": 2, "f0": 4}
UNITS = ("y", "y-1", "y+1", "y^2+1")
DROPS = ("f-", "f+", "f0")


def generator(y):
    """Columns g_1, ..., g_6; the t-dependent generator of C_t is this one up to column scaling."""
    return ((2 * y, y + 1, y - 1), (2 * y, y - 1, y + 1), (1, 1, 1), (1, 0, 0), (0, 1, 0), (0, 0, 1))


def check_pencil():
    """Identities linking y = (t-1)^2/t to H_t, A, B, G and z, checked beyond their degrees in t."""
    for t in range(2, 40):
        h = ((0, 1, 1 - t), (0, 1, t - 1), (1, 1 - t, 0), (1, t - 1, 0), (1, 0, -t), (1, 0, t))
        # t * g_i(y(t)) for i = 1, 2 and g_i(y(t)) otherwise, times the scalars c_i, spans ker H_t.
        u = (t - 1) ** 2
        g = ((2 * u, u + t, u - t), (2 * u, u - t, u + t), (1, 1, 1), (1, 0, 0), (0, 1, 0), (0, 0, 1))
        c = (1, 1, 2 * (t - 1), -2 * (t - 1), -2 * (t - 1), -2 * (t - 1))
        a, b, tt = -4 * t * u, (t * t - t + 1) * (t * t - 3 * t + 1), t * t
        holds = [
            all(sum(c[n] * g[n][i] * h[n][j] for n in range(6)) == 0 for i in range(3) for j in range(3)),
            (tt - t + 1, tt - 3 * t + 1) == (u + t, u - t),
            tt * tt - 4 * t * tt + 7 * tt - 4 * t + 1 == u * u + tt,
            3 * b - 2 * a == 3 * u * u + 8 * u * t - 3 * tt,
            3 * b + 2 * a == 3 * u * u - 8 * u * t - 3 * tt,
            b * b - 2 * a * a == u**4 - 34 * u * u * tt + tt * tt,
        ]
        if not all(holds):
            raise SystemExit("pencil identity fails")


def det3(u, v, w):
    return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


def determinant(matrix):
    """Fraction-free (Bareiss) determinant over Z."""
    m, sign, previous = [list(row) for row in matrix], 1, 1
    for k in range(len(m) - 1):
        pivot = next((i for i in range(k, len(m)) if m[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            m[k], m[pivot], sign = m[pivot], m[k], -sign
        for i in range(k + 1, len(m)):
            for j in range(k + 1, len(m)):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // previous
        previous = m[k][k]
    return sign * m[-1][-1]


def action(p):
    """Matrix of e_j -> e_p(j) on k^4/k(1,1,1,1), in the basis e_1, e_2, e_3."""
    m = [[0] * 3 for _ in range(3)]
    for j in (1, 2, 3):
        if p[j]:
            m[p[j] - 1][j - 1] = 1
        else:
            for r in range(3):
                m[r][j - 1] = -1
    return m


RHO = tuple(action(p) for p in SIGMA)
DIFFERENCE = {(i, k): [[RHO[i][r][s] - RHO[3 + k][r][s] for s in range(3)] for r in range(3)]
              for i in range(3) for k in range(3)}


def operator(columns, eta):
    g = [columns[j] for j in eta]
    basis = g[3:]
    m = [[0] * 9 for _ in range(9)]
    for i in range(3):
        for k in range(3):
            replaced = list(basis)
            replaced[k] = g[i]
            minor = det3(*replaced)
            for r in range(3):
                for s in range(3):
                    m[3 * i + r][3 * k + s] = minor * DIFFERENCE[i, k][r][s]
    return m, det3(*basis)


def valuation(n, p):
    if n == 0:
        raise SystemExit("unexpected zero value")
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def factor_values(values, factors, bound):
    """Exponents and constant with value(y) = c * 2^e * prod factor(y)^m at all POINTS.

    The exponent of a factor is read from a value at which that factor has a prime
    not dividing 2 or any other factor; the resulting identity is then checked at
    every point, and the degree bound turns it into an identity in Z[y].
    """
    exponents = {}
    for name in factors:
        exponents[name] = PROBE[name] and valuation(values[PROBE[name][0]], PROBE[name][1])
    if sum(DEGREES[n] * e for n, e in exponents.items()) > bound:
        raise SystemExit("degree bound exceeded")
    constants = set()
    for y, value in values.items():
        product = 1
        for name, e in exponents.items():
            product *= FACTORS[name](y) ** e
        quotient, remainder = divmod(value, product)
        if remainder:
            raise SystemExit("factorization fails")
        constants.add(quotient)
    if len(constants) != 1:
        raise SystemExit("factorization is not constant times the listed factors")
    constant = constants.pop()
    power = valuation(abs(constant), 2)
    if abs(constant) != 2**power:
        raise SystemExit("constant is not a power of two up to sign")
    return {"sign": 1 if constant > 0 else -1, "two": power,
            **{n: e for n, e in exponents.items() if e}}


def make_probes():
    """For each factor, a point and an odd prime exactly dividing it and nothing else."""
    probes = {}
    for name, f in FACTORS.items():
        for y in POINTS:
            n = abs(f(y))
            p = 3
            while p * p <= n and n % p:
                p += 2
            p = p if p * p <= n else n
            if p < 3 or p % 2 == 0 or n % (p * p) == 0:
                continue
            if all(g(y) % p for other, g in FACTORS.items() if other != name):
                probes[name] = (y, p)
                break
        else:
            raise SystemExit(f"no probe for {name}")
    return probes


PROBE = make_probes()


def compose(p, q):
    return tuple(p[x] for x in q)


def inverse(p):
    r = [0] * len(p)
    for i, x in enumerate(p):
        r[x] = i
    return tuple(r)


def cycles(*data):
    p = list(range(6))
    for cycle in data:
        for i, x in enumerate(cycle):
            p[x - 1] = cycle[(i + 1) % len(cycle)] - 1
    return tuple(p)


def closure(generators):
    group = frontier = {tuple(range(6))}
    while frontier:
        frontier = {compose(g, x) for g in generators for x in frontier} - group
        group = group | frontier
    return group


# Coordinate permutations with a linear map M of V^* (images of e_1, e_2, e_3) and a
# substitution y -> s y^r such that M g_i(s y^r) is a scalar multiple of g_perm(i)(y).
ALL = (1, 1, 1)
COORDINATE_SYMMETRIES = (
    (cycles((1, 2)), ((1, 0, 0), (0, 1, 0), (0, 0, 1)), -1, 1),
    (cycles((1, 2), (5, 6)), ((1, 0, 0), (0, 0, 1), (0, 1, 0)), 1, 1),
    (cycles((1, 2), (3, 4)), (ALL, (0, -1, 0), (0, 0, -1)), 1, 1),
    (cycles((3, 5), (4, 6)), ((0, 0, -1), ALL, (-1, 0, 0)), 1, -1),
)
LEFT = closure([entry[0] for entry in COORDINATE_SYMMETRIES])

# Colour permutations kappa and copy permutations alpha with
# sigma_kappa(i) = alpha sigma_i^(-1) alpha.
COLOUR_SYMMETRIES = (((0, 3, 2, 1, 4, 5), (1, 0, 2, 3)), ((4, 1, 2, 3, 0, 5), (2, 3, 1, 0)))
RIGHT = closure([entry[0] for entry in COLOUR_SYMMETRIES])

REPRESENTATIVES = (
    "156234", "156342", "561234", "516324", "516432", "561423", "156324", "312546", "315642",
    "123564", "561342", "132456", "516234", "354612", "135426", "315246", "351642",
)


def check_symmetries():
    for permutation, images, s, r in COORDINATE_SYMMETRIES:
        for y in POINTS:
            source, target = generator(s * Fraction(y) ** r), generator(y)
            for i in range(6):
                u = [sum(source[i][j] * images[j][n] for j in range(3)) for n in range(3)]
                v = target[permutation[i]]
                if any(u[m] * v[n] != u[n] * v[m] for m in range(3) for n in range(3)) or not any(u):
                    raise SystemExit("coordinate symmetry fails")
    for kappa, alpha in COLOUR_SYMMETRIES:
        for i in range(6):
            if SIGMA[kappa[i]] != compose(alpha, compose(inverse(SIGMA[i]), alpha)):
                raise SystemExit("colour symmetry fails")


def one_based(p):
    return "".join(str(x + 1) for x in p)


def build():
    check_pencil()
    check_symmetries()
    pivots = {}
    for triple in combinations(range(6), 3):
        values = {y: det3(*(generator(y)[j] for j in triple)) for y in POINTS}
        pivots["".join(str(j + 1) for j in triple)] = factor_values(values, UNITS, 3)

    raw, cache = {}, {}
    columns = {y: generator(y) for y in POINTS}
    for eta in permutations(range(6)):
        values = {y: determinant(operator(columns[y], eta)[0]) for y in POINTS}
        key = tuple(values.values())
        if key not in cache:
            cache[key] = factor_values(values, tuple(FACTORS), DEGREE_BOUND)
        raw[eta] = cache[key]

    def drop(eta):
        present = [n for n in DROPS if raw[eta].get(n)]
        if len(present) > 1 or any(raw[eta][n] != 1 for n in present):
            raise SystemExit("more than one rank-drop factor")
        return present[0] if present else "1"

    def reduced(eta):
        """Factorization of det T_eta = det(P_eta)/piv_eta^9."""
        triple = sorted(eta[3:])
        pivot = pivots["".join(str(j + 1) for j in triple)]
        order = [triple.index(x) for x in eta[3:]]
        parity = (-1) ** sum(a > b for a, b in combinations(order, 2))
        out = Counter({n: e for n, e in raw[eta].items() if n != "sign"})
        out.subtract({n: 9 * e for n, e in pivot.items() if n != "sign"})
        return {"sign": raw[eta]["sign"] * pivot["sign"] * parity, **{n: e for n, e in sorted(out.items()) if e}}

    seen, orbits = set(), []
    for name in REPRESENTATIVES:
        eta = tuple(int(x) - 1 for x in name)
        orbit = {compose(g, compose(eta, k)) for g in LEFT for k in RIGHT}
        if seen & orbit:
            raise SystemExit("two representatives lie in one orbit")
        seen |= orbit
        orbits.append({"representative": name, "size": len(orbit),
                       "drop_factors": dict(sorted(Counter(map(drop, orbit)).items())),
                       "det_T": reduced(eta)})
    if len(seen) != 720:
        raise SystemExit("orbits do not cover S_6")

    return {
        "schema": SCHEMA,
        "conventions": {
            "assignments": "eta as the word eta(1)...eta(6); colour i uses the covector g_eta(i)",
            "drop_factors": "f- = 3y^2+8y-3 = (3B-2A)/t^2, f+ = 3y^2-8y-3 = (3B+2A)/t^2, f0 = y^4-34y^2+1 = (B^2-2A^2)/t^4",
            "letters": "1: no drop factor, m: f-, p: f+, z: f0",
            "factorizations": "sign * 2^two * product of the named factors to the given powers",
            "degree_bound": DEGREE_BOUND, "evaluation_points": [POINTS[0], POINTS[-1], len(POINTS)],
        },
        "pivot_minors": pivots,
        "drop_factor_histogram": dict(sorted(Counter(map(drop, raw)).items())),
        "drop_factor_word_lexicographic": "".join("1mpz"[("1", *DROPS).index(drop(e))] for e in raw),
        "left_group_order": len(LEFT),
        "right_group_order": len(RIGHT),
        "orbits": orbits,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    text = json.dumps(build(), indent=1, sort_keys=True) + "\n"
    if arguments.check:
        if OUTPUT.read_text(encoding="utf-8") != text:
            raise SystemExit(f"certificate mismatch: {OUTPUT.name}")
        print(f"checked {OUTPUT.name}")
    else:
        OUTPUT.write_text(text, encoding="utf-8")
        print(f"wrote {OUTPUT.name}")


if __name__ == "__main__":
    main()
