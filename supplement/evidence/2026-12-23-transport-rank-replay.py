#!/usr/bin/env python3
"""Direct finite-field ranks of the 24-by-21 matching matrix for all 720 assignments.

Second method for the transport rank counts.  It starts from the parity-check
columns H_t, computes a generator matrix of C_t = ker H_t by elimination, writes the
matching equations  (u_a G)_eta(i) = (v_sigma_i(a) G)_eta(i)  with v_0 = 0, and finds
their ranks by Gaussian elimination over F_q.  It uses no transport operator, no
coordinate y, no determinant and no double coset.

Domain: every t in the regular locus U(F_q) for the fields in FULL, and for the fields
in COMPONENTS every t in U(F_q) with (z-2)(9z-4) = 0.  The histogram is compared with
the one stated in the paper.  If the factorization certificate is present beside this
script, the set of rank-20 assignments is compared with it as well.

Python 3 standard library only.  With --check nothing is written.
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from itertools import permutations
from pathlib import Path

HERE = Path(__file__).resolve()
OUTPUT = HERE.with_suffix(".json")
FACTORIZATION = HERE.with_name(HERE.name.replace("rank-replay.py", "determinant-factorization.json"))
SCHEMA = "transport-rank-replay-v1"

# q: (p, monic modulus without its leading term, constant term first)
FIELDS = {3: (3, (0,)), 5: (5, (0,)), 7: (7, (0,)), 11: (11, (0,)), 13: (13, (0,)), 41: (41, (0,)),
          9: (3, (1, 0)), 25: (5, (3, 0)), 27: (3, (1, 2, 0)), 49: (7, (1, 0))}
FULL = (3, 5, 7, 9, 11, 13, 25, 27)
COMPONENTS = (41, 49)
CYCLES = ((), ((0, 3), (1, 2)), ((2, 3),), ((0, 2), (1, 3)), ((0, 1), (2, 3)), ((0, 2, 1),))


class Field:
    """F_q with elements 0, ..., q-1, the base-p digits being polynomial coefficients."""

    def __init__(self, q):
        self.q = q
        self.p, modulus = FIELDS[q]
        p, e = self.p, len(modulus)
        digits = [tuple(n // p**i % p for i in range(e)) for n in range(q)]
        number = {d: n for n, d in enumerate(digits)}

        def times(a, b):
            c = [0] * (2 * e - 1)
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    c[i + j] += x * y
            for k in range(2 * e - 2, e - 1, -1):
                for i in range(e):
                    c[k - e + i] -= c[k] * modulus[i]
                c[k] = 0
            return number[tuple(x % p for x in c[:e])]

        self.neg = [number[tuple(-x % p for x in d)] for d in digits]
        self.add = [[number[tuple((x + y) % p for x, y in zip(a, b))] for b in digits] for a in digits]
        self.mul = [[times(a, b) for b in digits] for a in digits]
        self.inv = [None] + [row.index(1) if 1 in row else None for row in self.mul[1:]]
        if None in self.inv[1:]:
            raise SystemExit(f"modulus for q={q} is reducible")

    def integer(self, n):
        return n % self.p

    def sub(self, a, b):
        return self.add[a][self.neg[b]]

    def poly(self, coefficients, x):
        """Value of an integer polynomial, highest coefficient first."""
        value = 0
        for c in coefficients:
            value = self.add[self.mul[value][x]][self.integer(c)]
        return value


def eliminate(field, rows):
    """Row reduction; returns the reduced nonzero rows and the pivot columns."""
    rows, reduced, pivots = [list(r) for r in rows], [], []
    add, mul, neg = field.add, field.mul, field.neg
    for row in rows:
        for pivot, other in zip(pivots, reduced):
            c = row[pivot]
            if c:
                m = mul[neg[c]]
                row = [add[x][m[y]] if y else x for x, y in zip(row, other)]
        lead = next((j for j, x in enumerate(row) if x), None)
        if lead is None:
            continue
        m = mul[field.inv[row[lead]]]
        pivots.append(lead)
        reduced.append([m[x] for x in row])
    return reduced, pivots


def generator_matrix(field, h):
    """Three independent words c with sum_n c_n h_n = 0, by back substitution."""
    reduced, pivots = eliminate(field, [[h[n][r] for n in range(6)] for r in range(3)])
    if len(pivots) != 3:
        raise SystemExit("parity-check matrix has rank below three")
    basis = []
    for free in (n for n in range(6) if n not in pivots):
        word = [0] * 6
        word[free] = 1
        # Row i has zeros at the pivots of rows 0..i-1, so solve from the last row up.
        for row, pivot in reversed(list(zip(reduced, pivots))):
            total = 0
            for n, x in enumerate(row):
                if n != pivot:
                    total = field.add[total][field.mul[x][word[n]]]
            word[pivot] = field.neg[total]
        basis.append(word)
    for word in basis:
        for r in range(3):
            total = 0
            for n in range(6):
                total = field.add[total][field.mul[word[n]][h[n][r]]]
            if total:
                raise SystemExit("generator matrix check fails")
    return basis


def copy_permutations():
    result = []
    for data in CYCLES:
        p = list(range(4))
        for cycle in data:
            for i, x in enumerate(cycle):
                p[x] = cycle[(i + 1) % len(cycle)]
        result.append(p)
    return result


SIGMA = copy_permutations()


def matching_matrix(field, g, eta):
    rows = []
    for i in range(6):
        column = [g[r][eta[i]] for r in range(3)]
        minus = [field.neg[x] for x in column]
        for a in range(4):
            row = [0] * 21
            row[3 * a:3 * a + 3] = column
            b = SIGMA[i][a]
            if b:
                row[12 + 3 * (b - 1):15 + 3 * (b - 1)] = minus
            rows.append(row)
    return rows


def classify(field, t):
    """None off the regular locus, otherwise the values of 9z-4 and z-2 and z."""
    b1, b2 = field.poly((1, -1, 1), t), field.poly((1, -3, 1), t)
    g, s = field.poly((1, -4, 7, -4, 1), t), field.poly((1, -1), t)
    if 0 in (t, s, b1, b2, g):
        return None
    a = field.poly((-4, 8, -4, 0), t)
    ratio = field.mul[field.mul[b1][b2]][field.inv[a]]
    z = field.mul[ratio][ratio]
    return field.sub(field.mul[field.integer(9)][z], field.integer(4)), field.sub(z, field.integer(2)), z


def expected(p, first, second):
    """Histogram of ranks stated in the paper at a regular point."""
    if first and second:
        return {21: 720}
    if p == 7:
        return {20: 288, 21: 432}
    return {20: 192, 21: 528} if first == 0 else {20: 96, 21: 624}


def factorization_word():
    if not FACTORIZATION.is_file():
        return None
    return json.loads(FACTORIZATION.read_text(encoding="utf-8"))["drop_factor_word_lexicographic"]


def build():
    word, assignments, output = factorization_word(), list(permutations(range(6))), {}
    if word is None:
        raise SystemExit(f"missing {FACTORIZATION.name}")
    for q in FULL + COMPONENTS:
        field = Field(q)
        rows = {}
        for t in range(q):
            data = classify(field, t)
            if data is None:
                continue
            first, second, z = data
            if q in COMPONENTS and first and second:
                continue
            h = [(0, 1, field.sub(1, t)), (0, 1, field.sub(t, 1)), (1, field.sub(1, t), 0),
                 (1, field.sub(t, 1), 0), (1, 0, field.neg[t]), (1, 0, t)]
            g = generator_matrix(field, h)
            ranks = [len(eliminate(field, matching_matrix(field, g, eta))[1]) for eta in assignments]
            histogram = dict(sorted(Counter(ranks).items()))
            if histogram != expected(field.p, first, second):
                raise SystemExit(f"q={q}, t={t}: unexpected histogram {histogram}")
            # Values of y and of the three factors, only for the comparison with the certificate.
            s = field.sub(t, 1)
            y = field.mul[field.mul[s][s]][field.inv[t]]
            zero = {"1": False, "m": field.poly((3, 8, -3), y) == 0, "p": field.poly((3, -8, -3), y) == 0,
                    "z": field.poly((1, 0, -34, 0, 1), y) == 0}
            if [r == 20 for r in ranks] != [zero[x] for x in word]:
                raise SystemExit(f"q={q}, t={t}: rank-20 set differs from the factorization certificate")
            rows[str(t)] = {"z": z, "ranks": {str(k): v for k, v in histogram.items()},
                            "double_root": t == field.neg[1]}
        output[str(q)] = {"modulus": list(FIELDS[q][1]) if q != field.p else None,
                          "scope": "all regular t" if q in FULL else "regular t with (z-2)(9z-4)=0",
                          "points": rows}
    return {"schema": SCHEMA,
            "conventions": {"elements": "base-p digits are polynomial coefficients, constant term first",
                            "matrix": "24 equations, 21 unknowns, v_0 = 0",
                            "double_root": "t = -1, where t -> z is ramified"},
            "fields": output}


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
