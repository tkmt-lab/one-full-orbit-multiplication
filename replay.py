"""Replay JSON witnesses without importing the generator or its field tables.

Uses coefficient convolution, counts full orbits by point permutations,
and checks both cubic classifications and the full square test independently.
"""

import argparse
from itertools import combinations, product
from math import gcd
import json
from pathlib import Path


def check(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def same(left, right, label):
    # In Python a JSON boolean can otherwise compare equal to a field index.
    check(json.dumps(left, sort_keys=True) == json.dumps(right, sort_keys=True), label)


class Arithmetic:
    """Base-field polynomials of degree at most one, encoded low coefficient first."""

    def __init__(self, q):
        self.q = q
        self.p = {4: 2, 25: 5}.get(q, q)

    def scalar(self, x):
        return type(x) is int and 0 <= x < self.q

    def add(self, *xs):
        p = self.p
        return sum(x % p for x in xs) % p + p*(sum(x // p for x in xs) % p)

    def times(self, *xs):
        p = self.p
        a = [1]
        for x in xs:
            # Convolve first, then reduce by the monic defining polynomial.
            out = [0] * (len(a) + 1)
            for i, c in enumerate(a):
                out[i] += c * (x % p)
                out[i+1] += c * (x // p)
            a = out
        if self.q == p:
            return a[0] % p
        modulus = [1, 1, 1] if self.q == 4 else [-2, 0, 1]
        while len(a) > 2:
            leading = a.pop()
            for i in (0, 1):
                a[len(a)-2+i] -= leading * modulus[i]
        return a[0] % p + (p * (a[1] % p) if len(a) > 1 else 0)

    def canonical(self, f):
        c = next((x for x in f if x), None)
        check(c is not None, "zero measurement")
        inverse = next(x for x in range(1, self.q) if self.times(c, x) == 1)
        return tuple(self.times(x, inverse) for x in f)


def check_formula(row, parameters, orbit_lengths=None):
    q, n, d = parameters
    same([row["q"], row["degree"], row["d"]], parameters, "field or degree")
    ar = Arithmetic(q)
    forms, weights = row["forms"], row["weights"]
    check(len(forms) == len(weights), "number of weights")
    for v in forms + weights:
        check(len(v) == n and all(ar.scalar(x) for x in v), "invalid coordinates")

    # Multiply a monomial repeatedly by u using u^n=d. This gives the
    # basis images u^(qi) without computing a primitive root first.
    powers = [(0, 1)]
    for _ in range(q*n):
        i, x = powers[-1]
        powers.append((i+1, x) if i+1 < n else (0, ar.times(d, x)))
    eigenvalue = powers[q][1]
    check(powers[q][0] == 1 and
          len({ar.times(*([eigenvalue]*i)) for i in range(n)}) == n, "extension degree")
    unvisited = {ar.canonical(f) for f in forms}
    check(len(unvisited) == len(forms), "duplicate point")
    lengths = []
    while unvisited:
        start = f = min(unvisited)
        size = 0
        while True:
            check(f in unvisited, "missing conjugate")
            unvisited.remove(f)
            g = [ar.times(f[j], c) for j, c in (powers[q*i] for i in range(n))]
            f = ar.canonical(g)
            size += 1
            if f == start:
                break
        lengths.append(size)
    check(lengths.count(n) == 1, "full orbit count")
    if orbit_lengths is not None:
        same(sorted(lengths), orbit_lengths, "orbit partition")
        same(row["cost"], sum(lengths), "claimed cost")
        same(row["coefficients"], n**3, "coefficient count")
    for i, j, k in product(range(n), repeat=3):
        power, coefficient = powers[i+j]
        expected = coefficient if k == power else 0
        actual = ar.add(*(ar.times(f[i], f[j], w[k])
                          for f, w in zip(forms, weights, strict=True)))
        check(actual == expected, f"decoder mismatch at {(q, n, i, j, k)}")


def check_degree(data):
    examples = [(3, 2, 2), (4, 3, 2), (7, 6, 3)]
    for example, par in zip(data["examples"], examples, strict=True):
        check_formula(example, par)
    # Compare products at equal integer sums after lifting the smaller
    # sum by one period. This avoids division and a dictionary of C_s.
    for row, (q, n) in zip(data["exclusions"], [(5, 4), (11, 5)], strict=True):
        pairs = [(i, j) for i, j in combinations(range(n), 2) if gcd(j-i, n) == 1]
        equalities = [(i, j, k, l) for i, j in pairs for k, l in pairs
                      if (i, j) != (k, l) and i+j <= k+l and (k+l-i-j) % n == 0]
        count = 0
        for rest in product(range(1, q), repeat=n-1):
            a = (1,) + rest
            count += 1
            check(any(((2 if i+j < k+l else 1)*a[i]*a[j]-a[k]*a[l]) % q
                      for i, j, k, l in equalities), "unexpected full orbit")
        same(row, {"q": q, "degree": n, "d": 2, "tested": count, "valid": 0},
             "exclusion counts")


def check_sextic(data):
    for row, (q, d, h, beta, gamma) in zip(
            data["examples"], [(7, 3, 3, 2, 1), (13, 6, 2, 3, 5), (25, 7, 7, 21, 6)],
            strict=True):
        same([row["h"], row["beta"], row["gamma"]], [h, beta, gamma], "sextic parameters")
        check_formula(row, (q, 6, d), ([1] if q == 7 else []) + [2, 2, 3, 6])

    # Over F7 use all choices of the original y,z,h. Evaluate each
    # diagonal directly, without the simplified formula in A,B,C.
    def div(a, b):
        return a * pow(b, -1, 7) % 7

    entries = {}
    for y, z, h in product(range(1, 7), repeat=3):
        a, b, c = div(z**3, 3), div((y*z)**2, 3), div(h**3, 3)
        full = [1, y, z, y*z, div(3, z), y*z*z]
        short = [0, 1, 0, h, 0, h*h]
        lam = {0: 1, 2: div(1, z), 4: div(z, 3)}
        mu = {0: div(3*(1-b), h*h), 2: div(3*(1-b), h**3), 4: div(1-b, h)}
        residual = [(1 if i < 3 else 3) - full[i]**2 * lam[2*i % 6]
                    - short[i]**2 * mu[2*i % 6] for i in range(6)]
        check(residual[0] % 7 == residual[3] % 7 == 0, "diagonal mismatch")
        ratios = [div(residual[i+3], residual[i]) if residual[i] % 7 else None
                  for i in (1, 2)]
        check(any(r not in (1, 2, 4) for r in ratios), "square obstruction")
        same(entries.setdefault((a, b, c), ratios), ratios, "ratio not determined")
    check(len(entries) == 12, "incomplete obstruction")
    expected = [{"A": a, "C": c, "B": [3, 5, 6],
                 "ratios": [entries[a, b, c] for b in (3, 5, 6)]}
                for a, c in product([2, 5], repeat=2)]
    same(data["q7_obstruction"], expected, "obstruction table")


def check_cubic(data):
    # Parametrize each projective point by the position of its first 1.
    axes = [[int(i == j) for i in range(3)] for j in range(3)]
    points = {(0,)*i + (1,) + rest for i in range(3)
              for rest in product(range(7), repeat=2-i)}

    def shift(f):
        i = f.index(1)
        return tuple(x * pow(2, j-i, 7) % 7 for j, x in enumerate(f))

    orbits = {(x, shift(x), shift(shift(x))) for x in points
              if x < min(shift(x), shift(shift(x)))}
    check(len(points) == 57 and len(orbits) == 18, "projective enumeration")
    keys = {(orb[0], mask) for orb in orbits for mask in range(8)}
    targets = [[(3 if i+j >= 3 else 1) if (i+j) % 3 == k else 0
                for i, j in product(range(3), repeat=2)] for k in range(3)]
    feasible = {}
    for row in data["supports"]:
        orbit = tuple(tuple(f) for f in row["orbit"])
        check(orbit in orbits and all(type(x) is int for f in orbit for x in f), "bad orbit")
        active = row["axes"]
        check(all(type(i) is int and 0 <= i <= 2 for i in active), "axis index")
        check(sorted(set(active)) == active, "repeated or unordered axis")
        mask = sum(1 << i for i in active)
        key = orbit[0], mask
        check(key in keys and key not in feasible, "unexpected or duplicate support")
        a, b, c = orbit[0]
        tests = [(b*c-3) % 7, (b*b-c) % 7, (c*c-3*b) % 7]
        expected = bool(a*b*c) and all(i in active or tests[i] == 0 for i in range(3))
        check(row["feasible"] is expected, "omitted-axis test")
        feasible[key] = expected
        forms = list(orbit) + [axes[i] for i in active]
        if expected:
            check("separator" not in row, "contradictory support record")
            check_formula(dict(q=7, degree=3, d=3, forms=forms, weights=row["weights"]),
                          (7, 3, 3))
        else:
            check("weights" not in row, "contradictory support record")
            v = row["separator"]
            check(len(v) == 9 and all(type(x) is int and x in range(7) for x in v), "separator")
            def apply(col):
                return sum(x*y for x, y in zip(col, v, strict=True)) % 7
            for f in forms:
                check(apply([a*b for a in f for b in f]) == 0, "column survives")
            check(any(apply(t) for t in targets), "target not separated")
    check(set(feasible) == keys and sum(feasible.values()) == 18, "support coverage")
    remaining = {(f, mask, i) for f, mask in keys for i in range(3) if mask & (1 << i)}
    transitions, losses = [0]*4, [0]*3
    for row in data["deletions"]:
        f, mask, i = tuple(row["representative"]), row["mask"], row["deleted"]
        key = f, mask, i
        check(all(type(x) is int for x in f + (mask, i)) and key in remaining, "deletion key")
        remaining.remove(key)
        before, after = feasible[f, mask], feasible[f, mask - (1 << i)]
        check(row["before"] is before and row["after"] is after, "transition")
        transitions[2*int(not before)+int(not after)] += 1
        if before and not after:
            losses[i] += 1
            c = row["factor"]
            check(type(c) is int and c in range(1, 7), "factor")
            j, k = [m for m in range(3) if m != i]
            for point in (f, shift(f), shift(shift(f))):
                check((point[i]**2 - c*point[j]*point[k]) % 7 == 0, "unequal readings")
            # The remaining fixed axes vanish on both rows.
            check(any((t[4*i] - c*t[3*j+k]) % 7 for t in targets), "equal targets")
        else:
            check("factor" not in row, "unexpected factor")
    check(not remaining and losses == [14, 14, 14], "loss coverage")
    same(transitions, [6, 42, 0, 168], "deletion counts")
    same(data["transitions"], transitions, "transition summary")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory from reproduce.py --output")
    args = parser.parse_args()
    for name, validate in [("degree", check_degree), ("sextic", check_sextic),
                           ("cubic", check_cubic)]:
        path = args.directory / (name + ".json")
        validate(json.loads(path.read_text(encoding="utf-8")))
        print("PASS replay", name)


if __name__ == "__main__":
    main()
