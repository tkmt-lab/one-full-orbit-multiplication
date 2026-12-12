"""Generate and verify the finite witnesses in the article. Standard library only."""

import argparse
from collections import Counter
from itertools import combinations, product
import json
from math import gcd
from pathlib import Path

from field import Model, axis, require


def inverse_transform(model, form, amplitudes):
    """Weights for one orbit, in its Frobenius order, with the given frequencies."""
    f = model.F
    rows = model.orbit(form)
    count = len(rows)
    require(len(amplitudes) == model.n, "amplitude dimensions")
    weights = []
    for k in range(count):
        weights.append(tuple(f.div(f.mul(c, f.power(model.zeta, -k*s)), count % f.p)
                             for s, c in enumerate(amplitudes)))
    return rows, weights


def audit_formula(model, points, weights, expected_cost):
    matrix = model.matrix(points)
    require(len(points) == expected_cost, "cost mismatch")
    model.check_weights(matrix, weights)
    ok, _ = model.solve(matrix)
    require(ok, "linear system disagrees with explicit formula")
    return {"q": model.F.q, "degree": model.n, "d": model.d, "cost": len(points),
            "coefficients": model.n**3, "forms": points, "weights": weights}


def unit_products(model, a):
    """Return the corrected products for represented sums, or None on a conflict."""
    if not all(a):
        return None
    values = {}
    for i, j in combinations(range(model.n), 2):
        if gcd(i-j, model.n) == 1:
            carry, s = divmod(i + j, model.n)
            c = model.F.div(model.F.mul(a[i], a[j]), model.d if carry else 1)
            if values.setdefault(s, c) != c:
                return None
    return values


def degree():
    examples = []
    for q, n, d in ((3, 2, 2), (4, 3, 2), (7, 6, 3)):
        model = Model(q, n, d)
        a = (1, 1, 1, 1, d, 1) if n == 6 else (1,) * n
        require(unit_products(model, a) is not None, "unit-difference test")
        points = set(model.orbit(a))
        for i in range(n):
            points.add(axis(n, i))
            for j in range(i):
                if gcd(i-j, n) > 1:
                    row = tuple(int(k in (i, j)) for k in range(n))
                    points.update(model.F.normal(r) for r in model.orbit(row))
        forms = sorted(points)
        matrix = model.matrix(forms)
        ok, weights = model.solve(matrix)
        require(ok, "short-orbit completion")
        examples.append({"q": q, "degree": n, "d": d, "forms": forms, "weights": weights})
    exclusions = []
    for q, n, d in ((5, 4, 2), (11, 5, 2)):
        model = Model(q, n, d)
        tests = valid = 0
        for tail in product(model.F.nonzero, repeat=n-1):
            tests += 1
            valid += int(unit_products(model, (1,) + tail) is not None)
        require(tests == (q-1)**(n-1) and valid == 0, "exclusion")
        exclusions.append({"q": q, "degree": n, "d": d, "tested": tests, "valid": valid})
    return {"examples": examples, "exclusions": exclusions}


def residuals(f, d, a, b, c):
    """R1, R2, R4, R5 in terms of A, B, C from Section 4."""
    r1 = f.sub(f.sub(1, f.div(b, a)), f.div(f.sub(1, b), c))
    r2 = f.sub(1, a)
    r4 = f.mul(d, f.sub(1, f.div(1, a)))
    r5 = f.mul(d, f.sub(f.sub(1, f.mul(a, b)), f.mul(f.sub(1, b), c)))
    return r1, r2, r4, r5


def obstruction_table():
    model = Model(7, 6, 3)
    f = model.F
    cubes = sorted({f.div(f.power(t, 3), 3) for t in f.nonzero})
    squares = sorted({f.div(f.power(t, 2), 3) for t in f.nonzero})
    good = {f.mul(t, t) for t in f.nonzero}
    require(cubes == [2, 5] and squares == [3, 5, 6] and good == {1, 2, 4}, "residue classes")
    expected = {
        (2, 2): [(3, 3), (3, 3), (3, 3)],
        (2, 5): [(6, 6), (None, 2), (2, 0)],
        (5, 2): [(None, 4), (4, 5), (5, 2)],
        (5, 5): [(3, 3), (3, 3), (3, 3)],
    }
    rows = []
    for a, c in product(cubes, repeat=2):
        pairs = []
        for b in squares:
            r1, r2, r4, r5 = residuals(f, 3, a, b, c)
            left = f.div(r4, r1) if r1 else None
            right = f.div(r5, r2)
            require(left not in good or right not in good, "two usable square ratios")
            pairs.append((left, right))
        require(pairs == expected[a, c], "obstruction table mismatch")
        rows.append({"A": a, "C": c, "B": squares, "ratios": pairs})
    return rows


def sextic_example(q, d, h, beta, gamma):
    """Use y = z = 1 and the four lines of the weight formula."""
    model = Model(q, 6, d)
    f = model.F
    a = b = f.div(1, d)
    c = f.div(f.power(h, 3), d)
    r1, r2, r4, r5 = residuals(f, d, a, b, c)
    m14 = f.sub(1, d)
    m25 = f.sub(d, 1)
    require(r1 and r2 and beta and gamma, "degenerate ratios")
    require(f.mul(r1, beta, beta) == r4, "first square")
    extra = f.sub(r5, f.mul(r2, gamma, gamma))
    require(extra == (5 if q == 7 else 0), "last diagonal correction")
    lam = (1, 1, 1, 1, a, 1)
    mu = (f.div(m25, f.mul(h, h)), 0, f.div(m25, f.power(h, 3)), 0, f.div(r2, h), 0)
    full, wf = inverse_transform(model, (1, 1, 1, 1, d, 1), lam)
    short, ws = inverse_transform(model, (0, 1, 0, h, 0, f.mul(h, h)), mu)
    require((len(full), len(short)) == (6, 3), "wrong orbit lengths")
    points, weights = list(full + short), wf + ws
    for i, t, r, mixed in ((1, beta, r1, m14), (2, gamma, r2, m25)):
        for signed in (t, f.neg[t]):
            row = list(axis(6, i))
            row[i+3] = signed
            weight = list(axis(6, 2*i, f.div(r, 2)))
            weight[(2*i+3) % 6] = f.div(mixed, f.mul(2, signed))
            points.append(tuple(row))
            weights.append(tuple(weight))
    if extra:
        points.append(axis(6, 5))
        weights.append(axis(6, 4, extra))
    result = audit_formula(model, points, weights, 14 if q == 7 else 13)
    result.update(h=h, beta=beta, gamma=gamma)
    return result


def sextic():
    # Over F25 the integer a + 5*b encodes a + b*w, with w^2 = 2.
    examples = [sextic_example(*tup) for tup in
                [(7, 3, 3, 2, 1), (13, 6, 2, 3, 5), (25, 7, 7, 21, 6)]]
    return {"q7_obstruction": obstruction_table(), "examples": examples}


def cubic():
    model = Model(7, 3, 3)
    f = model.F
    axes = tuple(axis(3, i) for i in range(3))
    points = {f.normal(a) for a in product(f.elements, repeat=3) if any(a)}
    require(len(points) == 57, "projective point count")
    fixed, full = set(), []
    while points:
        orbit = tuple(f.normal(x) for x in model.orbit(min(points)))
        require(set(orbit) <= points, "orbit partition")
        points.difference_update(orbit)
        if len(orbit) == 1:
            fixed.add(orbit[0])
        else:
            require(len(orbit) == 3, "unexpected orbit length")
            full.append(orbit)
    require(fixed == set(axes) and len(full) == 18, "cubic orbit counts")
    records, deletions = [], []
    totals, transitions, lost = Counter(), Counter(), Counter()
    for orbit in full:
        feasible = {}
        for mask in range(8):
            active = [i for i in range(3) if mask >> i & 1]
            forms = orbit + tuple(axes[i] for i in active)
            matrix = model.matrix(forms)
            ok, cert = model.solve(matrix)
            feasible[mask] = ok
            totals[len(active), ok] += 1
            records.append({"orbit": orbit, "axes": active, "feasible": ok,
                            "weights" if ok else "separator": cert})
        for mask, ok in feasible.items():
            for i in range(3):
                if not mask >> i & 1:
                    continue
                child = mask ^ (1 << i)
                after = feasible[child]
                transitions[ok, after] += 1
                row = {"representative": orbit[0], "mask": mask, "deleted": i,
                       "before": ok, "after": after}
                if ok and not after:
                    lost[i] += 1
                    forms = orbit + tuple(axes[j] for j in range(3) if child >> j & 1)
                    matrix = model.matrix(forms)
                    j, k = (t for t in range(3) if t != i)
                    x, y = 3*i+i, 3*j+k
                    # The two rows are proportional. Check their targets
                    # using the same multiplier, including non-unit scalings.
                    require(matrix[x][0] and matrix[y][0], "vanishing coordinate")
                    factor = f.div(matrix[x][0], matrix[y][0])
                    v = list(axis(9, x))
                    v[y] = f.neg[factor]
                    model.check_obstruction(matrix, v)
                    row["factor"] = factor
                deletions.append(row)
    require(len(records) == 144 and len(deletions) == 216, "coverage")
    require([totals[t, True] for t in range(4)] == [0, 0, 6, 12], "support counts")
    require([totals[t, False] for t in range(4)] == [18, 54, 48, 6], "failure counts")
    counts = [transitions[a, b] for a, b in product([True, False], repeat=2)]
    require(counts == [6, 42, 0, 168], "deletion counts")
    require(lost == {0: 14, 1: 14, 2: 14}, "losses by axis")
    return {"supports": records, "deletions": deletions, "transitions": counts}


CHECKS = {"degree": degree, "sextic": sextic, "cubic": cubic}


def summaries(name, result):
    if name == "degree":
        values = [r["tested"] for r in result["exclusions"]]
        return f"witnesses for n=2,3,6, exclusions tested {values}"
    if name == "sextic":
        return f"12 obstruction cases, costs {[r['cost'] for r in result['examples']]}"
    return (f"{len(result['supports'])} supports, {len(result['deletions'])} deletions, "
            f"YY/YN/NY/NN {result['transitions']}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("claim", nargs="?", choices=["all", *CHECKS], default="all")
    cli.add_argument("--output", type=Path, help="write full witnesses to a new directory")
    args = cli.parse_args()
    if args.output:
        args.output.mkdir(parents=True, exist_ok=False)
    for name, generate in CHECKS.items():
        if args.claim not in ("all", name):
            continue
        result = generate()
        if args.output:
            path = args.output / (name + ".json")
            path.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n",
                            encoding="utf-8")
        print(f"PASS {name}  {summaries(name, result)}")


if __name__ == "__main__":
    main()
