"""Small finite fields and independent checks of bilinear identities.

An element a + b*w has index a + p*b. Indices are used only as table
addresses. Multiplication by an integer uses its image in the prime field.
"""

from itertools import product


def require(ok, message):
    if not ok:
        raise ValueError(message)


class Field:
    """Only fields used in the examples. Over F4, w^2 = w + 1. Over F25, w^2 = 2."""

    def __init__(self, q):
        require(q in (3, 4, 5, 7, 11, 13, 25), "unsupported field")
        self.q = q
        self.p, c, d = {4: (2, 1, 1), 25: (5, 2, 0)}.get(q, (q, 0, 0))
        p = self.p
        self.elements = range(q)
        self.nonzero = range(1, q)
        self.plus = [[0] * q for _ in self.elements]
        self.times = [[0] * q for _ in self.elements]
        for i, j in product(self.elements, repeat=2):
            a, b = i % p, i // p
            u, v = j % p, j // p
            self.plus[i][j] = (a + u) % p + p * ((b + v) % p)
            self.times[i][j] = (a*u + c*b*v) % p + p * ((a*v + b*u + d*b*v) % p)
        self.neg = [row.index(0) for row in self.plus]
        self.inverse = [None] + [row.index(1) for row in self.times[1:]]

    def add(self, *xs):
        value = 0
        for x in xs:
            value = self.plus[value][x]
        return value

    def sub(self, a, b):
        return self.plus[a][self.neg[b]]

    def mul(self, *xs):
        value = 1
        for x in xs:
            value = self.times[value][x]
        return value

    def div(self, a, b):
        require(b != 0, "division by zero")
        return self.times[a][self.inverse[b]]

    def power(self, a, k):
        if k < 0:
            a, k = self.div(1, a), -k
        result = 1
        while k:
            if k % 2:
                result = self.times[result][a]
            a = self.times[a][a]
            k //= 2
        return result

    def dot(self, a, b):
        return self.add(*(self.times[x][y] for x, y in zip(a, b, strict=True)))

    def scale(self, c, xs):
        return tuple(self.times[c][x] for x in xs)

    def normal(self, row):
        first = next((x for x in row if x), 0)
        require(first, "zero form")
        return self.scale(self.inverse[first], row)


def axis(n, i, c=1):
    return tuple(c if j == i else 0 for j in range(n))


class Model:
    """Power basis with u^n = d. The eigenvalue must have order n."""

    def __init__(self, q, n, d):
        self.F = f = Field(q)
        self.n = n
        self.d = d
        require(n >= 2 and (q - 1) % n == 0 and d in f.nonzero, "bad parameters")
        self.zeta = z = f.power(d, (q - 1) // n)
        require(f.power(z, n) == 1 and all(f.power(z, i) != 1 for i in range(1, n)),
                "Frobenius orbit of u too short")
        self.pairs = tuple(product(range(n), repeat=2))
        self.target = tuple(axis(n, (i+j) % n, d if i+j >= n else 1)
                            for i, j in self.pairs)

    def orbit(self, a):
        f = self.F
        require(len(a) == self.n and all(x in f.elements for x in a), "bad form")
        rows = []
        for k in range(self.n):
            row = tuple(f.mul(x, f.power(self.zeta, i*k)) for i, x in enumerate(a))
            if k and f.normal(row) == f.normal(a):
                break
            rows.append(row)
        return tuple(rows)

    def matrix(self, forms):
        f = self.F
        points = {f.normal(a) for a in forms}
        require(len(points) == len(forms), "repeated projective point")
        full = 0
        while points:
            row = min(points)
            orbit = {f.normal(x) for x in self.orbit(row)}
            require(orbit <= points, "support is not closed")
            full += int(len(orbit) == self.n)
            points -= orbit
        require(full == 1, "wrong number of full orbits")
        return tuple(tuple(f.mul(a[i], a[j]) for a in forms) for i, j in self.pairs)

    def check_weights(self, matrix, weights):
        require(len(matrix) == self.n**2 and len(weights) == len(matrix[0]), "weight count")
        require(all(len(w) == self.n and all(type(x) is int and x in self.F.elements for x in w)
                    for w in weights), "weight coordinates")
        columns = tuple(zip(*weights, strict=True))
        for ij, row, target in zip(self.pairs, matrix, self.target, strict=True):
            value = tuple(self.F.dot(row, col) for col in columns)
            require(value == target, f"wrong product at {ij}: {value} vs {target}")

    def check_obstruction(self, matrix, v):
        f = self.F
        require(len(v) == len(matrix) and all(type(x) is int and x in f.elements for x in v),
                "invalid linear functional")
        require(all(f.dot(v, col) == 0 for col in zip(*matrix, strict=True)), "not in left kernel")
        require(any(f.dot(v, col) != 0 for col in zip(*self.target, strict=True)), "no separation")

    def solve(self, matrix):
        """Reduce [M | T | I], tracking every row operation. Verify the resulting witness."""
        f = self.F
        m, width = len(matrix), len(matrix[0])
        rows = [list(a + t + axis(m, r))
                for r, (a, t) in enumerate(zip(matrix, self.target, strict=True))]
        pivots = []
        for i in range(width):
            at = len(pivots)
            pivot = next((j for j in range(at, m) if rows[j][i]), None)
            if pivot is None:
                continue
            rows[at], rows[pivot] = rows[pivot], rows[at]
            rows[at] = f.scale(f.inverse[rows[at][i]], rows[at])
            pivots.append(i)
            for j in range(m):
                if j != at and rows[j][i]:
                    to_subtract = f.scale(rows[j][i], rows[at])
                    rows[j] = [f.sub(x, y) for x, y in zip(rows[j], to_subtract, strict=True)]
        for row in rows[len(pivots):]:
            require(not any(row[:width]), "reduction incomplete")
            if any(row[width:-m]):
                v = tuple(row[-m:])
                self.check_obstruction(matrix, v)
                return False, v
        weights = [(0,) * self.n for _ in range(width)]
        for j, i in enumerate(pivots):
            weights[i] = tuple(rows[j][width:-m])
        self.check_weights(matrix, weights)
        return True, tuple(weights)
