"""Check the zero scan of Section 2 using an exhaustive support oracle on tiny LPs.

Each row is an equality with its right side last. After imposing delta = 1,
a maximal feasible set of zero coordinates leaves a unique solution.
Enumerating isolated solutions therefore answers all tentative zero queries.
"""
from fractions import Fraction as Q
from itertools import combinations


def solve(rows, n):
    """Return rank and the unique vector if the affine system has one."""
    a = [list(map(Q, row)) for row in rows]
    i = 0
    for j in range(n):
        s = next((k for k in range(i, len(a)) if a[k][j]), None)
        if s is None:
            continue
        a[i], a[s] = a[s], a[i]
        v = a[i][j]
        a[i] = [x / v for x in a[i]]
        for k, row in enumerate(a):
            if k != i and row[j]:
                a[k] = [x - row[j] * y for x, y in zip(row, a[i])]
        i += 1
    ok = i == n and all(row[-1] == 0 for row in a[i:])
    return i, tuple(row[-1] for row in a[:i]) if ok else None


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def scan(A, b, c):
    m, p = len(b), len(c)
    width = m + 1
    delta = 2 * width
    aux = 3 * width + 1
    size = aux + p
    unit = [[int(i == j) for j in range(size)] + [0] for i in range(size)]
    system = []

    def equation(entries):
        row = [0] * (size + 1)
        for j, value in entries:
            row[j] += value
        system.append(row)

    # kappa + b^T y - c^T z = 0
    equation([(width, 1)] + [(1+i, bi) for i, bi in enumerate(b)]
             + [(aux+j, -cj) for j, cj in enumerate(c)])
    for i in range(m):
        equation([(0, -b[i]), (width+1+i, 1)] +
                 [(aux+j, v) for j, v in enumerate(A[i])])
    for j in range(p):
        equation([(0, -c[j])] + [(i+1, A[i][j]) for i in range(m)])
    for i in range(width):
        equation([(i, 1), (width+i, 1), (delta, -1), (delta+1+i, -1)])
    system.append(unit[delta][:-1] + [1])

    rank, _ = solve(system, size)
    vectors = set()
    for indices in combinations(range(size), size-rank):
        if delta in indices:
            continue
        _, x = solve(system + [unit[i] for i in indices], size)
        if x is not None and min(x[:aux]) >= 0:
            vectors.add(x)
    assert vectors
    fixed = []
    for i in range(size):
        subset = {x for x in vectors if x[i] == 0}
        if subset:
            vectors = subset
            fixed.append(i)
    assert len(vectors) == 1
    _, x = solve(system + [unit[i] for i in fixed], size)
    assert x in vectors and x[delta] == 1
    assert all(x[i] * x[width+i] == 0 and x[i] + x[width+i] >= 1 for i in range(width))
    return x[0], x[1:width], x[aux:]


def certificate(A, b, c):
    tau, y, z = scan(A, b, c)
    if tau > 0:
        y, z = [[v / tau for v in row] for row in (y, z)]
        assert all(v >= 0 for v in y)
        assert [dot(col, y) for col in zip(*A)] == list(c)
        assert dot(c, z) == dot(b, y)
        for row, bi, yi in zip(A, b, y):
            s = bi - dot(row, z)
            assert s >= 0 and s * yi == 0 and s + yi > 0
        return "optimal", z, y
    t, f, x = scan(A, b, [0] * len(c))
    if not t:
        assert min(f) >= 0 and dot(b, f) <= -1
        assert all(dot(col, f) == 0 for col in zip(*A))
        return "infeasible", f
    x = [v / t for v in x]
    assert all(dot(row, x) <= bi for row, bi in zip(A, b))
    assert all(dot(row, z) <= 0 for row in A) and dot(c, z) >= 1
    return "unbounded", x, z


if __name__ == "__main__":
    cases = [
        ("optimal", [[1], [-1]], [Q(3, 7), 1], [2]),
        ("optimal", [[1], [1]], [1, 1], [1]),
        ("optimal", [[1, 0], [-1, 0]], [0, 0], [0, 0]),
        ("infeasible", [[1], [-1]], [0, -1], [3]),
        ("infeasible", [[0]], [-1], [0]),
        ("unbounded", [[-1]], [-1], [Q(1, 5)]),
        ("unbounded", [[1, -1]], [-2], [1, 0]),
    ]
    for i, (expected, A, b, c) in enumerate(cases, start=1):
        kind, *vectors = certificate(A, b, c)
        assert kind == expected
        print(i, kind, *["(" + ", ".join(map(str, x)) + ")" for x in vectors])
