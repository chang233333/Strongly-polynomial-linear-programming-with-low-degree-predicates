"""Exact predicate examples for Sections 3 and 7, using only integer products."""
from fractions import Fraction as Q
from itertools import permutations
from math import prod
from random import Random


def det(a):
    """Highest coefficient of det(I+t A), by the division-free recurrence."""
    p = [1]
    for i in reversed(range(len(a))):
        col = [row[i] for row in a[i+1:]]
        block = [row[i+1:] for row in a[i+1:]]
        b, parts = a[i][i+1:], [a[i][i]]
        for _ in range(len(block)):
            parts.append(-sum(x * y for x, y in zip(b, col)))
            b = [-sum(x * y for x, y in zip(b, c)) for c in zip(*block)]
        p = [1] + [(p+[0])[j+1] + sum(parts[k] * p[j-k] for k in range(j+1))
                   for j in range(len(p))]
    return p[-1]


def det_pairs(a):
    rows, denominator = [], 1
    for row in a:
        qs = [q for _, q in row]
        assert all(q > 0 for q in qs)
        denominator *= prod(qs)
        rows.append([p * prod(qs[:j]) * prod(qs[j+1:]) for j, (p, _) in enumerate(row)])
    return det(rows), denominator


def direct(a):
    n = len(a)
    total = Q()
    for perm in permutations(range(n)):
        inversions = sum(perm[i] > perm[j] for i in range(n) for j in range(i+1, n))
        total += (-1)**inversions * prod(Q(*a[i][perm[i]]) for i in range(n))
    return total


def strict_grid(sign):
    """Example 3.3. Work with the numerator of L's argument and a positive denominator."""
    n = 4
    R = 10000 * n**2 + 1
    C = [[(1, 1), (sign, 1 << R)], [(1, 1), (1, 1)]]
    den, num = det_pairs(C)
    assert den == (1 << R) - sign and num == (1 << R)
    # With X_ij = 0, the comparison L + j/4 < 0 is (num/den)^4 * 2^j < 1.
    def below(j):
        return num**4 << max(j, 0) < den**4 << max(-j, 0)
    assert below(-1) and not below(1)
    return 0 if below(0) else -1


if __name__ == "__main__":
    for s in (1, -1):
        j = strict_grid(s)
        assert j == (-1 if s == 1 else 0)
        print(f"sigma {s:+d}    grid index {j:d}")
    rng = Random(28041)
    cases, zero = 0, 0
    for n in range(6):
        for trial in range(24):
            a = [[(2*rng.randint(-9, 9), 2*rng.randint(1, 7))
                  for _ in range(n)] for _ in range(n)]
            if n >= 2 and trial % 4 == 0:
                a[-1] = a[0][:]
            v = Q(*det_pairs(a))
            assert v == direct(a)
            zero += v == 0
            cases += 1
    print(f"{cases} determinants checked, including {zero} singular cases")
