"""Alternating path checks for Section 3. All arithmetic is exact.

u and X are integral, with signed scaled entries 0 or +/- 2**(-u).
T can be any nonnegative integer in the graph and determinant part.
The cases exercise the path and endpoint subroutine on both sides.
"""
from collections import Counter
from fractions import Fraction as F
from heapq import heappop, heappush
from itertools import product
from random import Random

counts = Counter()


def two(k):
    return F(1 << k) if k >= 0 else F(1, 1 << -k)


def determinant(a):
    a = [list(map(F, row)) for row in a]
    out = F(1)
    for i in range(len(a)):
        if not a[i][i]:
            j = next((j for j in range(i + 1, len(a)) if a[j][i]), None)
            if j is None:
                return F(0)
            a[i], a[j] = a[j], a[i]
            out = -out
        p = a[i][i]
        out *= p
        for j in range(i + 1, len(a)):
            if a[j][i]:
                mult = a[j][i] / p
                for k in range(i + 1, len(a)):
                    a[j][k] -= a[i][k] * mult
    return out


def replacement(C, positions):
    # Output equations [-C^T | I], augmented by one auxiliary variable fixed by an extra equation.
    # Mix rows and scale each one so that the pivot minor need not be 1.
    l, h = len(C), len(C[0])
    size = h + 1
    cols = [j + l for j in range(size)]
    for p, t in positions:
        cols[t - l] = p

    def raw(i, j):
        if j < l:
            return -C[j][i] if i < h else 0
        return int(i == j - l)

    def entry(i, j):
        return (i + 2) * raw(i, j) + (raw(i - 1, j) if i else 0)

    return determinant([[entry(i, j) for j in cols] for i in range(size)])


def paths(n, edge, start, modified):
    best = {}
    queue = [(0, 0, (start,))]
    while queue:
        cost, length, vertices = heappop(queue)
        i = vertices[-1]
        if i in best:
            continue
        assert len(set(vertices)) == len(vertices) <= n
        best[i] = cost, vertices
        for j, original, new in edge[i]:
            if j not in best:
                heappush(queue, (cost + (new if modified else original),
                                 length + 1, vertices + (j,)))
    return best


def check(weights, X, T, raw=False):
    l, h = len(weights), len(weights[0])
    n = l + h
    M = n**2 + 2
    B = n*T + n*(M+n)
    A = n*T + n*(M+B)
    Q = A+B+n+2
    edge = [[] for _ in range(n)]
    u = {}
    F0, C = [], []
    counts["matrices"] += 1
    for p in range(l):
        row, ur = [], []
        for j in range(h):
            t, v = l+j, weights[p][j]
            value = F(0)
            if v:
                # +/-1 encodes u=0, so 0 is available as an actual zero entry.
                w = abs(v)-1
                value = (1 if v > 0 else -1)*two(-w)
                u[p, t] = u[t, p] = w
                edge[t].append((p, max(w-T, 0), w))
                if w <= T:
                    edge[p].append((t, 0, T-w))
            row.append(value)
            ur.append(value * two(n-X[p]+X[t]))
        F0.append(row)
        C.append(ur)

    def pair(i, j):
        return (i, j) if i < l else (j, i)

    base = replacement(C, []) if raw else None
    cache = {}

    def matching(edges, kind):
        pairs = tuple(pair(*e) for e in edges if int(e[0] < l) == kind)
        if pairs not in cache:
            def minor(a):
                return determinant([[a[p][t-l] for _, t in pairs] for p, _ in pairs])
            total = sum(u[e] for e in pairs)
            prod = two(-total)
            val = abs(minor(F0))
            assert prod/2 <= val <= 2*prod
            un = abs(minor(C))
            if raw:
                assert un == abs(replacement(C, pairs)/base)
                counts["raw_minors"] += 1
            cache[pairs] = total, un, val
        return cache[pairs]

    for start in range(n):
        orig = paths(n, edge, start, False)
        alt = paths(n, edge, start, True)
        assert orig.keys() == alt.keys()
        for dest, (cost, vs) in alt.items():
            if start == dest:
                continue
            counts["pairs"] += 1
            d = orig[dest][0]
            assert cost <= d+n*T
            steps = 0
            while True:
                edges = list(zip(vs, vs[1:]))
                assert len(vs) <= n - 2*steps
                p = q = 0
                for i, j in edges:
                    if i < l:
                        q += u[i, j]
                    else:
                        p += u[i, j]
                assert p <= d+n*T+steps*(M+B) and q <= n*T+steps*(M+n)
                found = None
                for a in range(len(edges)):
                    for b in range(a+2, len(edges), 2):
                        i, j = vs[a], vs[b+1]
                        if (i, j) not in u:
                            continue
                        w = u[i, j]
                        same = sum(u[e] for e in edges[a:b+1:2])
                        opp = sum(u[e] for e in edges[a+1:b:2])
                        allowed = w <= (M+same if i < l else same-opp+M+B)
                        if allowed:
                            found = a, b, i, w
                            break
                        assert w > M+same
                    if found:
                        break
                if found is None:
                    break
                a, b, i, w = found
                counts["jumpB" if i < l else "jumpA"] += 1
                counts["new_reverse"] += int(i < l and w > T)
                vs = vs[:a+1] + vs[b+1:]
                steps += 1
            assert p <= d+A and q <= B
            ra, ma, fa = matching(edges, 0)
            rb, mb, fb = matching(edges, 1)
            assert (p, q) == (ra, rb)
            shift = int(start >= l) - int(dest >= l)
            x = X[start]-X[dest]
            assert ma/mb == fa/fb * two(x+n*shift)
            # Largest j with 2**j < 2**(4*x) / (ma/mb)**4.
            threshold = (two(x)*mb/ma)**4
            j = threshold.numerator.bit_length() - threshold.denominator.bit_length()
            if two(j) >= threshold:
                j -= 1
            j = min(4*Q, j)
            assert -4*Q-1 <= j and two(j) < threshold
            assert j == 4*Q or two(j+1) >= threshold
            assert two(j+4*d+1) >= threshold
            counts["grid_equalities"] += int(two(j+1) == threshold)
            counts["off_grid"] += int(two(j+1) != threshold)

def two_signs(W, X, T, raw=False):
    check(W, X, T, raw)
    check([[-v for v in col] for col in zip(*W)],
          [-v for v in X[len(W):]+X[:len(W)]], T, raw)


def main():
    for w in product((-9, -1, 0, 1, 9), repeat=4):
        two_signs([w[:2], w[2:]], [30, -4, 16, -70], 6, True)
    # A legal B chord absent in the original graph, and a rejected one.
    for last in [9, 64, -64, 4096]:
        two_signs([[1, last], [1, 1]], [0, 11, -56, 11], 6, True)
    # A tie and a missing back edge at the actual cutoff.
    T = 10000*4**2 + 4
    two_signs([[T+1, 0], [1, -T-2]], [1, 2, 3, 4], T, True)
    rng = Random(20261229)
    for _ in range(300):
        a, b = rng.randint(1, 7), rng.randint(1, 7)
        n = a+b
        T = rng.randint(n, 4*n)
        w = [0, 0, 1, 1, T, T+1, T+2, T+n**2+10, 10*n**2+3]
        W = [[rng.choice(w)*rng.choice((-1, 1)) for _ in range(b)] for _ in range(a)]
        two_signs(W, [rng.randint(-100, 100) for _ in range(n)], T, n <= 7)
    assert all(counts[k] for k in ["jumpA", "jumpB", "new_reverse", "raw_minors",
                                  "grid_equalities", "off_grid"])
    print(dict(sorted(counts.items())))


if __name__ == "__main__":
    main()
