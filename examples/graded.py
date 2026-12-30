"""Rational instances of the discount and composition lemmas of Section 4."""
from bisect import bisect_left
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from random import Random


def scales(items):
    result = {Q(1)}
    for u, v in combinations(sorted(set(items)), 2):
        diff = v-u
        if diff >= 1 and not any(diff/2 <= s <= 2*diff for s in result):
            result.add(diff)
    return sorted(result)


def options(M, t, sets):
    return [(8*(2*M)**(t-j), s, j) for j in range(t+1) for s in sets[j]]


def choose(a, ref, least, menu, D, t):
    J = 16*(D+1)
    lam = Q(D+1-t, J)
    eligible = []
    for width, scale, j in menu:
        ticks = min(J*width, ((ref-a-lam*scale)*J) // scale)
        if ticks >= 0:
            eligible.append((ticks*scale/J, width*scale, j, scale))
    discount, cost, level, unit = max(eligible)
    assert discount > 0 and ref >= least >= a+1
    if ref-least > discount/2:
        assert least-a < 2*(ref-a)/3 and ref-least > Q(1, 2)
        return None
    price = ref-discount
    assert price-a >= lam*unit and 0 <= least-price <= cost
    assert all(price-a <= max((lam+Q(1, J))*s, least-a-width*s/2)
               for width, s, _ in menu)
    return price, cost, level, unit


def trial(rng, count):
    # The composition lemma is valid for every local path bound M.
    # Small menus allow exhaustive computation of the strict predecessor.
    D = rng.choice([3, 5, 7])
    t = rng.randrange(D-1)
    M = rng.randrange(2, 6)
    def table():
        return sorted({Q(0)} | {Q(rng.randrange(-27, 40)*2**rng.randrange(10), 4)
                                 for _ in range(6)})
    old = table()
    lower = [scales(table()) for _ in range(t)] + [scales(old)]
    menu = options(M, t, lower)
    edges = []
    for _ in range(rng.randrange(1, M+1)):
        a = rng.choice(old) - 1 - Q(rng.randrange(8), 8)
        least = next(v for v in old if v >= a+1)
        ref = rng.choice([v for v in old if v >= least])
        answer = choose(a, ref, least, menu, D, t)
        if answer is None:
            count["resets"] += 1
            answer = choose(a, least, least, menu, D, t)
        elif ref != least:
            count["held_after_drop"] += 1
        price, cost, level, unit = answer
        edges.append((a, least, price, cost, level, unit))
    a = sum(e[0] for e in edges)
    price = sum(e[2] for e in edges)
    _, _, _, cost, level, unit = max(edges, key=lambda edge: edge[3])
    assert price >= a + Q(D+1-t, 16*(D+1))*unit
    assert cost == 8*(2*M)**(t-level)*unit
    sums = sorted({sum(x, Q()) for size in range(M+1)
                   for x in combinations_with_replacement(old, size)})
    tests = [price+Q(1, 257), price+1]
    # Include equality at the threshold. The predecessor must skip the tie.
    if sums[-1] > price + M*cost:
        tests.append(sums[-1]-M*cost)
        count["threshold_equalities"] += 1
    for q in tests:
        threshold = q+M*cost
        index = bisect_left(sums, threshold)
        assert index > 0
        pred = sums[index-1]
        assert a+1 <= sum(e[1] for e in edges) <= pred < threshold
        parent = table() + [pred]
        new_menu = options(M, t+1, lower+[scales(parent)])
        least = min(u for u in parent if u >= a+1)
        parent_price = choose(a, least, least, new_menu, D, t+1)[0]
        assert parent_price < q
        count["implications"] += 1
        count["older_scale"] += int(level < t)


if __name__ == "__main__":
    count = Counter()
    rng = Random(471106)
    for _ in range(400):
        trial(rng, count)
    assert min(count[k] for k in ["resets", "held_after_drop", "older_scale", "threshold_equalities"]) > 0
    print(dict(sorted(count.items())))
