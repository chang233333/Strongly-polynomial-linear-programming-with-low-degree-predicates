"""Bit scaling, residual prices and worst-tie payoffs in Section 5."""
from collections import Counter
from itertools import product
from random import Random


def shortest(vertices, arcs, source):
    # Store cost, edge count, and the path as a deterministic final tie break.
    best = {source: (0, 0, (source,))}
    for _ in range(len(vertices) - 1):
        current = best.copy()
        for (a, b), cost in arcs.items():
            if a not in best:
                continue
            value, length, sequence = best[a]
            candidate = value + cost, length + 1, sequence + (b,)
            if b not in current or candidate < current[b]:
                current[b] = candidate
        if current == best:
            break
        best = current
    for (a, b), cost in arcs.items():
        if a in best:
            assert b in best and best[b][0] <= best[a][0] + cost
    for _, count, seq in best.values():
        assert len(set(seq)) == count + 1
    return best


def check(n, data, stats):
    # Each record gives a sign, integer balance, anchor and local distances.
    accounts = dict(enumerate(data, n+1))
    vertices = range(1 + n + len(accounts))
    costs, bids, origins = {}, {}, {i: 0 for i in range(n+1)}
    for e, (h, _, anchor, dist) in accounts.items():
        origins[e] = -h*anchor
        bids[e] = {0: 0, **{i: anchor-d for i, d in dist.items()}}
        for i, bid in bids[e].items():
            costs[(i, e) if h == 1 else (e, i)] = -bid
    flow = dict.fromkeys(costs, 0)

    def residual():
        arcs = costs.copy()
        for (a, b), amount in flow.items():
            if amount:
                arcs[b, a] = -costs[a, b]
        return arcs

    for bit in reversed(range(max(w.bit_length() for _, w, _, _ in data))):
        for arc in flow:
            flow[arc] *= 2
        for e, (h, w, _, _) in accounts.items():
            if (w >> bit) & 1:
                src, dst = (0, e) if h == 1 else (e, 0)
                path = shortest(vertices, residual(), src)[dst][2]
                for a, b in zip(path, path[1:]):
                    if (a, b) in flow:
                        flow[a, b] += 1
                    else:
                        assert flow[b, a] >= 1
                        flow[b, a] -= 1
                        stats["reverse_uses"] += 1
                stats["augmentations"] += 1
    arcs = residual()
    paths = shortest(vertices, arcs, 0)
    prices = {i: v[0] for i, v in paths.items()}
    assert all(e in prices for e in accounts)
    for i in range(1, n+1):
        if i not in prices:
            stats["unreachable"] += 1
            prices[i] = max([0]+[prices[b]-cost for (a, b), cost in arcs.items() if a == i])
    for (a, b), cost in arcs.items():
        assert prices[b] <= prices[a] + cost
        if a and b:
            e, i = max(a,b), min(a,b)
            step = cost + origins[a] - origins[b]
            assert abs(step) == abs(accounts[e][3][i])
    for j, (cost, length, path) in paths.items():
        if not length:
            continue
        e = path[1]
        tail = sum(arcs[a, b]+origins[a]-origins[b] for a, b in zip(path[1:], path[2:]))
        assert cost - origins[j] == -origins[e] + tail
        stats["one_anchor_paths"] += 1

    net = [0]*len(vertices)
    for (a, b), amount in flow.items():
        assert amount >= 0
        net[a] -= amount
        net[b] += amount
        if amount:
            assert prices[b] == prices[a] + costs[a,b]
    assert not any(net[1:n+1])
    winners = {}
    for e, (h, w, _, _) in accounts.items():
        assert net[e] == h*w
        values = {i: bid-h*prices[i] for i, bid in bids[e].items()}
        assert -h*prices[e] == max(values.values())
        winners[e] = [i for i, v in values.items() if v == max(values.values())]
        stats["ties"] += len(winners[e]) > 1
    for f in product((-1, 1), repeat=n):
        feedback = (0,) + f
        assert sum(w*min(h*feedback[i] for i in winners[e])
                   for e, (h, w, _, _) in accounts.items()) <= 0
        stats["feedbacks"] += 1
    stats["markets"] += 1


if __name__ == "__main__":
    rand = Random(41207)
    stats = Counter()
    for _ in range(240):
        n = rand.randrange(1, 6)
        data = []
        for _ in range(rand.randrange(2, 10)):
            dist = {i: rand.randint(-6, 9) for i in range(1, n+1) if rand.randrange(3)}
            data.append((rand.choice([-1, 1]), rand.randint(1, 31), rand.randint(-9, 9), dist))
        check(n, data, stats)
    assert min(stats[k] for k in ("ties", "unreachable", "reverse_uses")) > 0
    print(dict(sorted(stats.items())))
