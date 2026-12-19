"""Seven-label cut certificate. Python 3.10+, assertions enabled."""

from collections import Counter
from itertools import combinations


def odd(a):
    return a.bit_count() % 2


def extensions(need, pool):
    if not need:
        yield ()
        return
    for i, v in enumerate(pool):
        if len(pool) - i < need:
            break
        rest = [w for w in pool[i + 1 :] if odd(v & w)]
        for tail in extensions(need - 1, rest):
            yield (v,) + tail


def weights(C):
    degree = [sum(v >> i & 1 for v in C) for i in range(7)]
    pairs = [sum(v >> i & 1 for v in C if v.bit_count() == 2) for i in range(7)]
    t = sum(pairs) // 2
    if t == 6:
        u = [5 if a == 6 else 1 for a in pairs]
        cap = 5
    elif t == 3:
        u = [{3: 7, 1: 3, 0: 1}[a] for a in pairs]
        cap = 9
    elif t == 2:
        u = [{2: 7, 1: 3, 0: 1}[a] for a in pairs]
        cap = 7
    else:
        u = [int(d == 6) for d in degree]
        cap = 1
    return degree, u, cap


def check(C):
    degree, u, cap = weights(C)
    for z in range(1, 128):
        if odd(z) and all(not (z & v) or odd(z & v) for v in C):
            assert sum(w for i, w in enumerate(u) if z >> i & 1) <= cap
    demand = sum((19 - d) * w for d, w in zip(degree, u))
    assert demand > 31 * cap
    return tuple(sorted(v.bit_count() for v in C)), demand, cap


def run():
    families = set(extensions(7, [v for v in range(1, 128) if not odd(v)]))
    counts = Counter(check(c) for c in families)
    assert len(families) == 288
    for (profile, demand, cap), n in sorted(counts.items()):
        print(profile, n, "demand", demand, "cap", cap)
    # Independent generation: complement the columns of every image of
    # the coordinate basis under products of binary orthogonal transvections.
    transforms = [sum(1 << i for i in s) for s in combinations(range(7), 4)]
    root = tuple(1 << i for i in range(7))
    seen = {root}
    todo = [root]
    while todo:
        cols = todo.pop()
        for v in transforms:
            other = tuple(sorted(c ^ v if odd(c & v) else c for c in cols))
            if other not in seen:
                seen.add(other)
                todo.append(other)
    assert {tuple(sorted(127 ^ c for c in C)) for C in seen} == families
    print(len(families), "families: exact set equality with transvection closure")
    # Negative control: simply counting labels with cap one fails on a star.
    assert any(
        sum(z >> i & 1 for i in range(7)) > 1
        for z in range(1, 128)
        if odd(z) and all(not (z & v) or odd(z & v) for v in [3, 5, 9, 17, 33, 65, 126])
    )


if __name__ == "__main__":
    run()
