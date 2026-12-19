"""Independent finite controls for the new graph bounds. Run with assertions."""

from itertools import product
from collections import Counter


def rank(rows):
    piv = {}
    for v in rows:
        while v:
            j = v.bit_length()
            if j not in piv:
                piv[j] = v
                break
            v ^= piv[j]
    return len(piv)


def clique(v):
    return tuple(v ^ (1 << i) if v >> i & 1 else 0 for i in range(16))


def signature(v):
    # Switch to make label zero isolated: records parities of the triangles through it.
    r = clique(v)
    return tuple(x ^ r[0] ^ (65535 if x & 1 else 0) for x in r)


def switch():
    sizes = [0, 5, 7, 9, 11, 13]
    sigs = {signature(v) for v in range(65536) if v.bit_count() in sizes}
    count = sum(v.bit_count() in sizes for v in range(65536))
    assert len(sigs) == count
    assert signature(65534) == signature(
        65533
    )  # deleting different vertices at size 15
    print("Clique signatures", count, "distinct; size-15 collision verified")


def five():
    tests = 0
    for ns in product(range(1, 12, 2), repeat=4):
        if sum(ns) != 14:
            continue
        labels = [j for j, n in enumerate(ns) for _ in range(n)]
        gram = [
            sum(1 << k for k in range(14) if k == i or labels[i] != labels[k])
            for i in range(14)
        ]
        assert rank(gram) == 11
        for tag in range(4):
            total = 0
            for i, g in enumerate(labels):
                if g == tag:
                    total ^= gram[i]
            assert total == 16383
        tests += 1
    print("Size-5 saturation: all", tests, "ordered odd multiplicities checked")


def changed():
    cases = changed_cases = 0
    profiles = Counter()
    for dims in ((4, 2), (4, 4), (6, 4), (6, 6, 2, 2), (6, 8), (8, 8, 2, 2), (2,) * 6):
        pts = list(product(*(range(n) for n in dims)))
        # Cartesian products; inspect all w at fixed x.
        adj = [
            {j for j, y in enumerate(pts) if sum(a != b for a, b in zip(x, y)) == 1}
            for x in pts
        ]
        neighbours = adj[0]
        F = {b: neighbours & S for b, S in enumerate(adj) if b and neighbours & S}
        for w in set(range(len(pts))) - neighbours:
            inner = {b: S for b, S in F.items() if b in adj[w]}
            blocks = [{i} for i in neighbours]
            for v in inner.values():
                rest = [p for p in blocks if not p & v]
                blocks = rest + [set.union(*(p for p in blocks if p & v))]
            exterior = [s for b, s in F.items() if b not in inner]
            profiles[tuple(sorted(map(len, blocks)))] += 1
            assert len(inner) == sum(len(p) for p in blocks if len(p) > 1)
            for A in blocks:
                hit = [s for s in exterior if s & A]
                assert all(len(s & A) % 2 for s in hit)
                assert (len(hit) - len(neighbours) + 1) % 4 == 0 and len(hit) >= len(
                    neighbours
                ) - 1
                rows = [
                    sum(1 << j for j, s in enumerate(hit) if i in s)
                    for i in sorted(neighbours)
                ]
                assert rank(rows) == len(neighbours) - 1
                for i, j in product(neighbours, repeat=2):
                    assert sum(i in s and j in s for s in hit) % 2 == (
                        (i == j) ^ (i in A) ^ (j in A)
                    )
                if len(blocks) < 4:
                    continue
                missing = [s for s in exterior if not s & A]
                mm = [
                    sum(1 << j for j, s in enumerate(missing) if i in s)
                    for i in sorted(neighbours)
                ]
                gram = [
                    sum(((u & v).bit_count() % 2) << j for j, v in enumerate(mm))
                    for u in mm
                ]
                assert rank(gram) == len(blocks) - 2
            cases += 1
            changed_cases += int(w != 0)
    print(
        "Incidence controls:",
        cases,
        "partitions including",
        changed_cases,
        "changed,",
        len(profiles),
        "size profiles",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    switch()
    five()
    changed()
