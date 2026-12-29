#!/usr/bin/env python3
"""Verify the designs for Polujan's Problem 3.69 and sample links for 3.65.

Python 3.10+, standard library only. All checks run even under python -O.
"""
from collections import Counter
from itertools import combinations


def check(condition, message):
    if not condition:
        raise ValueError(message)


def check_pairs(blocks, n, multiplicity):
    counts = Counter(pair for block in blocks for pair in combinations(block, 2))
    check(all(counts[p] == multiplicity for p in combinations(range(n), 2)),
          f"Incorrect pair multiplicity for {n} points")


def check_cyclic():
    """Develop four blocks modulo 15, fixing point 15 (infinity)."""
    base = [(15, 0, 1, 3), (0, 2, 5, 9), (0, 1, 4, 9), (0, 1, 5, 7)]
    blocks = {tuple(sorted(15 if x == 15 else (x + j) % 15 for x in b))
              for b in base for j in range(15)}
    check(len(blocks) == 60, "Expected 60 distinct cyclic blocks")
    check_pairs(blocks, 16, 3)
    triples = [set(block) - {15} for block in blocks if 15 in block]
    check(len(triples) == 15, "Wrong number of triples at infinity")
    for five in combinations(triples, 5):
        check(len(set.union(*five)) < 15, "Found five disjoint triples")
    print("Cyclic: 60 blocks, all 120 pairs have multiplicity 3")
    print("No five disjoint triples at infinity among 3003 choices")


# On six bits, a point x + 8*y represents two columns in F_2^3, low bit first.
# Addition of points is XOR. U consists of pairs with both third entries zero.
V = range(64)
U = {x + 8*y for x in range(4) for y in range(4)}
WITNESS = {(0, 8, 16, 24), (0, 6, 8, 14), (6, 14, 16, 24)}


def dot(x, y):
    return (x & y).bit_count() % 2


def matrix(y):
    """Multiply y by the matrix with rows (010), (111), (011)."""
    return dot(0b010, y) + 2*dot(0b111, y) + 4*dot(0b110, y)


def check_walsh(values, space, magnitude):
    # Both spaces are coordinate subspaces, so the same set indexes characters.
    for u in space:
        total = sum((-1)**(values[v] + dot(u, v)) for v in space)
        check(abs(total) == magnitude, f"Wrong Walsh magnitude at {u}")


def flats(values):
    """Enumerate blocks directly from zero sums of four graph points."""
    blocks = set()
    for x, y, z in combinations(V, 3):
        t = x ^ y ^ z
        if t > z and values[x] ^ values[y] ^ values[z] ^ values[t] == 0:
            blocks.add((x, y, z, t))
    return blocks


def check_links(values, m):
    """For 3.65, check the link at every point off this particular graph."""
    graph = {x + 64*values[x] for x in V}
    outside = set(range(64 << m)) - graph
    for z in outside:
        left = {p for p in graph if (p & 63) != (z & 63)}
        neighbors = {p: {q for q in graph if p ^ q ^ z in graph} for p in graph}
        for p, row in neighbors.items():
            expected = (64 >> m) if p in left else 0
            check(len(row) == expected and p not in row, f"Bad link degree at {z}")
        stack = [left.pop()]
        while stack:
            new = neighbors[stack.pop()] & left
            stack.extend(new)
            left -= new
        check(not left, f"Disconnected link at {z}")
    return len(outside)


def translates(planes):
    return {tuple(sorted(x ^ v for v in plane)) for x in V for plane in planes}


def switch(q, original):
    def transvection(v):
        # t(v) = v + B_Q(v,e)e with e = (1,0), encoded by 1.
        return v ^ (q[v] ^ q[1] ^ q[v ^ 1] ^ q[0])

    old = {block for block in original if block[0] == 0 and set(block) <= U}
    new = {tuple(sorted(map(transvection, plane))) for plane in old}
    for planes in (old, new):
        counts = Counter(v for plane in planes for v in plane if v)
        check(counts == Counter(U - {0}), "Directions do not partition U minus zero")
    check(len(old & new) == 1, "Expected one unchanged direction")
    removed = translates(old)
    check(removed <= original, "Missing original translates")
    switched = (original - removed) | translates(new)
    check(len(original - switched) == len(switched - original) == 64,
          "Expected exactly 64 replacements")
    return switched


def rank(rows):
    """Binary elimination on bit-packed rows."""
    pivots = {}
    for row in rows:
        while row:
            p = row.bit_length() - 1
            if p not in pivots:
                pivots[p] = row
                break
            row ^= pivots[p]
    return len(pivots)


def check_design(label, blocks, size, multiplicity, expected_rank):
    check(len(blocks) == size, f"{label}: incorrect block count")
    check_pairs(blocks, 64, multiplicity)
    r = rank(sum(1 << x for x in block) for block in blocks)
    check(r == expected_rank, f"{label}: wrong incidence rank")
    print(f"{label}: {size} blocks, all 2016 pairs have multiplicity {multiplicity}, rank {r}")


def main():
    check_cyclic()
    q = [dot(v & 7, v >> 3) for v in V]
    r = [dot(v & 7, matrix(v >> 3)) for v in V]
    qr = [a + 2*b for a, b in zip(q, r)]
    for f in (q, r, [a ^ b for a, b in zip(q, r)]):
        check_walsh(f, V, 8)
        check_walsh(f, U, 4)
    print("Q, R, Q+R: Walsh magnitudes 8 on V and 4 on U")
    big, original = flats(q), flats(qr)
    switched = switch(q, original)
    check(original < big and switched < big, "Subdesign inclusion failed")
    check_design("VF(Q)", big, 5040, 15, 56)
    check_design("VF(Q,R)", original, 2352, 7, 55)
    check_design("Switched", switched, 2352, 7, 56)
    check(WITNESS <= big - switched, "An obstruction block is missing")
    points = Counter(x for block in WITNESS for x in block)
    check(len(WITNESS) == 3 and all(c == 2 for c in points.values()),
          "Invalid parity obstruction")
    print("Three excluded blocks give a parity contradiction")
    for name, values, m in (("Q", q, 1), ("(Q,R)", qr, 2)):
        count = check_links(values, m)
        print(f"{name}: all {count} links connected after deletion of the isolated vertex")


if __name__ == "__main__":
    main()
