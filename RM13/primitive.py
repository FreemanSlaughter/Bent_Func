"""Checks for the count of individual words in nine switched EA classes.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import prod
from switch import BASE, SEEDS, bent_masks, signs


def main():
    if not __debug__:
        raise SystemExit("Enable assertions to run the checks.")
    # Multiplication by X and squaring in F2[X]/(X^3+X+1).
    scale = tuple((x << 1) ^ (11 if x & 4 else 0) for x in range(8))
    square = tuple((x & 1) ^ (4 if x & 2 else 0) ^ (6 if x & 4 else 0)
                   for x in range(8))
    permutations = {tuple(range(8))}
    while True:
        new = permutations | {tuple(g[p[i]] for i in range(8))
                              for p in permutations for g in (scale, square)}
        if new == permutations:
            break
        permutations = new
    assert len(permutations) == 21
    f = signs(int(SEEDS[0], 16), 2048)
    for p in permutations:
        assert all(p[x ^ y] == p[x] ^ p[y] for x in range(8) for y in range(8))
        for x, a in enumerate(f):
            y = p[x & 7] + 8*p[(x >> 3) & 7] + 64*p[(x >> 6) & 7] + (x & 1536)
            assert f[y] == a
    count = 0
    for mask in bent_masks():
        D = signs(mask ^ BASE, 16)
        if any(all(D[i] == D[i ^ h] for i in range(16)) for h in (4, 8, 12)):
            continue
        active = [s for s in range(4) if len(set(D[s::4])) == 2]
        assert len(active) >= 3
        count += 1
    assert count == 720
    order = (1 << 27)*prod(8192-(1 << j) for j in range(13))
    print("Primitive masks", count)
    print("Words", order*count//(252*24))


if __name__ == "__main__":
    main()
