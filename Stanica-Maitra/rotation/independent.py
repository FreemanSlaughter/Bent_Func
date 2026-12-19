"""Small check for the independent-translations lemma in group.md (Python 3)."""

from itertools import combinations


def quartic_orbit(indices):
    return {sum(1 << ((j + i) % 7) for j in indices) for i in range(7)}


def main():
    orbits = [quartic_orbit(s) for s in combinations(range(7), 4)
              if sum(1 << j for j in s) == min(quartic_orbit(s))]
    assert len(orbits) == 5
    orbits.sort(key=min)
    assert list(map(min, orbits)) == [15, 23, 27, 29, 43]
    frequencies = [1, 3, 7]
    print("Monomial orbit leaders", list(map(min, orbits)))
    survivors = []
    for code in range(32):
        supports = set().union(*(o for i, o in enumerate(orbits) if code >> i & 1))
        signs = [(-1)**(sum((x & s) == s for s in supports) % 2) for x in range(128)]
        for a in frequencies:
            value = sum(v * (-1)**((a & x).bit_count() % 2)
                        for x, v in enumerate(signs))
            if value % 7 not in {0, 2, 5}:
                print(f"code {code:2d} fails at frequency {a:3d} with Walsh value {value:4d}")
                break
        else:
            survivors.append(code)
    assert survivors == [0]
    print("Survivors", survivors)


if __name__ == '__main__':
    main()
