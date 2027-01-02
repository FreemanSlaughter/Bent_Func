"""Numerical checks for the b279 exclusion. See fl704.md for the phase cover."""
from itertools import combinations, product
from pathlib import Path

# Quadratic bits in order of increasing two-element mask. The proof needs only
# that the full phase cover at D>=324 is contained in this list up to equivalence.
PHASES = (70643623936000, 137716580864, 72568038371936, 72842916278880,
          577945736448, 990363258016, 17592188214032, 17592188215056)
ALL = 2047
DEG = [[] for _ in range(12)]
for x in range(2048):
    DEG[x.bit_count()].append(x)


def rank(rows):
    basis = {}
    for x in rows:
        while x:
            j = x.bit_length()
            if j not in basis:
                basis[j] = x
                break
            x ^= basis[j]
    return len(basis)


def walsh(m):
    s = [(-1)**sum(x & a == a for a in m) for x in range(2048)]
    for d in DEG[1]:
        for x in range(2048):
            if not x & d:
                s[x], s[x^d] = s[x]+s[x^d], s[x]-s[x^d]
    return s


def phase_data(m):
    # Products of distinct monomials give the terms of C in degrees 5,6.
    long_terms = [a | b for a,b in combinations(m,2) if (a | b).bit_count() >= 5]
    moment = [sum(h | x == ALL for h in long_terms) % 2 for x in range(2048)]
    def gram(i,j):
        rows = sum(DEG[:i+1], [])
        cols = sum(DEG[:j+1], [])
        return rank(sum(moment[a|b] << p for p,b in enumerate(cols)) for a in rows)
    floor = gram(3,3) + 2*(1 + gram(2,4) - gram(2,3))
    # x and t are the label bits, the other nine bits are the fiber coordinates.
    ranks = []
    for label in (0, 1, 1024, 1025):
        pairs = [a & 1022 for a in m
                 if a & 1025 & ~label == 0 and (a & 1022).bit_count() == 2]
        rows = []
        for h in DEG[1][1:-1]:
            row = 0
            for a in pairs:
                if a & h:
                    row ^= a ^ h
            rows.append(row)
        ranks.append(rank(rows))
    return floor, sorted(ranks), sorted((abs(y) for y in walsh(m)), reverse=True)


def phase_check():
    n, *m = map(int, Path(__file__).with_name("boundary704_models.txt")
                .read_text().splitlines()[279].split())
    assert n == 11 and m == [0,1,2,3,4,5,6,7,641,1048,1120,1280,1281,1664]
    a = [i for i in m if i.bit_count() == 3]
    g = [i | j for i,j in combinations(a,2) if not i & j]
    assert all(t & 1025 == 1025 for t in g)
    assert rank(sum(1 << (t | b) for t in g if not t & b) for b in DEG[1]) == 9
    print("Phase mask, four ranks, moment floor, cap on e at D=336")
    for p in PHASES:
        q = a + [t for i,t in enumerate(DEG[2]) if (p >> i) & 1]
        c, ranks, w = phase_data(q)
        assert min(ranks) >= 6 and all(x % 32 == 0 for x in w)
        assert w[1024] <= 64
        assert sum((x//32) % 2 for x in w) in (0,1024,2048)
        cap = sum(w[:1024+336//2])//32 - 128 - 4*336
        assert cap < 3*c
        print(p, *ranks, c, cap)


def weights():
    # Nonconstant restrictions of ranks 2,4,6,8. The independent e coefficient
    # on one or three labels forces balance on precisely those chosen labels.
    profiles = set()
    for h in (4,6):
        ranks = (2,2,h,8)
        for flags in product(range(2), repeat=4):
            if sum(flags) % 2 == 0:
                continue
            allowed = [(256,) if f else (256-(256 >> (r//2)),256,256+(256 >> (r//2)))
                       for f,r in zip(flags,ranks)]
            for sections in product(*allowed):
                if 704 <= sum(sections) < 768:
                    profiles.add((h, sections, flags[3]))
    print("Ranks and weights below 768 with the rank-eight graph flag")
    for h, w, f in sorted(profiles):
        print((2,2,h,8), w, f)
        assert sum(w) in (704,736,752)
        assert w[:2] == (128,128)
        if sum(w) < 752:
            assert f
        if sum(w) == 704:
            assert h == 4 and w[2] == 192


def charges():
    for a,b in product(range(3), repeat=2):
        inactive = 8*(8-2**a-2**b)
        assert inactive + (16 if a+b else 0) + (16 if a+b == 3 else 20 if a+b == 4 else 0) >= 36
        assert inactive + (16 if a+b else 0) >= 16
        assert inactive + (8 if a+b else 0) >= 8
    for w,b in ((704,24),(736,0)):
        assert 1 + 7*w//16 + 3*b//4 > 322
    for w,b in ((704,36),(736,16),(752,8),(768,0)):
        assert 1 + 7*w//16 + 3*b//4 > 334
    assert 3*256 > 1920-4*324
    print("All inactive weight and defect comparisons pass.")


if __name__ == "__main__":
    assert __debug__
    phase_check()
    weights()
    charges()
