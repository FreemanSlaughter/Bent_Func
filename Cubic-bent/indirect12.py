"""Check the 12-variable example against the classical indirect sum.
Run python3 -B indirect12.py. No dependencies beyond the adjacent verify51.py.
"""
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
import re

from verify51 import anf, comb, null


def check():
    # The one-page handout specifies h_12 independently as a 220-bit mask.
    tex = Path(__file__).with_name("reproduce.tex").read_text()
    fields = re.findall(r"\\texttt\{([0-9a-f]{55})\}", tex)
    assert len(fields) == 1
    mask = int(fields[0], 16)
    terms = [t for j, t in enumerate(combinations(range(12), 3)) if mask >> j & 1]
    assert len(terms) == 121 and terms == anf(12)

    # f is cubic. The polar of D_u f is T(u,-,-). Periods are precisely
    # the vectors in its radical on which D_u f agrees with D_u f(0).
    N = 1 << 12
    f = [0] * N
    T = [[0] * 12 for _ in range(12)]
    for term in terms:
        f[sum(1 << j for j in term)] = 1
        for a, b, c in permutations(term):
            T[a][b] ^= 1 << c
    for j in range(12):
        for x in range(N):
            if x >> j & 1:
                f[x] ^= f[x ^ (1 << j)]

    periods = {}
    for u in range(1, N):
        radical = null([comb(row, u) for row in T], 12)
        candidates = (comb(radical, j) for j in range(1 << len(radical)))
        periods[u] = {v for v in candidates if f[u ^ v] ^ f[v] == f[u] ^ f[0]}

    sizes = Counter(map(len, periods.values()))
    assert sizes == {2: 1024, 8: 2560, 32: 400, 128: 100, 512: 11}
    W = {u for u in periods if len(periods[u]) >= 64}
    incidence = Counter(len(periods[u] & W) for u in W)
    assert incidence == {31: 56, 39: 32, 47: 16, 111: 7}
    print("12-variable mask verified. Period sizes and counts", sorted(sizes.items()))
    print("Intersection sizes and counts", sorted(incidence.items()))
    for a in (6, 8, 10):
        b = 12 - a
        # A and B must have dimensions a-1 and b, with A intersect B = 0.
        # Each nonzero v in B must have A + <v> in its period space.
        V = {v for v in periods if len(periods[v]) >= 1 << a}
        if len(V) >= (1 << b) - 1:
            # Each nonzero u in A needs B + <u> in its period space.
            U = {u for u in periods if len(periods[u]) >= 1 << (b + 1)
                 and len(periods[u] & V) >= (1 << b) - 1}
            assert len(U) < (1 << (a - 1)) - 1
            print(f"{a}+{b} split excluded. {len(U)} candidates for {(1 << (a-1))-1} directions.")
        else:
            print(f"{a}+{b} split excluded. {len(V)} candidates for {(1 << b)-1} directions.")


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Please enable assertions.')
    check()
