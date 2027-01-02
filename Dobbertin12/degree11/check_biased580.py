"""Templates and budgets for biased parity at weight 580. See biased580.md.

    python3 check_biased580.py

This checks only the setup. The biased comparison itself is not carried out.
"""
from collections import Counter

import numpy as np

from check_balanced580 import X, cnt, setup


def rank(f):
    """Rank of the polar of a ten-bit word of degree at most two."""
    unit = [1 << k for k in range(10)]
    rows = [sum(int(f[0] ^ f[a] ^ f[b] ^ f[a ^ b]) << j for j, b in enumerate(unit) if a != b) for a in unit]
    n = 0
    for bit in range(10):
        piv = next((v for v in rows if v >> bit & 1), None)
        if piv is None:
            continue
        n += 1
        rows = [v ^ piv if v >> bit & 1 else v for v in rows if v is not piv]
    return n


def template(cls, sign):
    """Values of (-1)^q0 Z* on the two slices for Z*=(-1)^(q+q0)(d-4z sign L)."""
    B, r, d, E, lab, gmax = setup(cls)
    L = (lab == 3).astype(np.int64)
    assert not ((d-r-4*B) % 8).any()
    out = []
    for z in (0, 1):
        J = B ^ (z*L)
        val = r*(d-4*z*sign*L)
        assert not ((val-1-4*J) % 8).any()
        out.append((J, val))
    return out, L, r


def main():
    # Class A. The template of b572.md with the new L.
    (s0, s1), L, r = template('A', 1)
    assert set(s0[1][s0[0] == 0].tolist()) == {1}
    E = np.flatnonzero((s1[0] == 0) & (s1[1] != 1)).tolist()
    assert E == [1, 65, 129, 257, 513] and set(s1[1][E].tolist()) == {-7}
    assert all(L[x] == 1 and cnt(np.array([x]))[0] <= 2 for x in E)
    assert all(set(s[1][s[0] == 1].tolist()) == {-3, 5} for s in (s0, s1))
    print('Class A: (-1)^q Z* is 1 on J=0 except -7 at z=1, x in', E)
    # Class B. The unsigned template fails on S. The sign (-1)^(1+x1) repairs it.
    (s0, s1), L, r = template('B', 1)
    bad = Counter(s1[1][(s1[0] == 0) & (s1[1] != 1)].tolist())
    assert bad == {-7: 50, 9: 12}
    (s0, s1), L, r = template('B', -(1-2*(X & 1)))
    E0 = np.flatnonzero((s0[0] == 0) & (s0[1] != 1)).tolist()
    E1 = np.flatnonzero((s1[0] == 0) & (s1[1] != 1)).tolist()
    assert E0 == [0] and set(s0[1][E0].tolist()) == {-7}
    assert E1 == [7, 15, 23, 39] and set(s1[1][E1].tolist()) == {-7}
    print('Class B: with Z*=(-1)^(q+q0)(d+4z(-1)^x1 L), (-1)^q Z* is 1 on J=0 except -7 at z=0, x in',
          E0, 'and at z=1, x in', E1)
    assert all(set(s[1][s[0] == 1].tolist()) == {-3, 5} for s in (s0, s1))
    # Polar ranks and the budget of the paired estimate at w=580.
    for cls in 'AB':
        B, r, d, E, lab, gmax = setup(cls)
        q0 = (r < 0).astype(int)
        L = (lab == 3).astype(int)
        assert (rank(q0), rank(L), rank(q0 ^ L)) == (10, 2, 8)
    budget = {(n, m, u): 152*n+63232-112*580-16*m-96*u
              for n in (496, 528) for m in (256, 512, 768) for u in (480, 512, 544)}
    assert all(v == 152*n-1728-16*m-96*u for (n, m, u), v in budget.items())
    assert max(v for (n, m, u), v in budget.items() if n == 496) == 23488
    assert max(v for (n, m, u), v in budget.items() if n == 528) == 28352
    for n in (496, 528):
        for m in (256, 512, 768):
            print('n', n, 'm', m, 'budgets at u=480,512,544:', [budget[n, m, u] for u in (480, 512, 544)])
    print('Setup for biased parity at weight 580 verified. The comparison is not carried out.')


if __name__ == '__main__':
    main()
