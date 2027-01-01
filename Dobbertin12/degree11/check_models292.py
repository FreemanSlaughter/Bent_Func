#!/usr/bin/env python3
"""Independent brute-force checks of the 26 representatives in model292.hpp.

Everything is recomputed from the monomial lists with NumPy integer arithmetic:
weights, algebraic normal forms, signed transforms and their invariants, the
congruences used in form292.md, a light nonsingular eight-flat, and the count of
unmatched pairs on each hyperplane. See form292.md.

With two arguments, a model file of the same format and its weight, the same
checks run on that list, for example: check_models292.py model296.hpp 296.
A third argument replaces the bound 62 for the lightest nonsingular eight-flat.
All arrays are signed 64-bit integers. No unsigned arithmetic is used.
"""
import re
import sys
from pathlib import Path

import numpy as np

N = 10
SIZE = 1 << N
PAIRMASK = 341  # bits 0,2,4,6,8
QUAD_WEIGHTS8 = {0, 64, 96, 112, 120, 128, 136, 144, 160, 192, 256}


def popcount(a):
    a = np.asarray(a, dtype=np.int64)
    c = np.zeros_like(a)
    for i in range(N):
        c += (a >> i) & 1
    return c


X = np.arange(SIZE, dtype=np.int64)
WHOLE = popcount(X & (X >> 1) & PAIRMASK)
Q = WHOLE & 1                      # sum of the five adjacent pairs
GAMMA = (WHOLE >> 1) & 1           # sum of products of two whole pairs
SWAP = ((X & PAIRMASK) << 1) | ((X >> 1) & PAIRMASK)   # vector representing a covector


def pairing(a, b):
    return popcount(SWAP[a] & b) & 1


def walsh(v):
    v = np.array(v, dtype=np.int64)
    h = 1
    while h < SIZE:
        v = v.reshape(-1, 2, h)
        v = np.concatenate((v[:, 0] + v[:, 1], v[:, 0] - v[:, 1]), axis=1).reshape(-1)
        h *= 2
    return v


def anf(table):
    a = np.array(table, dtype=np.int64) & 1
    for i in range(N):
        bit = 1 << i
        upper = (X & bit) != 0
        a[upper] ^= a[X[upper] ^ bit]
    return a


def load_models(path):
    text = Path(path).read_text()
    count = int(re.search(r"mon\[(\d+)\]", text).group(1))
    body = text[text.index("mon["):]
    rows = re.findall(r"\{([-0-9, ]+)\}", body)
    models = []
    for row in rows:
        vals = [int(t) for t in row.split(",") if t.strip()]
        assert vals[-1] == -1
        models.append(vals[:-1])
    assert models[0] == [] and len(models) == count
    return models[1:]


def truth(monomials):
    b = GAMMA.copy()
    for m in monomials:
        b ^= ((X & m) == m).astype(np.int64)
    return b


def main():
    here = Path(__file__).resolve().parent
    name = sys.argv[1] if len(sys.argv) > 1 else "model292.hpp"
    weight = int(sys.argv[2]) if len(sys.argv) > 2 else 292
    cutoff = int(sys.argv[3]) if len(sys.argv) > 3 else 62
    assert weight % 4 == 0
    models = load_models(here / name)
    assert int(Q.sum()) == 496
    # The standard form is its own inverse: the pairing above is the polar of Q.
    a, b = np.meshgrid(X, X, indexing="ij")
    polar = (Q[a ^ b] ^ Q[a] ^ Q[b]) & 1
    assert np.array_equal(polar, pairing(a, b))
    keys = []
    finer = []
    for idx, mons in enumerate(models, start=1):
        assert all(0 <= m < SIZE and int(popcount(m)) <= 3 for m in mons)
        assert len(set(mons)) == len(mons)
        B = truth(mons)
        assert int(B.sum()) == weight
        # Degree four with fourth part the divided square.
        co = anf(B)
        deg = popcount(X)
        assert not co[deg > 4].any()
        assert np.array_equal(co[deg == 4], (WHOLE[deg == 4] == 2).astype(np.int64))
        # Signed transform and the invariant of check_form292.cpp.
        sign = 1 - 2 * Q
        D = sign * walsh(B * sign)
        key = int((D ** 4 + D ** 3).sum())
        finer.append(tuple(int(v) for v in np.sort(D)))
        keys.append(key)
        # Indicator transform. Hyperplane weights (weight+H)/2 are divisible by four.
        H = walsh(B)
        assert H[0] == weight and np.all((H[1:] + weight) % 8 == 0)
        # The second digit (H+3w)/8 is a quadratic form with polar the inverse of Q.
        eps = ((H + 3 * weight) // 8) & 1
        eps[0] = 0
        assert np.array_equal((eps[a ^ b] ^ eps[a] ^ eps[b]) & 1, pairing(a, b))
        # Nonsingular eight-flats: all weights are two modulo four, and one is at most 62.
        hyp = pairing(a, b) == 1
        best = 10 ** 9
        for s1 in (1, -1):
            for s2 in (1, -1):
                w4 = weight + s1 * H[a] + s2 * H[b] + s1 * s2 * H[a ^ b]
                assert np.all(w4[hyp] % 16 == 8)
                best = min(best, int(w4[hyp].min()) // 4)
        assert best <= cutoff
        # Unmatched pairs on a hyperplane form the support of an eight-bit quadratic.
        # Its weight m is the mean square of the 256 split differences.
        msets = set()
        for c in range(1, SIZE):
            v = int(SWAP[c])
            par_c = popcount(X & c) & 1
            partner = X ^ v
            unmatched = (B != B[partner])
            others = X[pairing(c, X) == 1]
            for j in (0, 1):
                on = par_c == j
                m_direct = int((unmatched & on).sum()) // 2
                delta = (H[others] + (1 - 2 * j) * H[others ^ c]) // 2
                total = int((delta ** 2).sum())
                assert total == 512 * m_direct
                assert m_direct in QUAD_WEIGHTS8
                msets.add(m_direct)
        print(f"class {idx}: weight {weight}, monomials {len(mons)}, invariant {key}, "
              f"D range [{int(D.min())},{int(D.max())}], lightest nonsingular eight-flat {best}, "
              f"hyperplane pair counts {sorted(msets)}")
    # Classes sharing the invariant must differ in the sorted list of signed values.
    groups = {}
    for idx, key in enumerate(keys, start=1):
        groups.setdefault(key, []).append(idx)
    shared = [g for g in groups.values() if len(g) > 1]
    for g in shared:
        assert len({finer[i - 1] for i in g}) == len(g)
        print(f"classes {g} share the invariant and differ in the sorted signed values")
    if shared:
        print(f"{len(models)} representatives verified, signed value lists pairwise distinct")
    else:
        print(f"{len(models)} representatives verified, invariants pairwise distinct")
    return 0


if __name__ == "__main__":
    sys.exit(main())
