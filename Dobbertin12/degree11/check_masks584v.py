"""Orbits of the affine part of M for class I at w=584, see biased584v.md.

Prints one representative (mask, constant) of each orbit with m=512 and
wt(q0+M)=528, that is n=528 and u=496.  Adapted from check_masks576.py.
Requires NumPy 2."""
import numpy as np

NORMAL = 30
x = np.arange(1024)
wt = np.bitwise_count(x).astype(int)
q = ((wt + 1) // 2 - 1) % 2
L = (x & 1) * (1 ^ (np.bitwise_count(x & NORMAL).astype(int) & 1))
B = 1 ^ (wt & 3 == 3) ^ (wt >> 2 & 1)
assert B.sum() == 232 and q.sum() == 496
ms = {}
for i0 in range(2048):
    fp = np.bitwise_count(x & (i0 % 1024)).astype(int) % 2 ^ (i0 // 1024)
    ms[fp.tobytes()] = i0
# Twelve positions (x, parity x, 0) modulo complementation.
ys = x + wt % 2 * 1024
maps = []
for a, b1 in [(0, 11)] + [(i, i + 1) for i in range(1, 4)] + [(i, i + 1) for i in range(5, 10)]:
    y = ys ^ (((ys >> a) ^ (ys >> b1)) & 1) * ((1 << a) ^ (1 << b1))
    y = (y ^ (y >> 11) * 4095) % 1024
    assert sorted(y.tolist()) == list(range(1024))
    assert not (q[y] ^ q).any()
    # The change of L is affine, as required (the lookup below would fail otherwise).
    assert (L ^ L[y]).tobytes() in ms
    # The change of B is q0 times an affine word.
    change = B ^ B[y]
    assert not change[q == 0].any()
    assert any(np.array_equal(change, q * np.frombuffer(fp, dtype=x.dtype)) for fp in ms)
    maps.append(y)
seen = set()
cases = []
for j in range(2048):
    if j in seen:
        continue
    y = [j]
    for i in y:
        if i in seen:
            continue
        seen.add(i)
        M = L ^ np.bitwise_count(x & (i % 1024)).astype(int) % 2 ^ (i // 1024)
        y.extend([ms[(L ^ M[m0]).tobytes()] for m0 in maps])
    cases.append((j % 1024, j // 1024, int(M.sum()), int((q ^ M).sum()), len(set(y))))
assert sum(c[-1] for c in cases) == len(seen) == 2048
chosen = [c for c in cases if c[2] == 512 and c[3] == 528]
assert len(chosen) == 23 and sum(c[-1] for c in chosen) == 1020
for mask, b, m, u, k in chosen:
    print(mask, b)
