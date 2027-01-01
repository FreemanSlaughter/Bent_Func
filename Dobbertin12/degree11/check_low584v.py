"""Template and restriction facts for class I at w=584, see biased584v.md.

Requires NumPy 2.  Run with assertions enabled."""
from itertools import combinations
import numpy as np
from check_r10pairs import rank
from check_bal10 import definitions


def wt(x):
    return np.bitwise_count(x).astype(int)


NORMAL = 30                      # x2+x3+x4+x5
x = np.arange(1024)
y = np.arange(256)
lab = (x & 1) * 2 + wt(x & NORMAL) % 2
Y = np.array([x[lab == j] for j in range(4)])
assert np.all(Y ^ Y[:, 0, None] == Y[0])          # common linear coordinates
assert all(Y[0][i ^ j] == Y[0][i] ^ Y[0][j] for i in range(256) for j in (1, 2, 4, 8, 16, 32, 64, 128))
B, r, d, _ = definitions(464)
L = (lab == 2).astype(int)
q0 = (1 - r) // 2
assert np.array_equal(q0, ((wt(x) + 1) // 2 - 1) % 2) and np.array_equal(d, 2 * ((wt(x) + 1) // 2) - 5)
assert np.array_equal(L, (x & 1) * (1 ^ wt(x & NORMAL) % 2)) and L.sum() == 256
assert np.array_equal(B, 1 ^ (wt(x) & 3 == 3) ^ (wt(x) >> 2 & 1)) and B.sum() == 232
assert (B ^ L).sum() == 352 and q0.sum() == 496


def polar(f):
    return [sum(int(f[0] ^ f[1 << i] ^ f[1 << j] ^ f[(1 << i) | (1 << j)]) << j for j in range(10) if j != i)
            for i in range(10)]


# Both polars are nonsingular, equivalently the normals are orthogonal.
assert rank(polar(q0)) == 10 and rank(polar(q0 ^ L)) == 10 and rank(polar(L)) == 2
assert (q0 ^ L).sum() == 528          # at 576 this weight is 496

# Template, its exceptional points, and its spectrum on eleven bits.
slices = []
for z in (0, 1):
    t = r * (d - 4 * z * L)
    J = B ^ (z * L)
    assert np.all((t - 1 - 4 * J) % 8 == 0)
    assert np.array_equal(t[J == 0], 1 - 8 * (z * L * (wt(x) <= 2))[J == 0])
    slices.append(d - 4 * z * L)
template = np.concatenate(slices).astype(np.int64)
for i in range(11):
    p = template.reshape((-1, 2, 1 << i))
    a = p[:, 0, :].copy()
    p[:, 0, :] += p[:, 1, :]
    p[:, 1, :] = a - p[:, 1, :]
assert set(np.abs(template).tolist()) == {0, 1024}
spectrum = int((template != 0).sum())

# The six exceptional points and their Gram matrix on the label L=1.
EE = (wt(Y[2]) <= 2).astype(int)
assert sorted(Y[2][EE > 0].tolist()) == [1] + [1 + (1 << j) for j in range(5, 10)]
assert np.all(B[Y[2]][EE > 0] == 1)
ev = np.vstack([np.ones(256, int), y >> np.arange(8)[:, None] & 1])
gram = rank((((ev * EE) @ ev.T % 2) @ (1 << np.arange(9))).tolist())
assert EE.sum() == gram == 6

# On x1=0 the core is the pullback of the eight-bit word 1+sigma3+sigma4.
y8 = np.arange(256)
B8 = 1 ^ (wt(y8) & 3 == 3) ^ (wt(y8) >> 2 & 1)
assert B8.sum() == 46
half = x[(x & 1) == 0]
image = (half >> 1 & 255) ^ 255 * (half >> 9)
assert np.array_equal(B[half], B8[image]) and B[half].sum() == 92
for top in (0, 1):
    assert sorted(image[half >> 9 == top].tolist()) == list(range(256))

# Label weights and six-flat intersections.
BS = B[Y]
assert BS.sum(1).tolist() == [44, 48, 68, 72]
forms = wt(y[:, None] & y) % 2
count, best = 0, 0
for i, j in combinations(range(1, 256), 2):
    if i ^ j < j:
        continue
    v = forms[i] + 2 * forms[j]
    cells = np.bincount(v[BS[3] > 0], minlength=4)
    if i == 1 and j == 2:       # one direct count as a cross-check of the bincount
        direct = [sum(int(BS[3][p]) for p in range(256) if (p & 1) == a and (p >> 1 & 1) == b)
                  for b in (0, 1) for a in (0, 1)]
        assert cells.tolist() == direct
    best = max(best, int(cells.max()))
    count += 4
assert count == 43180 and best == 34
# Costs of a nonzero quadratic or lower word on the label x1=1, x2+x3+x4+x5=1.
assert min(64 - best, 96 - 2 * best, 112 - 72) == 28

print('template: nonzero coefficients', spectrum, 'all of magnitude 1024')
print('B label weights', BS.sum(1).tolist(), 'Gram rank', gram, 'six-flats', count, 'maximum intersection', best)
