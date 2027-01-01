"""Integer checker for switched weight 544, u=512, pure y cubic. NumPy >= 2.0."""
from itertools import combinations
import numpy as np


def bits(d):
    return (np.arange(1 << d)[None, :] >> np.arange(d)[:, None]) & 1


def mask(words):
    """Last axis encodes one five-bit truth table."""
    return (words.astype(np.uint32) @ (np.uint32(1) << np.arange(32, dtype=np.uint32)))


def pc(words):
    return np.bitwise_count(words).astype(np.int16)


E, Y, B = bits(4), bits(6), bits(5)
L = np.isin(E.sum(0), [0, 3, 4]).astype(int)
A = np.isin(Y.sum(0), [0, 5, 6]).astype(int)
Q = ((Y.sum(0)+1)//2) % 2
alpha = E[0]
ell = L ^ ((E.T @ E) % 2)
ell = np.vstack([ell, 1 ^ ell])
assert sorted(ell.sum(1)) == [6]*16 + [10]*16
# The 1024 homogeneous quadratic masks and all 64 affine masks in b.
G = mask((bits(10).T @ np.array([x*y for x, y in combinations(B, 2)])) % 2)
aff = mask((B.T @ B) % 2)
aff = np.r_[aff, ~aff]
all_words = G[:, None] ^ aff
rank2 = np.where(pc(all_words).min(1) == 8)[0]
assert len(rank2) == 155


def planes():
    for i, j in combinations(range(1, 32), 2):
        if i ^ j > j:
            p = np.isin(np.arange(32), [0, i, j, i ^ j])
            yield np.unique(mask(p[np.arange(32)[:, None] ^ np.arange(32)]))


def patterns(v, first):
    n = (v ^ Q ^ alpha[:, None] ^ ell[:, :, None]).sum((1, 2))
    # Keep one representative of m under translations fixing alpha.
    perms = np.arange(16) ^ np.arange(0, 16, 2)[:, None]
    groups = {}
    for m in ell[n == 528]:
        if any(tuple(m[p]) < tuple(m) for p in perms):
            continue
        for t in ([np.zeros(16, int)] if first else ell[ell.sum(1) == 6]):
            index = 4*t + 2*alpha + m
            count = tuple(np.bincount(index, minlength=4 if first else 8))
            groups.setdefault(count, []).append(index)
    return groups


def feasible(cost, m, bound):
    """Test all affordable affine masks with constrained slopes and odd constants."""
    remaining = int(bound - cost.min(axis=1).sum())
    cost = cost - cost.min(axis=1)[:, None]
    allowed = [np.where(row <= remaining)[0].tolist() for row in cost]
    # Express the sixteen points (1,m,e) in a six-element basis.
    x = 32 + 16*m + np.arange(16)
    basis, chosen, order = {0: 0}, [], []
    for i in sorted(range(16), key=lambda i: len(allowed[i])):
        if x[i] in basis:
            continue
        new = {j ^ x[i]: c | (1 << len(chosen)) for j, c in basis.items()}
        basis.update(new)
        chosen.append(i)
        order.append(i)
        order.extend(j for j in range(16) if x[j] in new and j != i)
    assert len(chosen) == 6 and len(order) == 16
    dependencies = [[i for k, i in enumerate(chosen) if basis[y] >> k & 1] for y in x]
    cost = cost.tolist()
    slope = [0]*16

    def visit(r, left, parity):
        if r == 16:
            return parity == 1
        j = order[r]
        if j in chosen:
            choices = allowed[j]
        else:
            s = 0
            for i in dependencies[j]:
                s ^= slope[i]
            choices = (s, s+32)
        for h in choices:
            if cost[j][h] > left:
                continue
            slope[j] = h & 31
            if visit(r+1, left-cost[j][h], parity ^ (h >> 5)):
                return True
        return False

    return visit(0, remaining, 0)


def verify(v, first):
    # Coordinates b=(y_2,...,y_6), s=v.y. Four rows indexed by 2 alpha + s.
    reorder = np.argsort(32*v + np.arange(64)//2)
    a = mask(A[reorder].reshape(2, 32))[[0, 1, 0, 1]]
    q = mask(Q[reorder].reshape(2, 32))
    domain = np.r_[~q, q][:, None, None]
    f = a[:, None, None] ^ all_words
    k = pc(f & domain)
    groups = patterns(v, first)
    rows = np.array(list(groups))
    bound = 116 if first else 212
    minimum, passed = 9999, 0

    def test(g, cost):
        nonlocal minimum, passed
        totals = cost.min(axis=2).T @ rows.T
        minimum = min(minimum, int(totals.min()))
        for i, j in zip(*np.where(totals <= bound)):
            for index in groups[tuple(rows[j])]:
                passed += 1
                assert not feasible(cost[index, i], index % 2, bound), (g[i], index)

    flip = [1, 0, 3, 2]
    if first:
        # C|ker v nonzero. Enumerate all directions of affine planes.
        number = 0
        for translates in planes():
            assert len(translates) == 8
            number += 1
            overlap = np.maximum.reduce([pc(f & domain & u) for u in translates])
            b = np.minimum.reduce([pc((f ^ u) & domain).min(2) for u in translates])
            cost = np.minimum(7*k-6*overlap, 24+k) + 7*b[flip, :, None]
            test(np.arange(1024), cost)
        assert number == 155
    else:
        b = k.min(2)[flip]
        for p in rank2:
            # The first four rows have T=0. The last four have T=P.
            g = np.arange(1024)
            cheap = np.vstack([7*(k.min(2)+b[:, g ^ p]), k.min(2)+7*b])
            g = np.where((cheap.T @ rows.T).min(1) <= bound)[0]
            if not len(g):
                continue
            translates = all_words[p, pc(all_words[p]) == 8]
            assert len(translates) == 4
            overlap = np.maximum.reduce([pc(f[:, g] & domain & u) for u in translates])
            zero = np.minimum(7*k[:, g], 96+k[:, g]) + 7*b[:, g ^ p, None]
            other = np.minimum(7*k[:, g]-6*overlap, 48+k[:, g]) + 7*b[:, g, None]
            test(g, np.vstack([zero, other]))
    print('case', 1 if first else 2, 'v hits', int(v @ A), 'minimum', minimum,
          'passed local bound', passed, 'survivors 0', flush=True)
    return minimum, passed


for case, table in [(True, [(60, 220), (60, 220), (96, 48)]),
                    (False, [(188, 330), (188, 330), (208, 100)])]:
    for v, pair in zip([Y[0], Y[0]^Y[1], Y[0]^Y[1]^Y[2]], table):
        assert verify(v, case) == pair
