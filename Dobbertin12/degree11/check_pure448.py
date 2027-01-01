"""Integer checker for switched weight 544, u=448, n=496, pure y cubic. NumPy >= 2.0."""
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



def walsh(x):
    x = x.copy()
    k = 1
    while k < len(x):
        z = x.reshape(-1, 2, k)
        a, b = z[:, 0].copy(), z[:, 1].copy()
        z[:, 0], z[:, 1] = a+b, a-b
        k *= 2
    return x


def patterns(v, first):
    # Normalize m to L or 1+L by translation.
    m = L ^ int((Q ^ v ^ L[:, None]).sum() != 496)
    assert (Q ^ v ^ m[:, None]).sum() == 496
    groups = {}
    for t in ([np.zeros(16, int)] if first else ell[ell.sum(1) == 6]):
        index = 2*t + m
        count = tuple(np.bincount(index, minlength=2 if first else 4))
        groups.setdefault(count, []).append(index)
    return groups


def final_tests(cost, m, bound, gi, reorder):
    remaining = int(bound - cost.min(axis=1).sum())
    cost = cost - cost.min(axis=1)[:, None]
    # Slope variation among the ten labels outside L would cost too much.
    off, on = np.where(L == 0)[0], np.where(L == 1)[0]
    assert np.all(cost[off] == cost[off[0]]) and np.all(cost[on] == cost[on[0]])
    prices = cost[off[0]].reshape(2, 32).min(0)
    assert 4*sorted(prices)[1] > remaining
    opt = int(prices.argmin())
    count = 0
    for other in range(32):
        slopes = np.where(L, other, opt)
        prices = cost[np.arange(16)[:, None], slopes[:, None] + np.array([0, 32])]
        low = prices.min(axis=1)
        if low.sum() > remaining:
            continue
        chosen = [0]*16

        def visit(i, left, parity):
            nonlocal count
            if i == 16:
                if not parity:
                    return
                count += 1
                word = (all_words[gi, chosen, None] >> np.arange(32)) & 1
                exponent = A[reorder].reshape(2, 32)[m] ^ word ^ L[:, None]
                u = np.zeros((16, 2, 32), dtype=int)
                u[np.arange(16), m] = (1-2*exponent) * Q[reorder].reshape(2, 32)[m]
                assert abs(u).sum() == 216
                delta = 64*216 - 4*np.maximum(abs(walsh(u.ravel()))-16, 0).sum()
                assert delta > 1536 + left*32
                return
            for h in range(2):
                extra = prices[i, h]-low[i]
                if extra <= left:
                    chosen[i] = slopes[i] + 32*h
                    visit(i+1, left-extra, parity ^ h)

        visit(0, remaining-low.sum(), 0)
    return count


def verify(v, first):
    # Coordinates b=(y_2,...,y_6), s=v.y. Two rows indexed by s.
    reorder = np.argsort(32*v + np.arange(64)//2)
    a = mask(A[reorder].reshape(2, 32))
    q = mask(Q[reorder].reshape(2, 32))
    domain = (~q)[:, None, None]
    f = a[:, None, None] ^ all_words
    k = pc(f & domain)
    groups = patterns(v, first)
    rows = np.array(list(groups))
    bound = 108 if first else 204
    minimum, passed = 9999, 0

    tested = 0
    def test(g, cost):
        nonlocal minimum, passed, tested
        totals = cost.min(axis=2).T @ rows.T
        minimum = min(minimum, int(totals.min()))
        for i, j in zip(*np.where(totals <= bound)):
            for index in groups[tuple(rows[j])]:
                passed += 1
                tested += final_tests(cost[index, i], index % 2, bound, g[i], reorder)

    flip = [1, 0]
    if first:
        # C|ker v nonzero. Enumerate all directions of affine planes.
        number = 0
        for translates in planes():
            assert len(translates) == 8
            number += 1
            overlap = np.maximum.reduce([pc(f & domain & u) for u in translates])
            b = np.minimum.reduce([pc((f ^ u) & domain).min(2) for u in translates])
            cost = np.minimum(7*k-6*overlap, np.maximum(24+k,7*k-24)) + 7*b[flip, :, None]
            test(np.arange(1024), cost)
        assert number == 155
    else:
        b = k.min(2)[flip]
        for p in rank2:
            # The first two rows have T=0. The last two have T=P.
            g = np.arange(1024)
            cheap = np.vstack([7*(k.min(2)+b[:, g ^ p]), k.min(2)+7*b])
            g = np.where((cheap.T @ rows.T).min(1) <= bound)[0]
            if not len(g):
                continue
            translates = all_words[p, pc(all_words[p]) == 8]
            assert len(translates) == 4
            overlap = np.maximum.reduce([pc(f[:, g] & domain & u) for u in translates])
            zero = 7*k[:, g] + 7*b[:, g ^ p, None]
            other = np.minimum(7*k[:, g]-6*overlap, np.maximum(48+k[:,g],7*k[:,g]-48)) + 7*b[:, g, None]
            test(g, np.vstack([zero, other]))
    print('case', 1 if first else 2, 'v hits', int(v @ A), 'minimum', minimum,
          'passed local bound', passed, 'survivors 0', flush=True)
    print("tested", tested)
    return minimum, passed, tested


for first, table in [(True, [(48, 70, 0), (48, 70, 0), (52, 88, 0)]),
                     (False, [(76, 30, 720), (76, 30, 720), (136, 4, 96)])]:
    for v, expected in zip([Y[0], Y[0]^Y[1], Y[0]^Y[1]^Y[2]], table):
        assert verify(v, first) == expected
