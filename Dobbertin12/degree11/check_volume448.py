"""Integer checker for switched weight 544, u=448, n=528, pure y cubic. NumPy >= 2.0."""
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
rank4 = np.where(pc(all_words).min(1) == 12)[0]
assert len(rank4) == 868


def patterns(v):
    # Normalize m to L or 1+L by translation.
    m = L ^ int((Q ^ v ^ L[:, None]).sum() != 528)
    assert (Q ^ v ^ m[:, None]).sum() == 528
    groups = {}
    for t in ell[ell.sum(1) == 6]:
        index = 2*t + m
        count = tuple(np.bincount(index, minlength=4))
        groups.setdefault(count, []).append(index)
    return groups


def final_tests(cost, index, bound):
    # cost[e, affine mask], index=2*lambda + m
    off = np.where(index < 2)[0]
    spare = bound-int(cost.min(1).sum())
    prices = cost[off].reshape(-1, 2, 32).min(1)
    assert np.all(prices.argmin(1) == 0)
    gap = np.sort(prices, axis=1)[:, 1] - prices.min(1)
    assert min(gap)*4 > spare
    for other in range(32):
        slopes = np.where(index < 2, 0, other)
        choices = cost[np.arange(16)[:, None], slopes[:, None]+[0, 32]]
        even, odd = 0, 10000
        for x, y in choices:
            even, odd = min(even+x, odd+y), min(odd+x, even+y)
        assert odd > bound


def verify(v):
    # Coordinates b=(y_2,...,y_6), s=v.y. Two rows indexed by s.
    reorder = np.argsort(32*v + np.arange(64)//2)
    a = mask(A[reorder].reshape(2, 32))
    q = mask(Q[reorder].reshape(2, 32))
    domain = (~q)[:, None, None]
    f = a[:, None, None] ^ all_words
    k = pc(f & domain)
    groups = patterns(v)
    rows = np.array(list(groups))
    bound = 120
    minimum, passed = 9999, 0

    tested = 0
    q0 = Q[reorder[:32]]
    assert not q0[0]
    qpolar = np.where(pc(all_words ^ mask(q0)).min(1)==0)[0]
    assert len(qpolar) == 1 and qpolar[0]
    def test(g, cost):
        nonlocal minimum, passed, tested
        totals = cost.min(axis=2).T @ rows.T
        minimum = min(minimum, int(totals.min()))
        for i, j in zip(*np.where(totals <= bound)):
            for index in groups[tuple(rows[j])]:
                passed += 1
                assert g[i] == 0 or g[i] == qpolar[0]
                if g[i] == 0:
                    tested += 1
                    final_tests(cost[index, i], index, bound)

    flip = [1, 0]
    b = k.min(2)[flip]
    for p in rank4:
        # The first two rows have T=0. The last two have T=P.
        g = np.arange(1024)
        cheap = np.vstack([7*(k.min(2)+b[:, g ^ p]), k.min(2)+7*b])
        g = np.where((cheap.T @ rows.T).min(1) <= bound)[0]
        if not len(g):
            continue
        translates = all_words[p, pc(all_words[p]) == 12]
        assert len(translates) == 16
        overlap = np.maximum.reduce([pc(f[:, g] & domain & u) for u in translates])
        zero = 7*k[:, g] + 7*b[:, g ^ p, None]
        other = np.minimum(7*k[:, g]-6*overlap, np.maximum(24+k[:,g],7*k[:,g]-72)) + 7*b[:, g, None]
        test(g, np.vstack([zero, other]))
    print('v hits', int(v @ A), 'minimum', minimum, 'passed local bound', passed,
          'tested at g=0', tested, 'survivors 0', flush=True)
    return minimum, passed, tested


for v, low in zip([Y[0], Y[0]^Y[1], Y[0]^Y[1]^Y[2]], [88, 88, 76]):
    assert verify(v) == (low, 32, 16)
