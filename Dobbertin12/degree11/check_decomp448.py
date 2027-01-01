"""Integer checker for switched weight 544, u=448, n=528, decomposable y cubic. NumPy >= 2.0."""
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


from collections import Counter


def setup(v):
    m = L ^ int((Q ^ v ^ L[:, None]).sum() != 528)
    assert (Q ^ v ^ m[:, None]).sum() == 528
    order = np.argsort(32*v+np.arange(64)//2)
    a = mask(A[order].reshape(2, 32))
    q = mask(Q[order].reshape(2, 32))
    domain = (~q)[:, None, None]
    f = a[:, None, None] ^ all_words
    k = pc(f & domain)
    qp = np.where(pc(all_words ^ q[0]).min(1) == 0)[0]
    assert len(qp) == 1 and qp[0] > 0
    # Nonproportional case in the proof.
    assert np.array_equal(np.where((k[0].min(1) == 1) & (k[1].min(1) == 0))[0],
                          np.array([0, qp[0]]))
    assert np.all(k[:, 0, 1:] > np.array([3, 2])[:, None])
    for a in ell ^ L:
        for t in ell:
            if a.sum() == 8 and (a | t).sum() == 10:
                assert ((a | t)*m).sum() >= 3
    return m, order, domain, f, k, qp[0]


def delta(order, m, g, affines):
    extra = (all_words[g, affines, None] >> np.arange(32)) & 1
    exponent = A[order].reshape(2, 32)[m] ^ extra ^ L[:, None]
    u = np.zeros((16, 2, 32), dtype=int)
    u[np.arange(16), m] = (1-2*exponent)*Q[order].reshape(2, 32)[m]
    assert abs(u).sum() == 232
    return 64*232-4*np.maximum(abs(walsh(u.ravel()))-16, 0).sum()


def case1(data):
    m, order, domain, f, k, qp = data
    counts = np.bincount(m)
    results = [Counter(), Counter()]
    for tr in planes():
        overlap = np.maximum.reduce([pc(f & domain & u) for u in tr])
        b = np.minimum.reduce([pc((f ^ u) & domain).min(2) for u in tr])[[1, 0]]
        z = 7*k-6*overlap+7*b[:, :, None]
        for ne, bound, stats in [(1, 116, results[0]), (2, 72, results[1])]:
            exceptional = (k if ne == 1 else k+6*np.maximum(k-12, 0))+7*b[:, :, None]
            for i in range(ne+1):
                split = np.array([i, ne-i])
                total = (counts-split) @ z.min(2) + split @ exceptional.min(2)
                candidates = np.where(total <= bound)[0]
                assert set(candidates).issubset({0, qp})
                if 0 not in candidates:
                    continue
                stats['local'] += 1
                prices = z[:, 0].reshape(2, 2, 32).min(1)
                gap = np.diff(np.sort(prices, axis=1)[:, :2], axis=1).min()
                assert (prices.argmin(1) == 0).all()
                assert gap*(6-ne) > bound-total[0]
                # Slopes are zero. A representative split suffices for cost pruning.
                exc = np.zeros(16, bool)
                for j in range(2):
                    exc[np.where(m == j)[0][:split[j]]] = True
                base = np.where(exc, exceptional[m, 0, 0], z[m, 0, 0])
                flip = np.where(exc, exceptional[m, 0, 32], z[m, 0, 32])
                assert np.all(base < flip)
                assert base.sum()+np.sort(flip-base)[:3].sum() > bound
                for j in range(2):
                    if not np.any(m == j):
                        continue
                    low = base.sum() + (flip-base)[m == j].min()
                    if low > bound:
                        continue
                    assert ne == 1
                    stats['groups'] += 1
                    for h in np.where(m == j)[0]:
                        affines = 32*(np.arange(16) == h)
                        assert delta(order, m, 0, affines) > 1536 + 32*(bound-low)
                        stats['tested'] += 1
    return [(s['local'], s['groups'], s['tested']) for s in results]


# Rows are (weight V, weight lambda, exceptional labels, exceptional lambda or
# -1 if arbitrary, remaining units). For V=192 two exceptions can model one
# 32-point exception, by relaxing an additional ordinary label.
cases = [(128, 6, 1, 0, 164), (128, 6, 1, 1, 260), (128, 10, 1, 1, 68),
         (192, 10, 0, -1, 72), (192, 6, 2, -1, 72), (192, 6, 1, -1, 168),
         (192, 6, 0, -1, 264),
         (192, 6, 2, 1, 168), (192, 6, 4, -1, 72)]


def patterns(m, case):
    w, nl, ne, which, bound = case
    groups = {}
    for lam in ell[ell.sum(1) == nl]:
        for exc in combinations(range(16), ne):
            if which >= 0 and any(lam[j] != which for j in exc):
                continue
            index = m + 2*lam
            index[list(exc)] += 4
            groups.setdefault(tuple(np.bincount(index, minlength=8)), []).append(index)
    return groups


def compatible(cost, index, case, m, order, gi, result):
    w, nl, ne, which, bound = case
    lam = (index//2) % 2
    off = lam == 0
    local = cost[index]
    price = local.reshape(16, 2, 32).min(1)
    normal = price[off].argmin(1)
    assert len(set(normal)) == 1
    seed = np.full((1, 16), normal[0])
    gap = np.sort(price[off], axis=1)[:, 1]-price[off].min(1)
    left = bound-price.min(1).sum()
    if nl == 10:
        assert np.sort(gap)[:2].sum() > left
    else:
        assert np.sort(gap)[:5].sum() > left
        if np.sort(gap)[:4].sum() <= left:
            # Four discrepancies are the restriction of a rank-one affine map.
            words = ell ^ L
            words = words[words[:, off].sum(1) == 4]
            diffs = (words[:, None, :]*np.arange(1, 32)[None, :, None]).reshape(-1, 16)
            seed = np.vstack([seed, seed ^ diffs])
            keep = price[np.arange(16), seed][:, off].sum(1)+price[~off].min(1).sum() <= bound
            seed = seed[keep]
    slopes = (seed[:, None, :] ^ (np.arange(32)[None, :, None]*lam)).reshape(-1, 16)
    for row in slopes[price[np.arange(16), slopes].sum(1) <= bound]:
        rates = local[np.arange(16)[:, None], row[:, None]+[0, 32]]
        mn = rates.min(1)
        diff = rates.max(1)-mn
        affine = row+32*rates.argmin(1)

        def visit(start, affines, spare):
            if (affines >> 5).sum() % 2:
                result['transforms'] += 1
                defect = delta(order, m, gi, affines)
                if w == 128:
                    assert defect > 1536+32*spare
                else:
                    assert nl == 6 and (ne in {0, 1} or (ne == 2 and which == 1))
                    ceiling = (31360-defect-32*(552-spare))//192
                    event = int(index.max() >= 6)
                    result[event] = max(result.get(event, -1000), int(ceiling))
                    limit = 64 if ne == 2 else (48 if event else 55)
                    assert ceiling < limit
            for j in range(start, 16):
                if diff[j] <= spare:
                    new = affines.copy()
                    new[j] ^= 32
                    visit(j+1, new, spare-diff[j])

        visit(0, affine, bound-int(mn.sum()))


def case2(data, case):
    m, order, domain, f, k, qp = data
    w, nl, ne, which, bound = case
    groups = patterns(m, case)
    rows = np.array(list(groups))
    result = Counter()
    b = k.min(2)[[1, 0]]
    # Adding Q exchanges g and g+qp without changing the tests.
    g = np.where(np.arange(1024) < (np.arange(1024) ^ qp))[0]
    for p in rank2:
        cheapest = np.vstack([7*(k.min(2)+b[:, np.arange(1024) ^ p]), k.min(2)+7*b,
                              k.min(2)+7*b[:, np.arange(1024) ^ p], k.min(2)+7*b])
        ii = g[(cheapest[:, g].T @ rows.T).min(1) <= bound]
        if not len(ii):
            continue
        tr = all_words[p, pc(all_words[p]) == 8]
        assert len(tr) == 4
        ff = f[:, ii] & domain
        hi = np.maximum.reduce([pc(ff & u) for u in tr])
        low = np.minimum.reduce([pc(ff & u) for u in tr])
        bz, bo = 7*b[:, ii ^ p, None], 7*b[:, ii, None]
        kk = k[:, ii]
        cost = np.vstack([7*kk+bz, 7*kk-6*hi+bo, kk+bz,
                          kk+bo+(6*low if w == 128 else 0)])
        totals = cost.min(2).T @ rows.T
        for i, j in zip(*np.where(totals <= bound)):
            for index in groups[tuple(rows[j])]:
                result['local'] += 1
                compatible(cost[:, i], index, case, m, order, ii[i], result)
    return result['local'], result['transforms'], result.get(0), result.get(1)


for v in [Y[0], Y[0] ^ Y[1], Y[0] ^ Y[1] ^ Y[2]]:
    data = setup(v)
    print('v hits', v @ A, 'case 1', case1(data), flush=True)
    for case in cases:
        print('case 2', case, case2(data, case), flush=True)
