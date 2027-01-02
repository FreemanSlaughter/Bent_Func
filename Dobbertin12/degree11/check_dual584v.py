"""Exact two-mask certificates for class I at w=584, see biased584v.md.

Adapted from check_dual576.py.  Requires NumPy 2.  Run with assertions enabled."""
from itertools import product
import json
from pathlib import Path
import numpy as np
from check_bal10 import wh

NORMAL = 30
BLOCKS = [1, NORMAL, 992]
x = np.arange(1024)
w = np.bitwise_count(x).astype(int)
wn = np.bitwise_count(x & NORMAL).astype(int)
q0 = ((w + 1) // 2 - 1) % 2
B = 1 ^ ((w & 3) == 3) ^ (w >> 2 & 1)
L = (x & 1) * (1 ^ wn % 2)
Q = q0 ^ L ^ 1
Y = B ^ L * q0 ^ ((wn + 1) // 2 & 1) ^ 1
assert Q.sum() == 496 and B.sum() == 232 and q0.sum() == 496
assert (Y * (1 - Q)).sum() == 66


def check_local():
    """Even-side local inequality, using the exact signs of the first X slice."""
    count = 0
    for q, A, M in product(range(2), repeat=3):
        for h, k in product(range(-18, 19, 2), repeat=2):
            if (h - 2 * q - 4 * A) % 8 or (k - 2 * q - 4 * (A ^ M)) % 8:
                continue
            d = ((k - h - 4 * M) // 8) % 2
            cost = 512 + 136 * q - h * h - k * k
            count += 1
            if M:
                assert cost >= (224 * (A ^ 1 ^ d) if q else 112)
            elif q:
                assert cost + 4 * (1 - 2 * (A ^ d)) * (h + k) >= 144 - 32 * d
            else:
                assert cost >= 224 * (A ^ d) - 32 * d
    return count


def cells(mask):
    i = x * 0
    for part in BLOCKS:
        for m in [part & mask, part & ~mask]:
            i = i * (m.bit_count() + 1) + np.bitwise_count(m & x).astype(int)
    return i


def checks():
    """One case for each slope of the translation, with q=1+q0 of weight 528."""
    q = 1 - q0
    for h, i, j0 in product(range(2), range(5), range(6)):
        mask = h + 2 * ((1 << i) - 1) + 32 * ((1 << j0) - 1)
        s = np.bitwise_count(x & mask).astype(int) & 1
        j = next(j for j in range(1024) if np.array_equal(Q[x ^ j] ^ Q ^ Q[j] ^ Q[0], s))
        R = Q[x ^ j]
        K = Y[x ^ j] ^ (R * s)
        M = R ^ q
        assert (K * (1 - R)).sum() == 66 and R.sum() == 496 and q.sum() == 528
        assert M.sum() in (256, 512, 768)
        g = 4 * q * (1 - M) * (1 - 2 * (K ^ L))
        base = 224 * 66 + 112 * sum(M * (1 - q)) + 144 * sum(q * (1 - M)) - 32 * 64
        yield cells(mask), g, int(base - 136 * sum(q) + 2048), int(M.sum())


def pointwise(h, f):
    """Minimum of h(510-p^2-t^2)-(p+t)f over the allowed odd residues."""
    v = np.full(1024, 10**12)
    for p, t in product(range(-17, 18, 2), repeat=2):
        ok = ((p - 1 + 2 * q0 - 4 * B) % 8 == 0) & ((t - 1 + 2 * q0 - 4 * (B ^ L)) % 8 == 0)
        if (p - t) % 16:
            ok &= L == 1
        v[ok] = np.minimum(v[ok], h * (510 - p * p - t * t) - (p + t) * f[ok])
    assert v.max() < 10**12
    return v


def test(item, cert):
    I, g, cost, _ = item
    assert all(type(v) == int and abs(v) < 100000 for v in cert)
    h = cert[0]
    assert h > 0 and len(cert) == max(I) + 2
    f = np.array(cert[1:], dtype=np.int64)[I]
    return cost * h + pointwise(h, f).sum() - np.maximum(abs(wh(g)) * h, abs(wh(f))).sum()


if __name__ == '__main__':
    print('local cases', check_local())
    certs = json.loads(Path(__file__).with_suffix('.json').read_text())
    items = list(checks())
    scores = [test(item, cert) for item, cert in zip(items, certs, strict=True)]
    assert min(scores) > 0 and len(scores) == 60
    # Negative controls: the zero mask proves nothing, and the minimum over
    # residues is needed (a single fixed residue pair would not be a bound).
    zero = [test(item, [cert[0]] + [0] * (len(cert) - 1)) for item, cert in zip(items, certs)]
    assert max(zero) < 0
    # Cross-check of the pointwise minimum at a few points by direct search.
    I, g, cost, _ = items[7]
    h = certs[7][0]
    f = np.array(certs[7][1:], dtype=np.int64)[I]
    v = pointwise(h, f)
    for pt in (0, 1, 33, 513, 1023, 341):
        best = min(h * (510 - p * p - t * t) - (p + t) * int(f[pt])
                   for p in range(-17, 18, 2) for t in range(-17, 18, 2)
                   if (p - (1 - 2 * q0[pt]) - 4 * B[pt]) % 8 == 0
                   and (t - (1 - 2 * q0[pt]) - 4 * (B[pt] ^ L[pt])) % 8 == 0
                   and (L[pt] == 1 or (p - t) % 16 == 0))
        assert best == v[pt]
    print('Certificates', len(scores), 'minimum scaled excess', min(scores),
          'weights of M', sorted(set(item[3] for item in items)),
          'zero mask best', max(zero))
