"""Four-bit fibres on row 3 and the equality case of row 9 at weight 728."""
from pathlib import Path
import numpy as np
from check_full704 import X, gram, rank, kernel
from check_high640 import span

if not __debug__:
    raise RuntimeError('Assertions required')


def residual(i):
    row = Path('high728_models.txt').read_text().splitlines()[i]
    n, *m = map(int, row.split())
    assert n == 11
    z = sum(((X & u) == u).astype(int) for u in m)
    assert (z & 1).sum() == 728
    return m, z


def fibres():
    m, z = residual(3)
    for mask in X:
        if int(mask).bit_count() != 4 or any(int(mask & a).bit_count() > 1 for a in m):
            continue
        t = z & 1
        xs, ys = X[(X & mask) == 0], X[(X & mask) == X]
        p = xs[t[xs[:, None] ^ ys].sum(axis=1) == 0]
        F = t[xs[:, None] ^ ys[[1, 2, 4, 8]]] ^ t[xs, None]
        cols = [a for a in xs if int(a).bit_count() <= 1]
        d = min(min(w, len(p) - w) for u in xs[1:]
                for w in [int((np.bitwise_count(p & u) & 1).sum())])
        assert len(p) > 24 and 2 * d + 16 > 24
        # Equations for F.M=0, one for each of 128 labels.
        rows = [sum(1 << (8*i+j) for i in range(4) if F[k, i]
                    for j, a in enumerate(cols) if a & x == a)
                for k, x in enumerate(xs)]
        ker = kernel([sum(1 << i for i, r in enumerate(rows) if r >> j & 1)
                      for j in range(32)])
        assert len(ker) + rank(rows) == 32
        full = [sum(1 << j for j, a in enumerate(cols) if a & x == a) for x in p]
        least = min(2 * sum(any((u >> (j*8) & x).bit_count() % 2 for j in range(4))
                            for x in full) for u in span(ker) if u)
        assert least > 24
        print('Mask, full, affine min, kernel dim, full cost', mask, len(p), d, len(ker), least)


def basis(rows):
    D = {}
    for v in rows:
        while v:
            j = (v & -v).bit_length() - 1
            if j not in D:
                D[j] = v
                break
            v ^= D[j]
    return D


def equality():
    _, t = residual(9)
    r, h, b, k = gram(t & 1, t >> 1 & 1)
    assert (r, h, b, k) == (8, 9, 10, [4, 32, 129])
    terms = np.array([a for a in X if int(a).bit_count() <= 4])
    rows = [int.from_bytes(np.packbits(np.r_[((x & terms) == terms), (t[x] >> 1 & 1)],
                                      bitorder='little'), 'little') for x in X]
    S = [int(x) for x in X if not t[x] & 1 and
         not any(((1 + int(x)*2) & u).bit_count() % 2 for u in k)]
    D = basis([rows[x] for x in X if not t[x] & 1 and x not in S])
    assert len(D) == 541 and 562 not in D and len(S) == 136

    def rem(v):
        for j in sorted(D):
            if v >> j & 1:
                v ^= D[j]
        return v

    G = [rem(rows[x]) for x in S]
    cols = [sum(1 << i for i, g in enumerate(G) if g >> j & 1) for j in range(563)]
    L = list(basis(cols[:-1]).values())
    assert len(L) == 9
    patterns = sorted((u ^ cols[-1]).bit_count() for u in span(L))
    assert patterns[:2] == [10, 58]
    u, = [v ^ cols[-1] for v in span(L) if (v ^ cols[-1]).bit_count() == 10]
    print('Row 9 unique equality support', [x for i, x in enumerate(S) if u >> i & 1])


fibres()
equality()
