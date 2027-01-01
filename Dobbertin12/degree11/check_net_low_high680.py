"""Small phase lists after the cubic test at weight 696. See net_low_high680.md."""
from itertools import product

import numpy as np

from check_nine648 import wh

LABELS = (1, 2, 4, 7)


def covectors(i):
    # Translation in the other variable of the pair changes a slope by LABELS[i].
    return [m for m in range(8) if m < (m ^ LABELS[i])]


def slopes(cross):
    if cross:
        # Pairs 3 and 4 are forced. Each of pairs 1 and 2 has sixteen choices.
        for a, b in product(covectors(0), repeat=2):
            for c, d in product(covectors(1), repeat=2):
                yield [a, b, c, d, 0, 0, 0, 0]
    else:
        yield [0]*8
        for i in range(4):
            for a, b in product(covectors(i), repeat=2):
                if a or b:
                    yield [0]*(2*i) + [a, b] + [0]*(6-2*i)


def verify(cross):
    x = np.arange(2048)
    terms = [25, 98, 388, 1537, 1538, 1540, 1536] + ([40] if cross else [])
    base = sum(((x & m) == m).astype(np.int64) for m in terms) % 2
    products = [((x & m) == m).astype(np.int64) for m in (3, 5, 6)]
    label_terms = [(i*products[0] ^ j*products[1] ^ k*products[2])
                   for i, j, k in product(range(2), repeat=3)]
    bits = [np.bitwise_count(x & i).astype(np.int64) & 1 for i in range(8)]
    caps = []
    for mask in slopes(cross):
        q = base.copy()
        for j, m in enumerate(mask):
            q ^= bits[m] & (x >> (3+j))
        for h in label_terms:
            w = abs(wh(1-2*(q ^ h)))
            caps.append(int(np.partition(w, 864)[864:].sum())//32 - 1408)
    projection = (1 << 27) + 2*cross
    print('polar', projection, 'phases', len(caps), 'max e', max(caps))
    assert (len(caps), max(caps)) == ((2048, 433) if cross else (488, 333))
    assert max(caps) < (480 if cross else 384)


if __name__ == '__main__':
    assert __debug__
    verify(False)
    verify(True)
