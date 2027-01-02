"""Minimum hyperplane weights m >= 288 at weights 680, 688 and 696.
Run with Python 3 and NumPy 2, alongside check_nine648.py. See high680.md.
"""
from collections import Counter
from itertools import combinations_with_replacement

import numpy as np

import check_nine648 as cuts

assert __debug__


def possible(n, w, m):
    """Fourth moment test at every gap of possible quadratic derivative sums."""
    return all(not cuts.fails(1 << n, w, 2*w-4*m, j)
               for j in range(1, 1+n//2))


def sections(w):
    for kind, m, *data in cuts.survivors(w)[0]:
        if m < 288 or not possible(11, w, m):
            continue
        assert kind in ('factor9', 'triples9', 'third')
        r, = data
        if not possible(10, m, r):
            continue
        if kind != 'third':
            assert (kind, r) in [('factor9', 96), ('triples9', 112)]
            yield m, r, None
            continue
        for t, case in cuts.third_cut(r, 2*m-4*r, [], ''):
            if possible(9, r, t):
                assert (t, case) in [(56, 'B'), (64, '?')]
                yield m, r, t


def verify_cuts():
    common = [(288, 96, None), (296, 112, None),
              (312, 136, 56), (320, 140, 56), (320, 144, 56)]
    more = [(288, 112, None), (304, 112, None), (320, 136, 56)]
    extra = [(296, 96, None), (328, 144, 56), (328, 152, 64)]
    for w, rows in [(680, common), (688, common+more), (696, common+more+extra)]:
        seen = list(sections(w))
        assert seen == sorted(rows)
        print(w, 'before further cuts', seen)

    assert cuts.fails(2048, 680, 48, 4)
    assert not any(256 < row[1] < 288 for row in cuts.survivors(680)[0])
    # Nonzero Walsh magnitudes on the six-bit sum of disjoint triples.
    assert Counter(abs(cuts.wh(1-2*cuts.G6))) == {36: 1, 12: 14, 4: 49}
    assert 24 not in cuts.S6[0] and 22 not in cuts.S6[0]
    assert max(cuts.S6[0]) == 36
    assert 128**2-40**2 > 28*16**2 + 63*8**2
    assert 144 % (4*8) != 0
    # (r,t)=(152,64). A seven-bit factor section cannot weigh at least 24.
    assert 3*24 > 64 and 2*64-4*28 < 2*12
    assert sorted(cuts.T9[144]) == [(1, 0, 36)]
    assert sorted(cuts.T9[128]) == [(0, 1, 16), (0, 2, 16)]
    # Sign sum 208, three extra bits, full use of the extra bits.
    assert 208 > max(8*16, 4*(64-2*8))


def verify_labels():
    quadratic_sums = [0] + [s*(256 >> j) for j in range(5) for s in (-1, 1)]
    assert not any(sum(v) == 296 for v in combinations_with_replacement(
        [(256-s)//2 for s in quadratic_sums if (256-s)//2 >= 96], 3))
    for w in (680, 696):
        total = 1024 - 2*(w-288)
        cap = 2*w - 4*288 - 192
        allowed = [s for s in quadratic_sums if abs(4*s-total) <= 3*cap]
        rows = [v for v in combinations_with_replacement(sorted(allowed), 4)
                if sum(v) == total]
        assert rows == ([] if w == 680 else [(16, 64, 64, 64)])
        print(w, 'opposite four sums', rows)


def model():
    x = np.arange(2048)
    masks = [25, 98, 388, 1537, 1538, 1540]
    t = sum(((x & m) == m).astype(np.int64) for m in masks) % 2
    h = cuts.wh(1-2*t)
    assert t.sum() == 696 and h[0] == 656 and abs(h[1:]).max() == 240
    assert (2*696-240)//4 == 288
    assert Counter(abs(h)) == {16: 1512, 48: 288, 80: 216, 144: 3,
                               208: 24, 240: 4, 656: 1}
    assert (1-2*t.reshape(-1, 8)).sum(0).tolist() == [256]+[64]*6+[16]
    print('696 minimum 288, ANF masks', *masks)


if __name__ == '__main__':
    verify_cuts()
    verify_labels()
    model()
