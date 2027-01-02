"""Boundary at weights 680 and 696. See boundary680.md."""
from itertools import product

import numpy as np

import check_nine648 as cuts


def model():
    x = np.arange(2048)
    a, b, c, d, e, f, s, t = (x >> i & 1 for i in range(3, 11))
    first = a*b ^ (1 ^ (x & 1))*c
    second = c*d ^ e*f
    return ((x & 7) == 0) ^ s*first ^ t*second ^ s*t*c


def affine_options(word, target):
    # Affine completions giving the target, modulo translations on the last six bits.
    points = np.arange(512)
    spectrum = cuts.wh(1-2*word)
    choices = set()
    for shift in np.flatnonzero(abs(spectrum) == target):
        signs = spectrum[shift] < 0
        value = word ^ (np.bitwise_count(points & shift) % 2) ^ signs
        choices.add(value.astype(np.uint8).tobytes())
    assert choices == {word[points ^ j].astype(np.uint8).tobytes()
                       for j in range(0, 512, 8)}
    return len(choices)


def check():
    rank = {s: {2*k for k, l, value in opts} for s, opts in cuts.D9.items() if s}
    assert rank[128] == {0, 2} and rank[96] == {4}
    odd = {s for s in rank if s % 32}
    assert odd == {16, -16, 48, -48}
    assert all(rank[s] == {6} for s in odd)
    assert not any(96 < s < 128 for s in rank)
    assert all(s % 16 == 0 for s in rank)
    for w, triples in [(680, [(192, 192, 232)]),
                       (696, [(192, 192, 248), (192, 208, 232)])]:
        alternatives = [row for row in cuts.survivors(w)[0] if row[1] == 256]
        assert alternatives == [('boundary', 256, 64, triples)]
        for weights in triples:
            viable = [r for r in product(*(rank[512-2*t] for t in weights))
                      if 2*max(r) <= sum(r)]
            assert viable == ([(2, 4, 6)] if weights == (192, 208, 232) else [])
            print(w, weights, 'rank triples', viable)
    t = model()
    assert np.array_equal(t, cuts.from_masks(
        [0, 1, 2, 3, 4, 5, 6, 7, 536, 544, 545, 1120, 1408, 1568]))
    z, u, v, w = t.reshape(4, 512)
    assert [s.sum() for s in (z, u, v, w)] == [64, 192, 208, 232]
    counts = [affine_options(h, target) for h, target in zip((u, v, w), (128, 96, 48))]
    assert counts == [8, 16, 64]
    print('Affine completions in the three translation orbits', counts)
    assert t.sum() == 696
    f = cuts.wh(1-2*t)
    assert 2*696-4*256 == abs(f[1:]).max() == 368
    assert np.flatnonzero(abs(f) == 368).tolist() == [1024]
    assert f[0] == 656 and np.all(f)
    print('Unique class at 696, minimum 256, peak 368 at frequency 1024.')


if __name__ == '__main__':
    assert __debug__
    check()
