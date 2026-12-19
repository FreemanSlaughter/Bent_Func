"""Independent direct check of the twelve-variable example and its degree."""
from collections import Counter

def seed(x):
    return ((x & (x >> 1) & 5).bit_count() ^ (x >> 4)) & 1

def example(x, y):
    return ((x & y).bit_count() & 1) ^ (seed(x) if y == 0 else 0)

def walsh(truth):
    h = [1 - 2 * x for x in truth]
    step = 1
    while step < len(h):
        for i in range(len(h)):
            if i & step:
                continue
            a, b = h[i], h[i + step]
            h[i], h[i + step] = a + b, a - b
        step *= 2
    return h

def degree(truth):
    h = truth.copy()
    step = 1
    while step < len(h):
        for i in range(len(h)):
            if i & step:
                h[i] ^= h[i ^ step]
        step *= 2
    return max(i.bit_count() for i, c in enumerate(h) if c)

def check():
    seed_w = walsh([seed(x) for x in range(64)])
    assert seed_w[0] == 0 and max(map(abs, seed_w)) == 16
    truth = [example(t & 63, t >> 6) for t in range(4096)]
    w = walsh(truth)
    for t, coeff in enumerate(w):
        u, v = t & 63, t >> 6
        assert coeff == 64 * (-1)**((u & v).bit_count()) - 64*(u == 0) + seed_w[u]
    assert sum(truth) == 2048 and degree(truth) == 8
    assert Counter(map(abs, w)) == {0: 64, 48: 512, 64: 3008, 80: 512}
    print('Weight', sum(truth), 'degree', degree(truth), 'nonlinearity', 2048 - max(map(abs, w))//2)
    print('Absolute Walsh coefficients', sorted(Counter(map(abs, w)).items()))

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    check()
