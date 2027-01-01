"""Aligned hyperplane factors at 704. Run via verify_factorbound704.sh."""
from collections import Counter
from itertools import product
from pathlib import Path
from subprocess import check_output
from sys import argv


def rank(columns):
    basis = {}
    for x in columns:
        while x:
            i = x.bit_length()
            if i not in basis:
                basis[i] = x
                break
            x ^= basis[i]
    return len(basis)


def invariants(word, a):
    """Substitute the hyperplane equation at one pivot, keeping order three."""
    pivot = a & -a
    bits = [1 << k for k in range(10) if 1 << k != pivot]
    top = set()
    for m in word:
        if m.bit_count() != 3:
            continue
        if m & pivot:
            for h in bits:
                if h & a and not h & m:
                    top.symmetric_difference_update([(m ^ pivot) | h])
        else:
            top.symmetric_difference_update([m])
    d = rank(sum(1 << (m ^ h) for m in top if m & h) for h in bits)
    f = 9 - rank(sum(1 << (m | h) for m in top if not m & h) for h in bits)
    assert 5 <= d <= 9 and f in (0, 1)
    return d, f


def dimension(d, f, weights):
    """An upper bound on the number of coordinates of the sum modulo affine."""
    if max(weights) > 192:
        return 9
    n = d
    if f and any(128 <= t < 160 for t in weights):
        n += 1
    for t in weights:
        if t == 192:
            n += 3
        elif t >= 176:
            n += 2
        elif t >= 160 and not (f and d == 7 and t < 176):
            n += 1
    return min(9, n)


def compare(w, mu, r, d, f, xi, totals):
    # H is a lower bound for c_0 in a branch. The xi flag permits P=512.
    floors = (0, 32) if r == 0 else (16, 32) if r == 3 else (4*(1+r),)
    for k, a in product((2, 3, 4), (w, 352-w)):
        u = 256 - (256 >> k)
        z = 352 - a
        for j in range(mu, 513, 8):
            m = (u-a+j)//2
            if m < u-176:
                continue
            D = 2*((1236 + 3*m + 7)//8)
            for v, H in product(range(mu, 195, 8), floors):
                if 32*D > 8192 + (512 << k) + 4*v - 24*H:
                    continue
                for P in ((0, 512, 1024) if xi else (0, 1024)):
                    e = 3*(v+H)
                    cap = 1920-4*D if P == 0 else 1920-P//4-7*D//2
                    if e > cap:
                        continue
                    if P == 512:
                        odd1 = 56*D + 48*v + 46*H <= 27776
                        odd0 = (56*D + 48*H + 45*v <= 27776 and
                                7*D + 3*(v+2*H) <= 2704 + (48 << k))
                        if not odd1 and not odd0:
                            totals['pair'] += 1
                            continue
                    weights = sorted((v, z, j))
                    n = dimension(d, f, weights)
                    if H == 0:
                        n = min(n, 6 if f else d)
                    if H == 16:
                        n = min(n, d)
                    if n <= 7:
                        bound = 256 if n <= 6 else 341
                        if e > 2*(bound + (512 if P == 0 else 640)) - 128 - 4*D:
                            totals['support'] += 1
                            continue
                    if P == 0 and d == 5 and f and n > 7:
                        x, y, t = weights
                        if x < 128 and ((y < 160 and 176 <= t < 192) or
                                        (y < 128 and t == 192)):
                            assert e > 2*(341 + 512) - 128 - 4*D
                            totals['polar cancellation'] += 1
                            continue
                    if P == 0:
                        # 64 * 4^k (X^2 - 2X) with X=(256-v)/(8*2^k).
                        penalty = (256-v)*(256-v-(16 << k))
                        if 64*(cap-e) < penalty:
                            totals['twist'] += 1
                            continue
                    raise AssertionError((w, mu, r, d, f, xi, k, a, j, v, H, P))


def main(program):
    text = Path('boundary704_models.txt').read_text()
    models = {}
    for i, line in enumerate(text.splitlines()):
        n, *word = map(int, line.split())
        if n == 10:
            models[i] = word
    output = check_output([program], input=text, text=True)
    rows = [tuple(map(int, line.split())) for line in output.splitlines()]
    assert len(models) == 109 and len(rows) == 109*1023
    assert {(i, a) for i, a, *_ in rows} == set(product(models, range(1, 1024)))
    xi = {i for i, _, w, _, _ in rows if w % 8}
    profiles = set()
    for i, a, w, mu, r in rows:
        assert 128 <= w <= 224 and mu >= 96
        if i in xi:
            assert 192 - max(w, 352-w) + mu >= 96
        if w % 8:
            continue
        assert mu % 8 == 0 and (r == 0 or 3 <= r <= 9)
        # Use the trivial d bound for large r. A linear factor forces r=0.
        d, f = invariants(models[i], a) if r <= 3 else (9, 0)
        assert not f or r == 0
        profiles.add((min(w, 352-w), mu, r, d, f, i in xi))
    print(len(models), 'models,', len(rows), 'hyperplane directions,',
          len(xi), 'models with nonzero third power')
    print('Aligned parameter lists after collapsing duplicates:', len(profiles))
    totals = Counter()
    for args in sorted(profiles):
        compare(*args, totals)
    print('Tests after the scalar caps and transverse inequality:', sorted(totals.items()))
    print('No surviving aligned parameters.')


if __name__ == '__main__':
    assert __debug__
    main(argv[1])
