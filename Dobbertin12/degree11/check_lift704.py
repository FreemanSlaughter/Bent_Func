"""Exact Boolean lifts for all classified residues, and two search input lists."""
from collections import Counter
from pathlib import Path
import sys
import numpy as np
from census704 import models
from check_high640 import anf, wh, rank


def change(tag, x):
    # Two elementary linear substitutions allow a coordinate matching.
    if tag == "h107":
        return x ^ (((x >> 8) & 1) << 3)
    if tag == "h108":
        return x ^ ((x >> 1) & 1)
    return x


def full(tag, d):
    return d == 11 and tag[0] in 'bh'


def prepare():
    for tag, (d, mon) in models():
        if full(tag, d):
            print(tag, *mon)


def flat_input():
    for main in [True, False]:
        for tag, (d, mon) in models():
            if main != full(tag, d):
                continue
            x = np.arange(2048)
            m = anf(evaluate(change(tag, x), mon))
            def translated(k):
                v = set()
                for a in m:
                    z = a & k
                    while True:
                        v.symmetric_difference_update([a ^ z])
                        if not z:
                            break
                        z = (z - 1) & a & k
                return v
            options = range(2048 if main else 64)
            _, shift, terms = min((len(b), k, b) for k in options
                                  if 0 not in (b := translated(k)))
            print(tag, shift, *sorted(terms))


def evaluate(x, mon):
    return sum(((x & m) == m).astype(int) for m in mon) % 2


def reconstruct(row):
    _, shift, checked, peak, base, *data = row.split()
    masks = list(map(int, data))
    x = np.arange(4096)
    f = evaluate(x, masks[:6])
    # The modified six-flat and every flat switch are in the time domain.
    assert 0 < int(base) < 4096
    a,b,c,d,e,h = [1<<i for i in range(12) if (int(base)>>i)&1]
    assert h == 2048
    used = (x & ~int(base)) == 0
    f[used] = evaluate(x[used], [a|b, c|d, h])
    assert len(masks) % 2 == 0
    for axes, offset in zip(masks[6::2], masks[7::2]):
        assert 0 < axes < 4096 and 0 <= offset < 4096 and not (axes & offset)
        layer = (x & ~axes) == offset
        assert not np.any(used & layer)
        f[layer] ^= 1
        used |= layer
    return f, int(shift), int(checked), int(peak)


def verify():
    known = dict(models())
    open_cases = {tag for tag, (d, _) in known.items() if full(tag, d)}
    counts = Counter()
    active = Counter()
    trials = 0
    seen = set()
    for row in Path("lift704_words.txt").read_text().splitlines():
        tag = row.split()[0]
        assert tag not in seen
        seen.add(tag)
        d, mon = known[tag]
        f, shift, checks, peak = reconstruct(row)
        assert int(f.sum()) == 2048
        assert max(m.bit_count() for m in anf(f)) == 9
        w = wh(1 - 2*f)
        assert w[0] == 0 and max(abs(w)) == peak and peak > 72
        assert np.all(w % 8 == 0) and np.array_equal((w//8) % 2, np.arange(4096)>>11)
        target = evaluate(change(tag, np.arange(2048) ^ shift), mon)
        assert 0 <= shift < 2048 and int(target.sum()) == 704
        assert np.array_equal((w[:2048]//16) % 2, target)
        counts[peak] += 1
        if tag in open_cases:
            active[peak] += 1
            trials += checks
            # Contraction of the cubic part, independent of the correction.
            top = [m for m in mon if m.bit_count() == 3]
            assert rank([sum(1 << (m ^ b) for m in top if m & b)
                         for b in (1<<j for j in range(11))]) == 11
    assert seen == set(known) and len(seen) == 692 and len(open_cases) == 29
    assert open_cases == {r.split()[0] for r in
                          Path("full704_models.txt").read_text().splitlines()[1:]}
    print("All 692 lifts are balanced, degree nine, with the prescribed parity and residue.")
    print("Walsh peaks of saved lifts", sorted(counts.items()))
    print("All 29 full-dimensional models have cubic contraction rank 11.")
    print("Full-dimensional models: switch trials", trials, "saved peaks", sorted(active.items()))
    rows = Path("search_full704_checks.txt").read_text().splitlines()
    assert [line.split()[0] for line in rows] == [
        tag for tag in known if tag in open_cases]
    data = [tuple(map(int, row.split()[1:])) for row in rows]
    assert all(n == 8192 and p > 72 and e > 0 for n,p,e in data)
    print("Projection steps", sum(n for n,_,_ in data), "best peak", min(p for _,p,_ in data))


if __name__ == '__main__':
    assert __debug__
    {'prepare': prepare, 'switch': flat_input, 'verify': verify}[sys.argv[1]]()
