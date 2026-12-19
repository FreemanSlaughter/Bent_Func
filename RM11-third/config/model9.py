"""Check model 9 by projecting to four coordinates. Requires Python 3.10+ and NumPy."""
from collections import Counter
from functools import lru_cache, reduce
from itertools import combinations, combinations_with_replacement, product
from operator import xor

import numpy as np

E = (963, 961, 962, 588, 580, 584, 432, 400, 416, 320, 64, 256, 640, 512, 128, 0)
CENTERS = (15, 9, 6)
B = np.arange(16)


def q(x):
    return (int(x) & (int(x) >> 1) & 341).bit_count() % 2


def sign(x):
    return 1 - 2*q(x)


def support(y):
    """Mask of nonzero two-bit components of y."""
    return sum(1 << i for i in range(3) if (y >> (2*i)) & 3)


assert reduce(xor, (x for x in E if q(x))) == 63
T = [x ^ 63 for x in E]
K = np.array([[sign(x ^ b) for b in B] for x in B], dtype=np.int64)
CUTS = np.array([[(int(x & b)).bit_count() % 2 for b in B] for x in B])
AFFINE = np.concatenate((CUTS, 1-CUTS))
LINEAR = CUTS[[1, 2, 4, 8]]
TESTS = np.vstack((LINEAR, np.ones(16, dtype=np.int64)))
ACTIVE = np.array([[(s >> j) & 1 for j in range(3)] for s in range(8)])
SGN = np.array([1 if s.bit_count() % 2 else -1 for s in range(8)])
stats = Counter()


def scores():
    """Check directly that the sign and cost depend only on b and support."""
    table = np.full((16, 8), -1)
    for b, a in product(range(16), range(64)):
        s = support(a ^ 63)
        assert sign(a) == SGN[s]
        score = sum(sign((b << 6) ^ a ^ e) for e in E)
        assert score in (10, 2, -6)
        price = (10-score)//8
        assert table[b, s] in (-1, price)
        table[b, s] = price
    assert table.min() == 0
    return table


COST = scores()


def margins():
    """Invert the sixteen center shifts, in chunks of 4096."""
    free = np.array([x for x in B if 64*x not in E])
    parity = np.bincount([t >> 6 for t in T], minlength=16) % 2
    assert len(free) == 9
    for start in range(0, 4**len(free), 4096):
        digits = (np.arange(start, start+4096)[:, None] >> (2*np.arange(len(free)))) & 3
        shifts = np.full((4096, 16), 14)
        shifts[:, free] = 6-8*digits
        num = shifts @ K
        ok = ((num % 16) == 0).all(1) & (abs(num).sum(1) <= 16*32)
        h = num[ok]//16
        flips = ((h-parity) % 2).sum(1)
        yield from h[(flips == 0) | (flips == 16)]


@lru_cache(None)
def extras(size):
    return np.array([np.bincount(t, minlength=16)
                     for t in combinations_with_replacement(range(16), size)])


def profiles():
    """Match moments of the negative counts against affine functions of b."""
    ref = np.bincount([t >> 6 for t in T if q(t & 63)], minlength=16)
    for h in margins():
        stats["signed margins"] += 1
        residual = 32-int(abs(h).sum())
        assert residual % 2 == 0
        neg = extras(residual//2) + np.maximum(-h, 0)
        ok = (((neg-ref) @ TESTS.T) % 2 == 0).all(1)
        counts = 2*neg[ok]+h
        stats["negative moments"] += len(counts)
        cuts = counts @ CUTS[1:].T
        for f in counts[((cuts >= 8) & (cuts <= 24)).all(1)]:
            stats["hyperplane cuts"] += 1
            yield f, h


def class_sums(s):
    """Possible six-bit XORs after selecting k distinct words of support s."""
    states = [{0}]
    for y in range(64):
        if support(y) == s:
            states.append(set())
            for k in reversed(range(1, len(states))):
                states[k].update(x ^ y for x in states[k-1])
    return states


SUMS = [class_sums(s) for s in range(8)]


@lru_cache(None)
def selections(sgn, number):
    types = [s for s in range(8) if SGN[s] == sgn]
    return [np.bincount(t, minlength=8)
            for t in combinations_with_replacement(types, number)
            if all(t.count(s) < len(SUMS[s]) for s in types)]


@lru_cache(None)
def options(positive, negative):
    """For each XOR support, list all feasible eight-entry count vectors."""
    out = [[] for _ in range(8)]
    for p, n in product(selections(1, positive), selections(-1, negative)):
        row = p+n
        words = {0}
        for s, count in enumerate(row):
            if count:
                words = {x ^ y for x in words for y in SUMS[s][count]}
        for mask in set(map(support, words)):
            out[mask].append(row)
    return [np.array(a, dtype=np.int64).reshape(-1, 8) for a in out]


@lru_cache(None)
def minimum(positive, negative):
    """Table indexed by the fiber b and the support of its binary sum."""
    table = np.full((16, 8), 100)
    for mask, rows in enumerate(options(positive, negative)):
        if len(rows):
            table[:, mask] = (COST @ rows.T).min(1)
    return table


def affordable_masks(f, h):
    """Each pair of affine components contributes one support mask."""
    zeros = f == 0
    w = AFFINE[~AFFINE[:, zeros].any(1)]
    masks = np.unique((w[:, None, :] | w[None, :, :]).reshape(-1, 16), axis=0)
    # A singleton has positive sign precisely for odd support size.
    single = f == 1
    powers = 1 << np.arange(single.sum())
    signature = masks[:, single] @ powers
    goal = (h[single] == 1) @ powers
    required = signature[:, None] ^ signature[None, :] ^ goal
    i, j, k = np.where(required[:, :, None] == signature)
    positive = (f+h)//2
    negative = (f-h)//2
    costs = np.zeros(len(i), dtype=np.int64)
    for b in np.argsort(f):
        bits = masks[i, b] + 2*masks[j, b] + 4*masks[k, b]
        costs += minimum(int(positive[b]), int(negative[b]))[b, bits]
        keep = costs <= 12
        i, j, k, costs = i[keep], j[keep], k[keep], costs[keep]
        if not len(i):
            return
    stats["profiles admitting masks"] += 1
    for mask in masks[i] + 2*masks[j] + 4*masks[k]:
        stats["affordable masks"] += 1
        yield [options(int(p), int(n))[s] for p, n, s in zip(positive, negative, mask)]


def tables(domains):
    """Extend count tables while reserving the least cost in unused fibers."""
    prices = [rows @ COST[b] for b, rows in enumerate(domains)]
    reserve = sum(p.min() for p in prices)
    prefix = np.zeros((1, 0, 8), dtype=np.int64)
    total = np.zeros(1, dtype=np.int64)
    for rows, p in zip(domains, prices):
        reserve -= p.min()
        i, j = np.where(total[:, None] + p <= 12-reserve)
        prefix = np.concatenate((prefix[i], rows[j, None, :]), axis=1)
        total = total[i] + p[j]
    return prefix[total == 12]


def tensor(y):
    """Eight coefficients of the tensor product of the three two-bit components."""
    return sum(1 << j for j, choice in enumerate(product((0, 1), repeat=3))
               if all((y >> (2*i+r)) & 1 for i, r in enumerate(choice)))


def verify():
    ref = np.array([np.bincount([t >> 6 for t in T if (t & j) == j], minlength=16)
                    for j in (3, 12, 48)])
    target = reduce(xor, (tensor((t & 63) ^ 63) for t in T), 0)
    assert target == 0
    full = [y for y in range(64) if support(y) == 7]
    assert len(full) == 27
    for f, h in profiles():
        for domains in affordable_masks(f, h):
            counts = tables(domains)
            stats["tables of cost twelve"] += len(counts)
            # D records signed counts at low pairs equal to 11 (binary).
            D = (counts @ (SGN[:, None] * (1-ACTIVE))).transpose(0, 2, 1)
            sums = (h-4*D) @ K
            ok = (sums[:, np.arange(3), CENTERS] == 42).all(1)
            sums[:, np.arange(3), CENTERS] = 0
            ok &= (sums.max((1, 2)) <= 18) & (sums.min((1, 2)) >= -54)
            stats["three-shift sums"] += int(ok.sum())
            ok &= (((D-ref) @ TESTS.T) % 2 == 0).all((1, 2))
            for table in counts[ok]:
                stats["pair moments"] += 1
                print("Rows b=0,...,15 and columns support=0,...,7")
                print(table)
                assert table[0, 7] == 2 and not table[1:, 7].any()
                stats["after cubic tensor"] += sum(
                    (tensor(y) ^ tensor(z)) == target for y, z in combinations(full, 2))
    for label, number in stats.items():
        print(label, number)
    assert stats["pair moments"] == 1
    assert stats["after cubic tensor"] == 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify()
