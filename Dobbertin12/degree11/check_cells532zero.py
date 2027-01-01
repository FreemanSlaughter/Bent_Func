"""Final V=0, H0=Q test after check_cells532.py. See cells532zero.md."""
import ast
import json
import sys
from collections import Counter
from itertools import permutations
from pathlib import Path

import numpy as np
from check_cells532 import T8, refine, verify, wh, words

# Binary words as bitsets in the order y + 256 e.
X = np.arange(1024)


def pack(values):
    bits = np.packbits(values.astype(np.uint8), bitorder="little")
    return int.from_bytes(bits.tobytes(), "little")


def unpack(bits):
    a = np.frombuffer(bits.to_bytes(128, "little"), np.uint8)
    return np.unpackbits(a, bitorder="little").astype(int)


mono = [pack((X & i) == i) for i in range(1024)]
degree = [sum(1 << i for i in range(1024) if i.bit_count() == k) for k in range(11)]
L = mono[768]
A = pack(np.tile(T8(0)[0], 4))
half = np.array([((i % 256).bit_count() + 1) // 2 for i in range(1024)])
d8 = 2 * half - 5
Q = pack(half % 2)
delta = pack(X % 256 == 0)


def anf(v):
    for i in range(10):
        v ^= (v << (1 << i)) & mono[1 << i]
    return v


def divided_square(g):
    h = partial = 0
    while g:
        m = (g & -g).bit_length() - 1
        h ^= partial & mono[m]
        partial ^= mono[m]
        g &= g - 1
    return h


def decode(v):
    for i in range(3, -1, -1):
        g = degree[i]
        while g:
            m = (g & -g).bit_length() - 1
            h = v
            support = m
            while support:
                j = support & -support
                support ^= j
                h = (h ^ (h >> j)) & ~mono[j]
            if h.bit_count() > (512 >> i):
                v ^= mono[m]
            g &= g - 1
    return v


def test(t):
    g, j, k, I, floors, weights = t
    assert j == k == 0
    mixed = max(I) >= 512
    b = mono[256] if mixed else 0
    for labels in sorted(set(permutations(I))):
        if mixed and (labels[0] >= 512) != (labels[2] >= 512):
            continue
        D = pack(words(g, labels).flatten())
        assert D.bit_count() == sum(weights)
        U1 = D ^ A ^ (b & Q)
        u = anf(U1)
        assert not (u & ~sum(degree[:3]))
        W = delta ^ (b & A & ~Q) ^ ((A ^ Q ^ (b & Q)) & U1)
        pi = decode(W ^ divided_square(u & degree[2]))
        assert pi.bit_count() >= sum(floors)
        yield D, pi, b


def norm_gap(D, pi, b):
    a, p = unpack(D), unpack(pi)
    f = 1 - 4*a + 8*p*(2*a - 1)
    odd = np.maximum(abs(wh((1 - 2*unpack(Q ^ b)) * f)), abs(wh(d8))).sum()
    assert odd <= f @ f + d8 @ d8
    return int(f @ f + d8 @ d8 - odd)


def inequalities(d, p):
    y, rows, g, sizes = refine((36, 84, 0), False)
    for w, n in [(y["h"], d), (y["pi"], p)]:
        rows.extend([(w, n), (-w, -n)])
    S = y["e"] == 3
    m = y["vv"] + y["ll"] * ~S
    z = g * S * (((1 - 2*y["P"]) * y["l"] - 4) // 16 % 2)
    yield (rows, m, g, sizes), 64
    yield (rows + [(m, 0)], z, g, sizes), 128


def tally(rows):
    keep = [t for t in rows if t[1] == 0 and not (int(np.bitwise_xor.reduce(t[3])) & 255)]
    assert len(rows) == 18990 and len(keep) == 235
    assert sum(max(t[3]) >= 512 for t in keep) == 113
    out = Counter()
    n = 0
    for t in keep:
        for D, pi, b in test(t):
            n += 1
            if pi.bit_count() <= 45:
                out[D.bit_count(), pi.bit_count(), norm_gap(D, pi, b)] += 1
    print("532 V=0 and H0=Q", n, "assignments,", sum(out.values()), "after decoding")
    return out


if __name__ == "__main__":
    assert __debug__
    with open(sys.argv[1]) as stream:
        out = tally([ast.literal_eval(s) for s in stream])
    cert = json.loads(Path(__file__).with_name("cells532zero.json").read_text())
    keys = sorted({(d, p) for d, p, gap in out})
    assert len(keys) == len(cert) == 7 and sum(out.values()) == 382
    for (d, p), pair in zip(keys, cert):
        floors = []
        assert len(pair) == 2
        for (spec, threshold), c in zip(inequalities(d, p), pair):
            num = verify(spec, c)
            assert num < threshold * c[0]
            floors.append(num // c[0])
        print("weights", d, p, "upper bounds", *floors)
    print("norm gaps", sorted(out.items()))
