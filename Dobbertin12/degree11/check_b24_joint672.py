"""Simultaneous fourth parts in b24. See b24_joint672.md."""
from functools import cache
from pathlib import Path
import ctypes as ct
import numpy as np
import check_high656hi as H
import check_finish656 as F

assert __debug__
H.W = 672
d, A, get, top = H.prepare('b24')
assert d == 10
mk = H.masks('b24', d)
lib = ct.CDLL('./test.so')
assert lib.setup() == 200787
cuts = np.loadtxt('cb24', int)
src = Path(__file__).resolve().parent
records = []
for line in (src / 'b24_masks672.txt').read_text().splitlines():
    g, *s = line.split()
    records.append((int(g), [tuple(map(int, t.split(':'))) for t in s]))
assert len(records) == 51


def ptr(x):
    return ct.c_void_p(x.ctypes.data)


@cache
def signatures(p, cap):
    q = np.ascontiguousarray(p, np.int32)
    out = np.empty((10, 10), np.int32)
    n = lib.joint(ptr(q), cap, ptr(out), len(out))
    assert n >= 0
    return out[:n].tolist()


def direct():
    # Mask index (zero based) -> cut, cap on e. All smaller caps are covered.
    table = {
        0: (15, 576), 1: (15, 576), 2: (15, 576), 3: (15, 576),
        4: (8, 576), 5: (15, 576), 7: (7, 581), 8: (7, 581),
        9: (7, 581), 10: (8, 581), 11: (8, 581), 12: (8, 581),
        13: (8, 581), 16: (7, 581), 17: (7, 581), 18: (8, 602),
        19: (8, 602), 20: (8, 595), 23: (9, 602), 24: (9, 602),
        25: (8, 602), 28: (8, 602), 29: (8, 593), 30: (7, 586),
        31: (7, 581), 32: (8, 581), 33: (8, 593), 34: (7, 586),
        35: (8, 595), 36: (7, 581), 37: (7, 595), 38: (8, 581),
        40: (7, 581), 41: (7, 581), 42: (7, 581), 43: (7, 581),
        49: (9, 586), 50: (9, 586),
    }
    count = 0
    for i, (cut, cap) in table.items():
        g, pairs = records[i]
        assert cap in [e for b,e in pairs] and cap <= 602
        p = tuple(map(int, get(g)[cut]))
        assert not signatures(p, cap), (i, cut)
        count += sum(e <= cap for b,e in pairs)
    assert count == 79 and len(table) == 38
    print('Empty joint lists for 79 allowances on 38 masks.')


def crossed(i):
    g, pairs = records[i]
    E = max(e for b,e in pairs)
    assert E == (576 if i % 2 else 616)
    x = get(g)
    for j, axis, side in [(0, 1, 256), (7, 2, 512)]:
        a, b, c, t = cuts[j]
        assert (a,c) == (axis,side)
        p = tuple(map(int, x[j]))
        row, = signatures(p, 616)
        assert row == [16,32,0,32,0,32,32,32,32,576]
    assert tuple(cuts[15,:3]) == (4,256,512)
    assert [k for k in range(11) if not (772 >> k & 1)] == [0,1,3,4,5,6,7,10]
    opts = F.directions(d,g,top)
    assert (128,128) in [opts[v] for v in mk[15] if v in opts]
    p = np.ascontiguousarray(x[15], np.int32)
    assert all(not (r & 128) for t in p for r in F.rows(int(t)))
    least = ct.c_int()
    n = lib.central(ptr(p), E, ct.byref(least))
    assert n == {45:4, 46:9, 47:2, 48:9}[i]
    assert 3*least.value > E
    print(i, 'cap', E, 'central candidates', n, 'least stationary weight', least.value)


if __name__ == '__main__':
    for i in (46,48,45,47):
        crossed(i)
    direct()
