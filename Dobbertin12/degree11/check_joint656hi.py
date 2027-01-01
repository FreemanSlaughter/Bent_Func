"""Joint comparison of eight parallel sections through their common fourth part, applied to
the phase records left by check_high656hi.py.  See joint656hi.md.  Needs NumPy 2+.

    python3 check_joint656hi.py WORKDIR [--generate]

WORKDIR must contain joint.so (from joint656hi.cpp) and the files gen*.in and c* written
there by check_high656hi.py.  With --generate the list of remaining records is written next
to this file.  Without it the stored list is compared with the recomputed one.
"""
import sys, os, itertools, random
import ctypes as ct
from pathlib import Path
from collections import Counter

import numpy as np

HERE = Path(__file__).resolve().parent
IN = HERE / 'high656hi_survivors.txt'
OUT = HERE / 'joint656hi_survivors.txt'
CAP = 551                         # the candidate set is complete for costs up to this value

FOUR = [m for m in range(256) if m.bit_count() == 4]
NUM = {m: i for i, m in enumerate(FOUR)}
FIVE = [m for m in range(256) if m.bit_count() == 5]
SIX = [m for m in range(256) if m.bit_count() == 6]
PAIRS = [(i, j) for i in range(8) for j in range(i)]          # bit order of a polar


# ---- definitions written independently of the helper, used for the controls ----

def pack(monos):
    """Monomial four-sets to the 70-bit code of the helper, which indexes the complement."""
    v = 0
    for s in monos:
        v ^= 1 << NUM[255 ^ s]
    return v


def unpack(v):
    return [255 ^ FOUR[i] for i in range(70) if v >> i & 1]


def divsq(p):
    """Divided square of a polar: the sum of products of unordered disjoint pairs."""
    ms = [1 << i | 1 << j for k, (i, j) in enumerate(PAIRS) if p >> k & 1]
    out = Counter()
    for a, b in itertools.combinations(ms, 2):
        if not a & b:
            out[a | b] += 1
    return pack([s for s, c in out.items() if c % 2])


def rank(rows):
    basis = {}
    n = 0
    for r in rows:
        while r:
            h = r.bit_length() - 1
            if h not in basis:
                basis[h] = r
                n += 1
                break
            r ^= basis[h]
    return n


def ranks(v):
    """Exterior multiplication ranks on linear and quadratic forms, from the definition."""
    monos = unpack(v)
    r1 = []
    for i in range(8):
        c = Counter(s | 1 << i for s in monos if not s >> i & 1)
        r1.append(sum(1 << FIVE.index(s) for s, k in c.items() if k % 2))
    r2 = []
    for i, j in PAIRS:
        m = 1 << i | 1 << j
        c = Counter(s | m for s in monos if not s & m)
        r2.append(sum(1 << SIX.index(s) for s, k in c.items() if k % 2))
    return rank(r1), rank(r2)


CEIL = {16: 6, 24: 10, 28: 14, 30: 12}      # second ranks of the forms of weight below 32


def floor_weight(r1, r2):
    """Least weight of an eight-bit quartic whose fourth part has these ranks."""
    if r1 == 0:
        return 0
    lo = 2 + 2 * r1 + r2
    for w in (16, 24, 28, 30):
        if w >= lo and CEIL[w] >= r2:
            return w
    return max(32, lo + lo % 2)


def cost(h, d):
    """Cost 3d+4z of an odd section of weight d at half-rank h, with the charges for z."""
    if h == 4 and d in (0, 16, 24, 28):
        return {0: 40, 16: 68, 24: 84, 28: 92}[d]
    if h == 3 and d == 0:
        return 16
    return 3 * d


def floor_cost(h, w):
    return min(cost(h, w), cost(h, 30)) if w <= 30 else 3 * w


def halfrank(p):
    rows = [0] * 8
    for k, (i, j) in enumerate(PAIRS):
        if p >> k & 1:
            rows[i] ^= 1 << j
            rows[j] ^= 1 << i
    return rank(rows) // 2


def volumes():
    """All volumes, by expanding the product of four linear forms of an echelon basis."""
    out = []
    for piv in itertools.combinations(range(8), 4):
        free = [(i, c) for i in range(4) for c in range(piv[i] + 1, 8) if c not in piv]
        for x in range(1 << len(free)):
            rows = [[piv[i]] for i in range(4)]
            for t, (i, c) in enumerate(free):
                if x >> t & 1:
                    rows[i].append(c)
            c = Counter()
            for q in itertools.product(*rows):
                if len(set(q)) == 4:
                    c[sum(1 << a for a in q)] += 1
            out.append(pack([s for s, k in c.items() if k % 2]))
    return out


def joint_slow(p, cap, V, VS):
    """The same candidate set and signatures as the helper, by direct enumeration."""
    g = [divsq(int(x)) for x in p]
    r = [halfrank(int(x)) for x in p]
    cands = set(g)
    for i in range(8):
        for j in range(i + 1, 8):
            D = g[i] ^ g[j]
            if D == 0:
                cands.update(g[i] ^ v for v in V)
            else:
                cands.update(g[i] ^ v for v in V if D ^ v in VS)
    out = set()
    for K in cands:
        sig = [floor_weight(*ranks(K))]
        tot = 0
        for j in range(8):
            w = floor_weight(*ranks(K ^ g[j]))
            tot += floor_cost(r[j], w)
            sig.append(w)
        if tot <= cap:
            out.add(tuple(sig) + (tot,))
    return out


# ---- the helper ----

def joint(p, cap=CAP):
    p = np.ascontiguousarray(p, np.int32)
    assert p.shape == (8,)
    n = lib.joint(ct.c_void_p(p.ctypes.data), cap, buf, MAXOUT)
    assert n >= 0
    return {tuple(buf[10 * i:10 * i + 10]) for i in range(n)}


def helper_int(fn, *args):
    b = (ct.c_ulonglong * 2)()
    fn(*args, b)
    return b[0] | b[1] << 64


def polar(*pairs):
    return sum(1 << PAIRS.index((max(i, j) - 1, min(i, j) - 1)) for i, j in pairs)


def controls():
    V = volumes()
    VS = set(V)
    assert len(V) == len(VS) == 200787
    assert VS == {helper_int(lib.getvol, i) for i in range(200787)}
    rng = random.Random(656)
    for _ in range(300):
        p, q = rng.getrandbits(28), rng.getrandbits(28)
        assert helper_int(lib.getdivsq, p) == divsq(p)
        a, b = ranks(divsq(p) ^ divsq(q))
        assert lib.ranks(p, q) == 32 * a + b
    # the fourth parts at weights below 32 and their ranks, as in the table of nine624e.md
    x = lambda *s: sum(1 << (i - 1) for i in s)
    forms = {'16': [x(1, 2, 3, 4)], '24': [x(1, 2, 3, 4), x(1, 2, 5, 6)],
             '28a': [x(1, 2, 3, 4), x(1, 2, 5, 6), x(1, 2, 7, 8)],
             '28b': [x(1, 2, 3, 4), x(1, 5, 6, 7)], '30': [x(1, 2, 3, 4), x(5, 6, 7, 8)]}
    want = {'16': (4, 6, 16), '24': (6, 10, 24), '28a': (6, 14, 28), '28b': (7, 12, 28), '30': (8, 12, 30)}
    for k, ms in forms.items():
        a, b = ranks(pack(ms))
        assert (a, b, floor_weight(a, b)) == want[k], (k, a, b)
    # a divided square of rank six needs weight 32, and a generic form needs more
    assert floor_weight(*ranks(divsq(polar((1, 2), (3, 4), (5, 6))))) == 32
    assert floor_weight(*ranks(divsq(polar((1, 2), (3, 4), (5, 6), (7, 8))))) >= 46
    # known answers: eight equal polars of rank six.  The candidates are G and G+V for every
    # volume V, with all sections zero or all sections of weight 16.
    P6 = polar((1, 2), (3, 4), (5, 6))
    S = joint([P6] * 8)
    assert (32,) + (0,) * 8 + (128,) in S and (24,) + (16,) * 8 + (384,) in S
    assert all(s[1:] == (16,) * 8 + (384,) for s in S if s[-1] != 128) and min(s[-1] for s in S) == 128
    for v in rng.sample(V, 300):
        assert (floor_weight(*ranks(divsq(P6) ^ v)),) + (16,) * 8 + (384,) in S
    # eight equal polars of rank four: K is the volume, or K is zero
    S = joint([polar((1, 2), (3, 4))] * 8)
    assert (16,) + (0,) * 9 in S and (0,) + (16,) * 8 + (384,) in S
    print("controls: 200787 volumes, ranks, and known answers agree", flush=True)
    return V, VS


def stage(V, VS):
    import check_high656hi as H
    recs = {}
    for line in IN.read_text().splitlines():
        n, g, *steps = line.split()
        recs.setdefault(n, []).append((int(g), [tuple(map(int, s.split(':'))) for s in steps]))
    left = []
    slow = [0, 0]                 # cuts compared with an empty and a nonempty answer
    for n in sorted(recs):
        d, A, get, top = H.prepare(n)
        dead = 0
        stepsleft = 0
        for number, (g, steps) in enumerate(recs[n]):
            x = get(g)
            r = H.sj.ranks(x)
            low = [e for b, e in steps if e <= CAP]
            floor = 0
            if low:
                for j in np.argsort(-(r == 3).sum(1), kind='stable'):
                    S = joint(x[j])
                    if slow[bool(S)] < 3 and len({divsq(int(v)) for v in x[j]}) == 8:
                        assert S == joint_slow(x[j], CAP, V, VS)      # independent enumeration
                        slow[bool(S)] += 1
                    floor = max(floor, min([s[-1] for s in S] + [CAP + 1]))
                    if floor > max(low):
                        break
            rest = [(b, e) for b, e in steps if e >= floor]
            if rest:
                left.append("%s %d %s" % (n, g, " ".join("%d:%d" % be for be in rest)))
                stepsleft += len(rest)
            else:
                dead += 1
        print("Joint", n, "records", len(recs[n]), "excluded", dead, "left", len(recs[n]) - dead,
              "steps left", stepsleft, flush=True)
    assert slow == [3, 3]
    print("cuts compared with the direct enumeration: empty answer", slow[0], "nonempty answer", slow[1])
    return left


if __name__ == '__main__':
    os.chdir(sys.argv[1])
    lib = ct.CDLL("./joint.so")
    assert lib.setup() == 200787
    MAXOUT = 100000
    buf = (ct.c_int * (10 * MAXOUT))()
    V, VS = controls()
    left = stage(V, VS)
    if '--generate' in sys.argv:
        OUT.write_text("".join(s + "\n" for s in left))
    else:
        assert left == OUT.read_text().splitlines()
    per = Counter(s.split()[0] for s in left)
    print("Records left after the joint comparison", {n: per[n] for n in ('t0', 't1', 't2', 't3')},
          "budget pairs", sum(len(s.split()) - 2 for s in left))
    for n in ('t0', 't1'):
        assert per[n] == 0
    print("The classes t0 and t1 are excluded")
