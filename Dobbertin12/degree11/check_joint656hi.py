"""Historical endpoint experiment only. Use verify_finish656.sh for the complete test.
The original joint656hi.json was absent from the working branch.

Joint comparison of eight parallel sections through their common fourth part, applied to
the phase records left by check_high656hi.py.  See joint656hi.md.  Needs NumPy 2+.
Budget steps with a cap on e above 611 are kept, since the candidate list stops there.

    python3 check_joint656hi.py WORKDIR [--generate]

WORKDIR must contain joint.so (from joint656hi.cpp) and the files gen*.in and c* written
there by check_high656hi.py.  With --generate the list of remaining records is written next
to this file.  Without it the stored list is compared with the recomputed one.
"""
import sys, os, itertools, random, json
import ctypes as ct
from pathlib import Path
from collections import Counter

import numpy as np

HERE = Path(__file__).resolve().parent
IN = HERE / 'high656hi_survivors.txt'
OUT = HERE / 'joint656hi_survivors.txt'
CERTS = HERE / 'joint656hi.json'
CAP = 551                         # costs up to which two light sections suffice
CAPMAX = 611                      # the candidate set of the helper is complete up to this cost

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
    assert p.shape == (8,) and cap <= CAPMAX
    n = lib.joint(ct.c_void_p(p.ctypes.data), cap, buf, MAXOUT)
    assert n >= 0
    return {tuple(buf[10 * i:10 * i + 10]) for i in range(n)}


def jointforms(forms, cap):
    """The same for eight fourth forms in place of divided squares, all of half-rank three."""
    f = (ct.c_ulonglong * 16)(*sum([[v & (2 ** 64 - 1), v >> 64] for v in forms], []))
    n = lib.jointforms(f, cap, buf, MAXOUT)
    assert n >= 0
    return {tuple(buf[10 * i:10 * i + 10]) for i in range(n)}


def product(*forms):
    """The product of four linear forms, given by their coefficient masks."""
    c = Counter()
    for q in itertools.product(*[[i for i in range(8) if f >> i & 1] for f in forms]):
        if len(set(q)) == 4:
            c[sum(1 << a for a in q)] += 1
    return pack([s for s, k in c.items() if k % 2])


def planted(rng):
    """Cuts built around a known K.  The helper must find K in each of the three families
    that need sections of weight 24."""
    def basis():
        while True:
            l = [rng.randrange(1, 256) for _ in range(8)]
            if rank(l) == 8:
                return l
    def low(kind):
        l = basis()
        if kind == 16:
            return product(*l[:4])
        f = product(*l[:4]) ^ product(l[0], l[1], l[4], l[5])
        if kind == 24:
            return f
        if kind == '28a':
            return f ^ product(l[0], l[1], l[6], l[7])
        return product(*l[:4]) ^ product(l[0], l[4], l[5], l[6])            # 28b
    cases = [(575, [16] + [24] * 7, 552), (580, [24] * 8, 576), (590, ['28a'] + [24] * 7, 588),
             (590, [24, '28b'] + [24] * 6, 588), (605, ['28b', '28a'] + [24] * 6, 600)]
    for cap, kinds, total in cases:
        for _ in range(3):
            K = rng.getrandbits(70)
            F = [low(k) for k in kinds]
            floors = tuple(floor_weight(*ranks(f)) for f in F)
            assert floors == tuple(28 if isinstance(k, str) else k for k in kinds)
            want = (floor_weight(*ranks(K)),) + floors + (total,)
            assert want in jointforms([K ^ f for f in F], cap), (cap, kinds)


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
    planted(rng)
    print("controls: 200787 volumes, ranks, known answers, and 15 planted cuts agree", flush=True)
    return V, VS


def least_even(H, sig, hr, e):
    """Least inactive even weight compatible with a signature at the cap e.  The even word
    has fourth part K, so its weight is at least the rank floor sig[0], and it is zero or at
    least 32 if K=0.  Every odd section must pass the individual comparison with it."""
    sj = H.sj
    for a in sj.weights:
        if a < sig[0] or (sig[0] == 0 and 0 < a < 32):
            continue
        total = 0
        for h, f in zip(hr, sig[1:9]):
            total += min([cost(h, d) for d in sj.weights if d >= f and sj.possible(h, a, d)] + [10 ** 6])
        if total <= e:
            return a
    return 999


def period(n, g, x, r, cap):
    """A budget step with b below 16 and this cap on e.  Then a=0 and K=0 on every cut, so a
    section of rank six costs at least 96 and one of rank four at least 48.  On a cut where
    this leaves less than 36, every section of rank six has weight below 44 and is invariant
    along its radical.  Returns True if the joined identifications give a period t of the odd
    word for which the derivative of R has degree at least four, as in check_high640."""
    import check_high640 as h640
    six = (r == 3).sum(1)
    t0 = 96 * six + 48 * (r == 2).sum(1)
    plain = r.max(1) <= 3
    if (t0[plain] > cap).any():
        return True                                   # the cost of some cut exceeds the cap
    need = plain & (six > 0) & (cap - t0 < 36)
    if not need.any():
        return False
    P, first, edges = h640.join(n, r, x, need)
    X = np.arange(2048)
    d, k, *a = map(int, Path('gen' + n + '.in').read_text().split())
    M = set(a[:k])
    M ^= {int((1 << int(i)) | (1 << int(j))) for z, (i, j) in enumerate(zip(*np.tril_indices(11, -1))) if g >> z & 1}
    R = sum(((X & (u | v)) == (u | v)).astype(int) for u, v in itertools.combinations(M, 2)) % 2
    for t in range(1, 2048):
        if np.all(P == P[X ^ t]) and max([i.bit_count() for i in h640.anf(R ^ R[X ^ t])] + [0]) >= 4:
            return True
    return False


def stage(V, VS, stored):
    import check_high656hi as H
    recs = {}
    for line in IN.read_text().splitlines():
        n, g, *steps = line.split()
        recs.setdefault(n, []).append((int(g), [tuple(map(int, s.split(':'))) for s in steps]))
    left = []
    certs = {}
    slow = [0, 0]                 # cuts compared with an empty and a nonempty answer
    wide = 0                      # cuts on which the plane test was compared with its omission
    cnt = Counter()
    firstfail = []                # least bound that the multipliers of a certified step do not reach
    for n in sorted(recs):
        d, A, get, top = H.prepare(n)
        MK = H.masks(n, d)
        inc = A.sum(0).max()
        pool = H.Pool(A, stored.get(n, []))
        dead = 0
        stepsleft = 0
        for g, steps in recs[n]:
            x = get(g)
            r = H.sj.ranks(x)
            low = [e for b, e in steps if e <= CAPMAX]
            floor = 0
            sigs = {}
            if low:
                E = max(low)      # the candidate list must be complete up to the largest cap
                for j in np.argsort(-(r == 3).sum(1), kind='stable'):
                    if min(slow) < 3 and len({divsq(int(v)) for v in x[j]}) == 8:
                        S = joint(x[j], CAP)
                        if slow[bool(S)] < 3:
                            assert S == joint_slow(x[j], CAP, V, VS)      # independent enumeration
                            slow[bool(S)] += 1
                    if E >= 576 and wide < 2:
                        p = np.ascontiguousarray(x[j], np.int32)
                        lib.unfiltered(ct.c_void_p(p.ctypes.data), 6, 64)   # aborts on a mismatch
                        wide += 1
                    sigs[j] = joint(x[j], E)
                    floor = max(floor, min([s[-1] for s in sigs[j]] + [E + 1]))
                    if floor > E:
                        break
            cnt['floor'] += sum(e < floor for b, e in steps)
            rest = []
            for b, e in steps:
                if e < floor:
                    continue
                if b < 16 and period(n, g, x, r, e):
                    cnt['period'] += 1
                    continue
                if e <= CAPMAX:
                    # all cuts were visited: combine the floors of the joint comparison
                    # with those of the earlier tests
                    assert len(sigs) == len(A)
                    hr = [tuple(map(int, row)) for row in r]
                    yj = np.array([min([least_even(H, s, hr[j], e) for s in sigs[j] if s[-1] <= e] + [999])
                                   for j in range(len(A))])
                    yo = H.floors(x, r, np.array([e]), H.slopes(d, g, top, MK))[:, 0]
                    y = np.maximum(yj, yo)
                    if y.max() > b or y.sum() > b * inc:
                        cnt['direct'] += 1
                        continue
                    if pool.certified(b, y) or (building and pool.solve(b, y)):
                        cnt['certified'] += 1
                        # Negative controls.  The rows must not certify the bound from either
                        # family of floors alone, and they must fail from some larger bound on.
                        # No valid row certifies 2048, since every point may carry its maximum.
                        probe = H.Pool(A, pool.rows())
                        assert probe.certified(b, y) and not probe.certified(b, yo) and not probe.certified(b, yj)
                        fail = next(v for v in range(b, 2050) if not probe.certified(v, y))
                        assert b < fail <= 2048 and (y <= A.sum(1) * probe.cap).all()
                        firstfail.append(fail)
                        cnt['controls'] += 1
                        continue
                rest.append((b, e))
            if rest:
                left.append("%s %d %s" % (n, g, " ".join("%d:%d" % be for be in rest)))
                stepsleft += len(rest)
            else:
                dead += 1
        certs[n] = pool.rows()
        print("Joint", n, "records", len(recs[n]), "excluded", dead, "left", len(recs[n]) - dead,
              "steps left", stepsleft, flush=True)
    assert slow == [3, 3] and wide == 2
    print("cuts compared with the direct enumeration: empty answer", slow[0], "nonempty answer", slow[1])
    print("cuts compared without the plane test", wide)
    print("steps excluded by the joint floor", cnt['floor'], "by a period", cnt['period'],
          "by the incidence tests", cnt['direct'], "by a multiplier", cnt['certified'])
    assert cnt['controls'] == cnt['certified']
    print("multiplier steps with negative controls", cnt['controls'], "first bounds not certified", firstfail)
    return left, certs


if __name__ == '__main__':
    if '--generate' not in sys.argv and not CERTS.exists():
        raise SystemExit('Archived endpoint experiment. Run bash verify_finish656.sh for the complete check.')
    os.chdir(sys.argv[1])
    lib = ct.CDLL("./joint.so")
    assert lib.setup() == 200787
    MAXOUT = 100000
    buf = (ct.c_int * (10 * MAXOUT))()
    V, VS = controls()
    import check_high656hi as H0
    H0.pool_controls()                       # the multiplier test on systems with known optimum
    building = '--generate' in sys.argv
    stored = {} if building else json.loads(CERTS.read_text())
    left, certs = stage(V, VS, stored)
    if building:
        OUT.write_text("".join(s + "\n" for s in left))
        CERTS.write_text(json.dumps(certs, separators=(',', ':')))
    else:
        assert left == OUT.read_text().splitlines()
        assert certs == stored                                          # no idle multiplier
    per = Counter(s.split()[0] for s in left)
    print("Records left after the joint comparison", {n: per[n] for n in ('t0', 't1', 't2', 't3')},
          "budget pairs", sum(len(s.split()) - 2 for s in left))
    assert not left, "a phase record survives"
    print("The classes t0, t1, t2, and t3 are excluded")
