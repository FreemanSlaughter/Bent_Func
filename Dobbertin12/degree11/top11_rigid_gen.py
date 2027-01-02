"""Generator for top11_rigid.json: new case I trees for the non-record leaves of the cell (5,0) at t=992 and
t=1056, in the setting of top11_gap.json (see top11_rigid.md).  The verifier is check_top11_rigid.py, which does
not import this file.

Only the case I trees change.  Every other part of top11_gap.json (plain leaves, record leaves, case II leaves)
is kept and checked again by check_top11_rigid.py through check_top11_gap.py.  A new case I tree adds to the
rows of top11_gap.md (the old rows, the row 'Anon', and the Dickson boxes of the eight zeta words):

  'zl'   zeta-level rows.  On a side s, a word w in {f, u, f+qm, u+qm} + bq q + bm m + c has fourth part
         Gamma(Q).  On a level of zeta_s, zeta_s+q, zeta_s+m, zeta_s+q+m, or on a cell {q=b1, zeta_s=b2},
         {m=b1, zeta_s=b2}, its weight is at least the floor FL[(i',j')][1,k] of r10lp_check.floors(), where
         (i',j') is the class of the pair (Q, polar of zeta_s).  The class is not known.  The floor used is the
         least over the classes allowed by the Dickson boxes, through the table of joint weights
         (wt zeta, wt zeta+q) -> classes.
  's16'  the 16-digit words s16_s = floor(S_s/16) mod 2 with S_X=X0+X1 and S_Z=Z0+Z1.  In case I of (5,0)
         they have degree at most four, so their weight lies in {0}, [64,960], or {1024}.

Run python3 top11_rigid_gen.py [t ...] from the degree11 directory.  Needs NumPy, SciPy and highspy (as
r10lp_gen.py).  Floating point only finds the certificates.  They are exact integers, and check_top11_rigid.py
checks them in exact arithmetic.
"""
import json
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
import check_r10pairs as old   # noqa: E402
import r10lp_check as new      # noqa: E402
import top11_gap_gen as TG     # noqa: E402

HERE = Path(__file__).parent
D13 = TG.D13
WORDS = TG.WORDS
TARGET = {992: 844, 1056: 888}
S16 = ('SX', 'SZ')
S16_GAPS = ((0, 64), (960, 1024))
# ('z',b): zeta=b.  ('zq',b): zeta+q=b.  ('zm',b): zeta+m=b.  ('zqm',b): zeta+q+m=b.
# ('cq',b1,b2): q=b1 and zeta=b2.  ('cm',b1,b2): m=b1 and zeta=b2.
LEVELS = ([('z', b) for b in (0, 1)] + [('zq', b) for b in (0, 1)] + [('zm', b) for b in (0, 1)]
          + [('zqm', b) for b in (0, 1)] + [('cq', b1, b2) for b1 in (0, 1) for b2 in (0, 1)]
          + [('cm', b1, b2) for b1 in (0, 1) for b2 in (0, 1)])
LEVEL_K = {'z': 2, 'zqm': 2, 'zq': 3, 'zm': 3, 'cq': 4, 'cm': 4}
HTYPES = (1, 2, 5, 6)      # f, u, f+qm, u+qm: fourth part Gamma(Q) when P=Q
FL = new.floors()


def zeta(st):
    return st[4] ^ st[7] ^ (st[1] & st[6])


def inlevel(lev, st):
    q, m, z = st[1], st[6], zeta(st)
    k = lev[0]
    if k == 'z':
        return int(z == lev[1])
    if k == 'zq':
        return int(z ^ q == lev[1])
    if k == 'zm':
        return int(z ^ m == lev[1])
    if k == 'zqm':
        return int(z ^ q ^ m == lev[1])
    if k == 'cq':
        return int(q == lev[1] and z == lev[2])
    if k == 'cm':
        return int(m == lev[1] and z == lev[2])
    raise ValueError(lev)


def hword(h, bq, bm, c, st):
    phase, q, x, y, f, g, m, u = st
    return (f * (h & 1)) ^ (u * ((h >> 1) & 1)) ^ (q * m * (h >> 2)) ^ (bq * q) ^ (bm * m) ^ c


def s16(st):
    return ((st[2] + st[3]) // 16) % 2


def fwht(v):
    v = np.array(v, dtype=np.int64)
    h = 1
    while h < len(v):
        v = v.reshape(-1, 2, h)
        v = np.stack([v[:, 0, :] + v[:, 1, :], v[:, 0, :] - v[:, 1, :]], axis=1).reshape(-1)
        h *= 2
    return v


def joint_table(cq):
    """(wt zeta, wt zeta+q) -> set of classes (hr R, hr(R+Q)), over every quadratic zeta, with q=q0+cq."""
    bits = (np.arange(1024)[:, None] >> np.arange(10)) & 1

    def quad(edges):
        v = np.zeros(1024, dtype=np.int64)
        for e in edges:
            a, b = [i for i in range(10) if e >> i & 1]
            v ^= bits[:, a] & bits[:, b]
        return v
    q = quad(old.Q) ^ cq
    assert int(q.sum()) == (528 if cq else 496)
    table = {}
    for p in old.forms():
        cls = (old.hr(p), old.hr(set(p) ^ set(old.Q)))
        z0 = quad(p)
        a = (1024 - fwht(1 - 2 * z0)) // 2
        b = (1024 - fwht(1 - 2 * (z0 ^ q))) // 2
        for pair in set(zip(a.tolist(), b.tolist())) | set(zip((1024 - a).tolist(), (1024 - b).tolist())):
            table.setdefault(pair, set()).add(cls)
    return table


class Rigid:
    def __init__(self, t):
        self.t = t
        self.g = TG.Gap(t)
        S = self.g.cell.S
        self.JT = joint_table(int(t == 1056))
        self.W16 = {w: np.array([int(st[0] == side) * s16(st) for st in S], dtype=np.int64)
                    for side, w in enumerate(S16)}
        self.ZV = []
        seen = set()
        for side in (0, 1):
            for lev in LEVELS:
                k = LEVEL_K[lev[0]]
                for h in HTYPES:
                    for bq, bm, c in product((0, 1), repeat=3):
                        v = np.array([-int(st[0] == side) * inlevel(lev, st) * hword(h, bq, bm, c, st) for st in S],
                                     dtype=np.int64)
                        key = (side, k, v.tobytes())
                        if key not in seen:
                            seen.add(key)
                            self.ZV.append((side, k, ('zl', side, h, bq, bm, c, lev), v))

    def classes(self, box, side):
        s = 'XZ'[side]

        def union(w1, w2):
            out = set()
            for a in D13:
                if box[w1][0] <= a <= box[w1][1]:
                    for b in D13:
                        if box[w2][0] <= b <= box[w2][1]:
                            out |= self.JT.get((a, b), set())
            return out
        return sorted(union(s, s + 'q') & union(s + 'qm', s + 'm'))

    def zrows(self, box):
        cls = [self.classes(box, side) for side in (0, 1)]
        out = []
        for side, k, tag, v in self.ZV:
            fl = min(FL[c][1, k] for c in cls[side])
            if fl > 0:
                out.append((tag + (fl,), v, -fl))
        return out

    def rows16(self, box):
        out = []
        for w in S16:
            lo, hi = box[w]
            side = S16.index(w)
            if hi < 1024:
                out.append((('s16hi', side), self.W16[w], hi))
            if lo > 0:
                out.append((('s16lo', side), -self.W16[w], -lo))
        return out

    def extra(self, box):
        return self.g.NON + self.g.box_rows(box) + self.zrows(box) + self.rows16(box)


def ok(bound, target):
    return bound is None or 4 * (bound // 4) <= target


def choose_split(R, box, x):
    best = None
    for k in WORDS:
        wv = float(R.g.W[k] @ x)
        if all(abs(wv - d) > 1e-6 for d in D13):
            a = max(d for d in D13 if d < wv)
            b = min(d for d in D13 if d > wv)
            gap = min(wv - a, b - wv) / (b - a)
            if best is None or gap > best[0]:
                best = (gap, k, a, b)
    for w in S16:
        wv = float(R.W16[w] @ x)
        for a, b in S16_GAPS:
            if a + 1e-6 < wv < b - 1e-6 and box[w][0] <= a and b <= box[w][1]:
                gap = min(wv - a, b - wv) / (b - a)
                if best is None or gap > best[0]:
                    best = (gap, w, a, b)
    if best is not None:
        return best[1:]
    for k in WORDS:                 # pin a Dickson weight, so that the class table is read at one point
        lo, hi = box[k]
        if lo < hi:
            wv = int(round(float(R.g.W[k] @ x)))
            assert wv in D13 and lo <= wv <= hi
            if lo < wv:
                return k, max(d for d in D13 if d < wv), wv
            return k, wv, min(d for d in D13 if d > wv)
    return None


def tree(R, fix, box, target, stats):
    for side in (0, 1):
        if not R.classes(box, side):
            stats['empty'] += 1
            return {'empty': side}
    ex = R.extra(box)
    tags, A, b = R.g.system(fix, ex)
    v, x = TG.primal(R.g.cell.c, A, b)
    stats['lp'] += 1
    if v is None or v < target + 4 - 1e-6:
        leaf, bound, val = R.g.certify(fix, ex)
        stats['cert'] += 1
        if ok(bound, target):
            stats['vals'].append(bound)
            return leaf
        assert v is not None, ('infeasible in float but no exact contradiction', fix, box)
    split = choose_split(R, box, x)
    assert split is not None, ('integral node above target', fix, box, v)
    k, a, bb = split
    lo, hi = box[k]
    low = tree(R, fix, {**box, k: (lo, a)}, target, stats)
    high = tree(R, fix, {**box, k: (bb, hi)}, target, stats)
    return {'split': [k, a, bb], 'low': low, 'high': high}


def main():
    ts = [int(a) for a in sys.argv[1:]] or sorted(TARGET)
    gapcert = json.loads((HERE / 'top11_gap.json').read_text())
    path = HERE / 'top11_rigid.json'
    out = json.loads(path.read_text()) if path.exists() else {}
    t0 = time.time()
    for t in ts:
        target = TARGET[t]
        R = Rigid(t)
        fixes = [leaf['fix'] for leaf in gapcert[f'{t},5,0']['leaves'] if 'non' in leaf]
        trees = []
        allvals = []
        for fix in fixes:
            stats = {'lp': 0, 'cert': 0, 'empty': 0, 'vals': []}
            root = {k: (0, 1024) for k in WORDS + S16}
            I = tree(R, fix, root, target, stats)
            trees.append({'fix': fix, 'I': I})
            live = [v for v in stats['vals'] if v is not None]
            allvals += live
            print(f't={t} fix={fix}: {stats["lp"]} programs, {stats["cert"]} certified leaves, '
                  f'{stats["empty"]} empty boxes, largest leaf {float(max(live)):.4f}; time {time.time() - t0:.0f} s',
                  flush=True)
        print(f't={t}: largest case I leaf {float(max(allvals)):.4f}, bound {4 * (max(allvals) // 4)}', flush=True)
        out[f'{t},5,0'] = {'target': target, 'gap': list(TG.GAP[t]), 'trees': trees}
        path.write_text(json.dumps(out, sort_keys=True, separators=(',', ':')))
        print('wrote', path.name, flush=True)


if __name__ == '__main__':
    main()
