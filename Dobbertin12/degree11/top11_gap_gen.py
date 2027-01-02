"""Generator for top11_gap.json: certificates for the cell (i,j)=(5,0) at t=992 and t=1056 with the
level-gap split of top11_gap.md.  The verifier is check_top11_gap.py, which does not import this file.

Run python3 top11_gap_gen.py from the degree11 directory.  Needs NumPy, SciPy and highspy (as r10lp_gen.py).
Floating point only finds the certificates.  They are exact integers and check_top11_gap.py checks them in
exact arithmetic.

Tree of one certificate list (one t):
  weight leaves over the four quadratic weights (m0,k0,m1,k1) as in r10lp_check.py.  A weight leaf is
  'plain' (rows of r10lp.md), or it is split by the level weight h of A=f_X on the level q=0:
    'rec'  h <= HREC:  rows  sum_{X,q=0} f <= HREC  and the active transform row
                       sum_{X,q=1} (-1)^f (x-y)/2 <= L1/2,
    'non'  h >= HREC+4: row sum_{X,q=0} f >= HREC+4, then the cubic split of top11_rows.md:
           a case II leaf and a case I tree over Dickson boxes.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import highspy
from scipy.sparse import csc_matrix

sys.dont_write_bytecode = True
import r10lp_check as new   # noqa: E402
import r10lp_gen as gen     # noqa: E402

HERE = Path(__file__).parent
D13 = (0, 256, 384, 448, 480, 496, 512, 528, 544, 576, 640, 768, 1024)
WORDS = ('X', 'Xq', 'Xm', 'Xqm', 'Z', 'Zq', 'Zm', 'Zqm')
RHO = ('', 'q', 'm', 'qm')
# Level-gap data (fixedrad_end.md, records recomputed by top11_gap_l1.cpp):
#   t=992:  q=0 has 528 points, records have h in {66,86}, largest L1 13376
#   t=1056: q=0 has 496 points, records have h=82, L1 13880
GAP = {992: (86, 13376), 1056: (82, 13880)}
TARGET = {992: 848, 1056: 896}


def zeta(st):
    return st[4] ^ st[7] ^ (st[1] & st[6])


def rho(name, st):
    return {'': 0, 'q': st[1], 'm': st[6], 'qm': st[1] ^ st[6]}[name]


def word(name, st):
    side = 0 if name[0] == 'X' else 1
    return int(st[0] == side) * (zeta(st) ^ rho(name[1:], st))


def primal(c, A, b):
    m, n = A.shape
    h = highspy.Highs()
    h.setOptionValue('output_flag', False)
    h.setOptionValue('solver', 'simplex')
    inf = highspy.kHighsInf
    lp = highspy.HighsLp()
    lp.num_col_, lp.num_row_ = n, m
    lp.col_cost_ = np.array(c, dtype=np.double)
    lp.col_lower_ = np.zeros(n)
    lp.col_upper_ = np.full(n, inf)
    lp.row_lower_ = np.full(m, -inf)
    lp.row_upper_ = np.array(b, dtype=np.double)
    lp.sense_ = highspy.ObjSense.kMaximize
    S = csc_matrix(A.astype(np.double))
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = S.indptr
    lp.a_matrix_.index_ = S.indices
    lp.a_matrix_.value_ = S.data
    h.passModel(lp)
    h.run()
    if h.modelStatusToString(h.getModelStatus()) != 'Optimal':
        return None, None
    return h.getInfo().objective_function_value, np.array(h.getSolution().col_value)


class Gap:
    def __init__(self, t):
        self.t = t
        self.cell = gen.Cell(t, 5, 0, new.floors()[5, 0])
        S = self.cell.S
        self.W = {k: np.array([word(k, st) for st in S], dtype=np.int64) for k in WORDS}
        hrec, l1 = GAP[t]
        Aq0 = np.array([int(st[0] == 0) * int(st[1] == 0) * st[4] for st in S], dtype=np.int64)
        act = np.array([int(st[0] == 0) * int(st[1] == 1) * (1 - 2 * st[4]) * (st[2] - st[3]) for st in S],
                       dtype=np.int64)
        assert all(v % 2 == 0 for v in act)
        self.REC = [(('Arec', hrec), Aq0, hrec), (('act', l1), act // 2, l1 // 2)]
        self.NON = [(('Anon', hrec + 4), -Aq0, -(hrec + 4))]
        self.II = []
        for side in (0, 1):
            for r in RHO:
                for cc in (0, 1):
                    v = np.array([-int(st[0] == side) * (zeta(st) ^ rho(r, st) ^ cc) for st in S], dtype=np.int64)
                    self.II.append((('II', side, r, cc), v, -128))

    def system(self, fix, extra):
        tags = list(self.cell.tags) + [t for t, _, _ in extra]
        A = np.concatenate([self.cell.A, np.array([v for _, v, _ in extra], dtype=np.int64)]) if extra else self.cell.A
        b = np.concatenate([self.cell.rhs(fix), np.array([r for _, _, r in extra], dtype=np.int64)]) if extra else self.cell.rhs(fix)
        return tags, A, b

    def certify(self, fix, extra):
        tags, A, b = self.system(fix, extra)
        name, val, bound, den, im, how = gen.certify(self.cell.c, A, b, self.cell.slack)
        leaf = {'scale': den, 'mult': {repr(tags[r]): k for r, k in sorted(im.items())}}
        return leaf, bound, val

    def box_rows(self, box):
        out = []
        for k in WORDS:
            lo, hi = box[k]
            if hi < 1024:
                out.append((('hi', k), self.W[k], hi))
            if lo > 0:
                out.append((('lo', k), -self.W[k], -lo))
        return out


def ok(bound, target):
    return bound is None or 4 * (bound // 4) <= target


def tree_I(g, fix, base, box, target, stats):
    leaf, bound, val = g.certify(fix, base + g.box_rows(box))
    stats['lp'] += 1
    if ok(bound, target):
        stats['vals'].append(bound)
        return leaf
    tags, A, b = g.system(fix, base + g.box_rows(box))
    v, x = primal(g.cell.c, A, b)
    for k in WORDS:
        wv = float(g.W[k] @ x)
        if all(abs(wv - d) > 1e-7 for d in D13):
            lo, hi = box[k]
            a = max(d for d in D13 if d < wv)
            bb = min(d for d in D13 if d > wv)
            assert lo <= a < bb <= hi
            low = tree_I(g, fix, base, {**box, k: (lo, a)}, target, stats)
            high = tree_I(g, fix, base, {**box, k: (bb, hi)}, target, stats)
            return {'split': [k, a, bb], 'low': low, 'high': high}
    raise AssertionError(('integral node above target', fix, box, float(bound)))


def keys_tree(g, fix, depth, target, leaves, stats):
    leaf, bound, val = g.certify(fix, [])
    stats['lp'] += 1
    if ok(bound, target):
        stats['vals'].append(bound)
        leaves.append({'fix': dict(fix), 'plain': leaf})
        return
    if depth < len(new.KEYS):
        key = new.KEYS[depth]
        for v in g.cell.allowed(key):
            keys_tree(g, {**fix, key: v}, depth + 1, target, leaves, stats)
        return
    rec, brec, _ = g.certify(fix, g.REC)
    stats['lp'] += 1
    stats['vals'].append(brec)
    stats['rec'].append(brec)
    assert ok(brec, target), ('record leaf above target', fix, float(brec))
    II, bII, _ = g.certify(fix, g.NON + g.II)
    stats['lp'] += 1
    stats['vals'].append(bII)
    stats['II'].append(bII)
    assert ok(bII, target), ('case II above target', fix, float(bII))
    vals_before = len(stats['vals'])
    I = tree_I(g, fix, g.NON, {k: (0, 1024) for k in WORDS}, target, stats)
    stats['I'].extend(stats['vals'][vals_before:])
    leaves.append({'fix': dict(fix), 'rec': rec, 'non': {'II': II, 'I': I}})


def main():
    t0 = time.time()
    out = {}
    for t, target in TARGET.items():
        g = Gap(t)
        leaves, stats = [], {'lp': 0, 'vals': [], 'rec': [], 'II': [], 'I': []}
        keys_tree(g, {}, 0, target, leaves, stats)
        live = [v for v in stats['vals'] if v is not None]
        mx = lambda s: max([float(v) for v in s if v is not None], default=float('nan'))
        print(f't={t}: {len(leaves)} weight leaves, {stats["lp"]} certified programs, largest leaf bound '
              f'{float(max(live)):.4f}, bound {4 * (max(live) // 4)}; largest record leaf {mx(stats["rec"])}, '
              f'case II {mx(stats["II"])}, case I {mx(stats["I"])}; time {time.time() - t0:.0f} s', flush=True)
        out[f'{t},5,0'] = {'target': target, 'gap': list(GAP[t]), 'leaves': leaves}
    (HERE / 'top11_gap.json').write_text(json.dumps(out, indent=0, sort_keys=True))
    print('wrote top11_gap.json')


if __name__ == '__main__':
    main()
