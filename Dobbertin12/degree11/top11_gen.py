"""Generator for top11.json: certificates for the cell (i,j)=(5,0) at t=992 and t=1056 with the cubic split
of top11_rows.md.  The verifier is check_top11.py, which does not import this file.

Run python3 top11_gen.py from the degree11 directory.  Needs NumPy, SciPy and highspy (as r10lp_gen.py).
Floating point only finds the certificates.  They are exact integers and check_top11.py checks them in
exact arithmetic.
"""
import json
import sys
import time
from fractions import Fraction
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


class Split:
    def __init__(self, cell):
        self.cell = cell
        S = cell.S
        self.W = {k: np.array([word(k, st) for st in S], dtype=np.int64) for k in WORDS}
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


def tree_I(sp, fix, box, target, stats):
    leaf, bound, val = sp.certify(fix, sp.box_rows(box))
    stats['lp'] += 1
    if ok(bound, target):
        stats['vals'].append(bound)
        return leaf
    tags, A, b = sp.system(fix, sp.box_rows(box))
    v, x = primal(sp.cell.c, A, b)
    for k in WORDS:
        wv = float(sp.W[k] @ x)
        if all(abs(wv - d) > 1e-7 for d in D13):
            lo, hi = box[k]
            a = max(d for d in D13 if d < wv)
            bb = min(d for d in D13 if d > wv)
            assert lo <= a < bb <= hi
            low = tree_I(sp, fix, {**box, k: (lo, a)}, target, stats)
            high = tree_I(sp, fix, {**box, k: (bb, hi)}, target, stats)
            return {'split': [k, a, bb], 'low': low, 'high': high}
    raise AssertionError(('integral node above target', fix, box, float(bound)))


def keys_tree(sp, fix, depth, target, leaves, stats):
    leaf, bound, val = sp.certify(fix, [])
    stats['lp'] += 1
    if ok(bound, target):
        stats['vals'].append(bound)
        leaves.append({'fix': dict(fix), 'plain': leaf})
        return
    if depth < len(new.KEYS):
        key = new.KEYS[depth]
        for v in sp.cell.allowed(key):
            keys_tree(sp, {**fix, key: v}, depth + 1, target, leaves, stats)
        return
    leafII, boundII, _ = sp.certify(fix, sp.II)
    stats['lp'] += 1
    stats['vals'].append(boundII)
    assert ok(boundII, target), ('case II above target', fix, float(boundII))
    treeI = tree_I(sp, fix, {k: (0, 1024) for k in WORDS}, target, stats)
    leaves.append({'fix': dict(fix), 'II': leafII, 'I': treeI})


def main():
    t0 = time.time()
    targets = {992: 896, 1056: 944}
    out = {}
    for t, target in targets.items():
        cell = gen.Cell(t, 5, 0, new.floors()[5, 0])
        sp = Split(cell)
        leaves, stats = [], {'lp': 0, 'vals': []}
        keys_tree(sp, {}, 0, target, leaves, stats)
        live = [v for v in stats['vals'] if v is not None]
        print(f't={t}: {len(leaves)} weight leaves, {stats["lp"]} certified programs, largest leaf bound '
              f'{float(max(live)):.4f}, bound {4 * (max(live) // 4)}, time {time.time() - t0:.0f} s', flush=True)
        out[f'{t},5,0'] = {'target': target, 'leaves': leaves}
    (HERE / 'top11.json').write_text(json.dumps(out, indent=0, sort_keys=True))
    print('wrote top11.json')


if __name__ == '__main__':
    main()
