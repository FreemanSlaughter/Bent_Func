"""Generator for top11_c51.json: certificates for the cell (i,j)=(5,1) at t=992 and t=1056 (see top11_c51.md).
The verifier is check_top11_c51.py, which does not import this file.

Run python3 top11_c51_gen.py from the degree11 directory.  Needs NumPy, SciPy and highspy (as r10lp_gen.py).
Floating point only finds the certificates.  They are exact integers and check_top11_c51.py checks them in exact
arithmetic.

Weight leaves follow r10lp_check.py (keys m0,k0,m1,k1).  A node with k0=256 and m0 fixed is split at once.  Each
leaf of the split carries the fibre rows and one more row:
  rows 'fib'  (h,bq,bm,cc,sq,sm,val): the word of type h plus bq q+bm m+cc has weight at least val on the X cell
              (q,m)=(sq,sm), where val sums the section floors of the fibre levels in the cell (8 on a level of a
              balanced fibre, 4 on a level of the special fibre);
  row  'Ulev' (v): u has weight at least v on the X level m=0 (level gap for the pair (M,u));
  row  'act'  (lam): sum over the X cell (q,m)=(1,1) of (-1)^u (x-y)/2 is at most lam/2 (class 232 leaf).
"""
import json
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
import r10lp_check as new   # noqa: E402
import r10lp_gen as gen     # noqa: E402

HERE = Path(__file__).parent
TARGET = {992: 792, 1056: 836}
L1N232 = 11808      # largest L1 of the active transform of a class-232 record on M=1 outside E (top11_c51_l1n.cpp)
# split of the node (t, m0) with k0=256: one list of leaves, each with its extra row
SPLIT = {
    (992, 496): [('Ulev', 86), ('act', L1N232)],
    (992, 528): [('Ulev', 82)],
    (1056, 496): [('Ulev', 86), ('act', L1N232)],
    (1056, 528): [('Ulev', 82)],
}


def pattern(t, m0):
    """(E is the special fibre, points of M=1 on the special fibre), from wt M=m0 and wt q=t/2."""
    out = []
    for special, s1 in product((True, False), (112, 144)):
        wm = 3 * 128 + s1
        wq = 3 * 128 + (256 - s1) if special else s1 + 2 * 128 + 128
        if wm == m0 and wq == t // 2:
            out.append((special, s1))
    assert len(out) == 1, (t, m0, out)
    return out[0]


def cell_floors(t, m0):
    special, s1 = pattern(t, m0)
    if special:
        return {(0, 0): 3 * 8, (1, 1): 3 * 8, (1, 0): 4, (0, 1): 4}
    return {(0, 0): 4 + 2 * 8, (1, 1): 4 + 2 * 8, (1, 0): 8, (0, 1): 8}


def word(h, bq, bm, cc, st):
    phase, q, x, y, f, g, m, u = st
    return (f * (h & 1)) ^ (u * ((h >> 1) & 1)) ^ (q * m * (h >> 2)) ^ (bq * q) ^ (bm * m) ^ cc


class Fib:
    def __init__(self, t):
        self.t = t
        self.cell = gen.Cell(t, 5, 1, new.floors()[5, 1])

    def rows(self, m0, kind):
        S = self.cell.S
        out = []
        fl = cell_floors(self.t, m0)
        for h in (1, 2, 5, 6):
            for bq, bm, cc in product((0, 1), repeat=3):
                for (sq, sm), val in fl.items():
                    v = [-int(st[0] == 0 and st[1] == sq and st[6] == sm) * word(h, bq, bm, cc, st) for st in S]
                    out.append((('fib', h, bq, bm, cc, sq, sm, val), np.array(v, dtype=np.int64), -val))
        if kind[0] == 'Ulev':
            v = [-int(st[0] == 0 and st[6] == 0) * st[7] for st in S]
            out.append((('Ulev', kind[1]), np.array(v, dtype=np.int64), -kind[1]))
        elif kind[0] == 'act':
            v = [int(st[0] == 0 and st[1] == 1 and st[6] == 1) * (1 - 2 * st[7]) * (st[2] - st[3]) // 2 for st in S]
            out.append((('act', kind[1]), np.array(v, dtype=np.int64), kind[1] // 2))
        else:
            raise AssertionError(kind)
        return out

    def certify(self, fix, extra):
        tags = list(self.cell.tags) + [t for t, _, _ in extra]
        A = np.concatenate([self.cell.A, np.array([v for _, v, _ in extra], dtype=np.int64)]) if extra else self.cell.A
        rhs = self.cell.rhs(fix)
        b = np.concatenate([rhs, np.array([r for _, _, r in extra], dtype=np.int64)]) if extra else rhs
        name, val, bound, den, im, how = gen.certify(self.cell.c, A, b, self.cell.slack)
        return {'scale': den, 'mult': {repr(tags[r]): k for r, k in sorted(im.items())}}, bound


def ok(bound, target):
    return bound is None or 4 * (bound // 4) <= target


def tree(g, fix, depth, target, leaves, vals, log):
    leaf, bound = g.certify(fix, [])
    if ok(bound, target):
        vals.append(bound)
        leaves.append({'fix': dict(fix), 'plain': leaf})
        log.append((dict(fix), 'plain', None if bound is None else float(bound)))
        return
    if fix.get('k0') == 256 and 'm0' in fix:
        node = []
        for kind in SPLIT[g.t, fix['m0']]:
            leaf, bound = g.certify(fix, g.rows(fix['m0'], kind))
            assert ok(bound, target), ('split leaf above target', fix, kind, float(bound))
            vals.append(bound)
            node.append({'kind': list(kind), 'cert': leaf})
            log.append((dict(fix), kind, None if bound is None else float(bound)))
        leaves.append({'fix': dict(fix), 'split': node})
        return
    key = new.KEYS[depth]
    for v in g.cell.allowed(key):
        tree(g, {**fix, key: v}, depth + 1, target, leaves, vals, log)


def main():
    t0 = time.time()
    out = {}
    for t, target in TARGET.items():
        g = Fib(t)
        leaves, vals, log = [], [], []
        tree(g, {}, 0, target, leaves, vals, log)
        for fix, kind, b in log:
            print(f'  t={t} {fix} {kind}: {"empty" if b is None else f"{b:.4f}"}')
        live = [v for v in vals if v is not None]
        print(f't={t}: {len(leaves)} weight leaves, largest leaf bound {float(max(live)):.4f}, '
              f'bound {4 * (max(live) // 4)}; time {time.time() - t0:.0f} s', flush=True)
        out[f'{t},5,1'] = {'target': target, 'leaves': leaves}
    (HERE / 'top11_c51.json').write_text(json.dumps(out, indent=0, sort_keys=True))
    print('wrote top11_c51.json')


if __name__ == '__main__':
    main()
