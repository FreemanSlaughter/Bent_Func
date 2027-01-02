"""Generator for top11_gap41.json: certificates for the cell (i,j)=(4,1) at t=992 and t=1056 with the fibre
split of top11_gap.md.  The verifier is check_top11_gap41.py, which does not import this file.

Run python3 top11_gap41_gen.py from the degree11 directory.  Needs NumPy, SciPy and highspy (as r10lp_gen.py).
Floating point only finds the certificates.  They are exact integers and check_top11_gap41.py checks them in
exact arithmetic.

Weight leaves follow r10lp_check.py (keys m0,k0,m1,k1).  A node with k0=256 and m0 fixed is split at once:
  rows 'fib'  (h,bq,bm,cc,sq,sm): the word of type h on the X cell (q,m)=(sq,sm) has weight at least the sum of
              the section floors of its fibre levels (10 on a level of 136 points, 12 on a level of 120 points);
  row  'G'    (g): the weight of f on the X cell (0,0) is at least g;
  row  'act'  (lam): sum over the X cell (1,1) of (-1)^f (x-y)/2 is at most lam/2  (aligned leaf only).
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
TARGET = {992: 844, 1056: 888}
L1_REC10 = 1440      # active transform of the section of weight 10 (line 1 of the level8 lift), see checker
# split of the node (t, m0) with k0=256: list of leaves, each a list of extra row kinds
SPLIT = {
    (992, 480): [('G', 42), ('act', 6 * L1_REC10)],
    (992, 512): [('G', 40)],
    (1056, 512): [('G', 40)],
    (1056, 544): [None],
}


def kappa(t, m0):
    """kappa of the three good fibres and of E, or None if the branch is empty."""
    for good in product((0, 1), repeat=3):
        if list(good) != sorted(good):
            continue
        for ke in (0, 1):
            if 480 + 16 * (sum(good) + ke) != m0:
                continue
            wq = sum(120 + 16 * k for k in good) + 136 - 16 * ke
            if wq == t // 2:
                return good, ke
    return None


def cell_floors(t, m0):
    good, ke = kappa(t, m0)
    sec = lambda size: 10 if size == 136 else 12
    lev0 = lambda k: 136 - 16 * k      # M=0 level of a fibre with kappa k
    lev1 = lambda k: 120 + 16 * k
    return {(0, 0): sum(sec(lev0(k)) for k in good), (1, 1): sum(sec(lev1(k)) for k in good),
            (1, 0): sec(lev0(ke)), (0, 1): sec(lev1(ke))}


def word(h, bq, bm, cc, st):
    phase, q, x, y, f, g, m, u = st
    return (f * (h & 1)) ^ (u * ((h >> 1) & 1)) ^ (q * m * (h >> 2)) ^ (bq * q) ^ (bm * m) ^ cc


class Fib:
    def __init__(self, t):
        self.t = t
        self.cell = gen.Cell(t, 4, 1, new.floors()[4, 1])

    def rows(self, m0, kind):
        S = self.cell.S
        out = []
        fl = cell_floors(self.t, m0)
        for h in (1, 2, 5, 6):
            for bq, bm, cc in product((0, 1), repeat=3):
                for (sq, sm), val in fl.items():
                    v = [-int(st[0] == 0 and st[1] == sq and st[6] == sm) * word(h, bq, bm, cc, st) for st in S]
                    out.append((('fib', h, bq, bm, cc, sq, sm, val), np.array(v, dtype=np.int64), -val))
        if kind is not None and kind[0] == 'G':
            v = [-int(st[0] == 0 and st[1] == 0 and st[6] == 0) * st[4] for st in S]
            out.append((('G', kind[1]), np.array(v, dtype=np.int64), -kind[1]))
        if kind is not None and kind[0] == 'act':
            v = [int(st[0] == 0 and st[1] == 1 and st[6] == 1) * (1 - 2 * st[4]) * (st[2] - st[3]) // 2 for st in S]
            out.append((('act', kind[1]), np.array(v, dtype=np.int64), kind[1] // 2))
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


def tree(g, fix, depth, target, leaves, vals):
    leaf, bound = g.certify(fix, [])
    if ok(bound, target):
        vals.append(bound)
        leaves.append({'fix': dict(fix), 'plain': leaf})
        return
    if fix.get('k0') == 256 and 'm0' in fix:
        node = []
        for kind in SPLIT[g.t, fix['m0']]:
            leaf, bound = g.certify(fix, g.rows(fix['m0'], kind))
            assert ok(bound, target), ('split leaf above target', fix, kind, float(bound))
            vals.append(bound)
            node.append({'kind': list(kind) if kind else None, 'cert': leaf})
        leaves.append({'fix': dict(fix), 'split': node})
        return
    key = new.KEYS[depth]
    for v in g.cell.allowed(key):
        tree(g, {**fix, key: v}, depth + 1, target, leaves, vals)


def main():
    t0 = time.time()
    out = {}
    for t, target in TARGET.items():
        g = Fib(t)
        leaves, vals = [], []
        tree(g, {}, 0, target, leaves, vals)
        live = [v for v in vals if v is not None]
        print(f't={t}: {len(leaves)} weight leaves, largest leaf bound {float(max(live)):.4f}, '
              f'bound {4 * (max(live) // 4)}; time {time.time() - t0:.0f} s', flush=True)
        out[f'{t},4,1'] = {'target': target, 'leaves': leaves}
    (HERE / 'top11_gap41.json').write_text(json.dumps(out, indent=0, sort_keys=True))
    print('wrote top11_gap41.json')


if __name__ == '__main__':
    main()
