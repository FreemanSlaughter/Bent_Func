"""Generator for top11_gap41r.json: certificates for the cell (i,j)=(4,1) at t=992 and t=1056 with the refined
fibre split of top11_gap.md (section "The cell (4,1), refined").  The verifier is check_top11_gap41r.py, which does
not import this file and derives every configuration itself.

Run python3 top11_gap41r_gen.py from the degree11 directory.  Needs NumPy, SciPy and highspy (as r10lp_gen.py).
Floating point only finds the certificates.  They are exact integers, checked in exact arithmetic.

Weight leaves follow r10lp_check.py (keys m0,k0,m1,k1).  A node with k0=256 and m0 fixed is
  'empty' if no pattern of kappa fits the weights (the checker recomputes this), or
  'split' into items {G: g, act: lam or None}: rows 'fib' (section floors of S1 on the fibre levels), 'G' (f has
          weight at least g on the X cell (0,0)) and, if lam is not None, 'act' (sum over the X cell (1,1) of
          (-1)^f (x-y)/2 is at most lam/2).
The values of PLAN were found with the section lists of top11_gap_secscan.cpp.  Every configuration of the
three good fibres with f-weight below 48 on the cell (0,0) is aligned (two or three fibres carry the same section),
and lam is the largest absolute sum of the active transform over those configurations.
"""
import json
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
import r10lp_check as new        # noqa: E402
import top11_gap41_gen as base   # noqa: E402

HERE = Path(__file__).parent
TARGET = {992: 832, 1056: 872}
PLAN = {
    (992, 480): [(30, 11136), (48, None)],
    (992, 512): [(40, 11376), (48, None)],
    (1056, 512): [(42, 11784), (48, None)],
    (1056, 544): [(36, 11760), (48, None)],
}


def rows(g, m0, G, lam):
    out = g.rows(m0, ('G', G))
    if lam is not None:
        out += [r for r in g.rows(m0, ('act', lam)) if r[0][0] == 'act']
    return out


def tree(g, fix, depth, target, leaves, vals):
    leaf, bound = g.certify(fix, [])
    if base.ok(bound, target):
        vals.append(bound)
        leaves.append({'fix': dict(fix), 'plain': leaf})
        return
    if fix.get('k0') == 256 and 'm0' in fix:
        if base.kappa(g.t, fix['m0']) is None:
            leaves.append({'fix': dict(fix), 'empty': 'kappa'})
            return
        node = []
        for G, lam in PLAN[g.t, fix['m0']]:
            leaf, bound = g.certify(fix, rows(g, fix['m0'], G, lam))
            assert base.ok(bound, target), ('split leaf above target', fix, G, lam, float(bound))
            vals.append(bound)
            node.append({'G': G, 'act': lam, 'cert': leaf})
        leaves.append({'fix': dict(fix), 'split': node})
        return
    key = new.KEYS[depth]
    for v in g.cell.allowed(key):
        tree(g, {**fix, key: v}, depth + 1, target, leaves, vals)


def main():
    t0 = time.time()
    out = {}
    for t, target in TARGET.items():
        g = base.Fib(t)
        leaves, vals = [], []
        tree(g, {}, 0, target, leaves, vals)
        live = [v for v in vals if v is not None]
        print(f't={t}: {len(leaves)} weight leaves, largest leaf bound {float(max(live)):.4f}, '
              f'bound {4 * (max(live) // 4)}; time {time.time() - t0:.0f} s', flush=True)
        out[f'{t},4,1'] = {'target': target, 'leaves': leaves}
    (HERE / 'top11_gap41r.json').write_text(json.dumps(out, indent=0, sort_keys=True))
    print('wrote top11_gap41r.json')


if __name__ == '__main__':
    main()
