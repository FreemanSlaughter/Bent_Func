"""Exact verifier for top11_gap41.json (see top11_gap.md, section on the cell (4,1)).

Cell (i,j)=(4,1) at t=992 and t=1056, where e=0.  The local states, the rows and the weight floors are those of
r10lp.md, imported from check_r10pairs.py and r10lp_check.py.  In a weight node with wt(q+M)=256 the ten-space
splits into four cosets of the eight-space V=rad(P+Q), the fibres.  On three of them q=M (the good fibres), on the
fourth, E={q+M=1}, q=M+1.  On each fibre M is a nonsingular quadric m8+kappa, and every word with quartic part
Gamma(Q) or Gamma(P) restricts to an eight-bit word with quartic part Gamma(P restricted to V).  New rows:

  'fib' (h,bq,bm,cc,sq,sm,val): the word of type h (as in r10lp_check.row, h in 1,2,5,6) plus bq q+bm m+cc has
        weight at least val on the X cell (q,m)=(sq,sm).  val is the sum over the fibre levels in the cell of the
        section floor, 10 on a level of 136 points and 12 on a level of 120 points.
  'G'   (g): f has weight at least g on the X cell (0,0), the union of the inactive levels of the good fibres.
  'act' (lam): sum over the X cell (1,1) of (-1)^f (x-y)/2 is at most lam/2.

The section facts used (computed by top11_gap_fib.cpp, twice, and by the level8 programs of fixedrad_end.md):
  S1. On a level of 136 points the least section weights are 10, then 16.  On a level of 120 points the least is 12.
  S2. In the coset (modulo quadratics) of the section of weight 10, the only section of weight at most 20 on a
      level of 136 points is that section itself, and every section on a level of 120 points has weight at least 20.
The checker derives from S1 and S2 the least weight of f on the cell (0,0) in every configuration, and checks that
the leaves of each split node cover all configurations.  It recomputes the active transform of the section of
weight 10 directly.

Run python3 check_top11_gap41.py from the degree11 directory.  Standard library only (plus the archive files).
"""
import json
import sys
import time
from ast import literal_eval
from fractions import Fraction
from itertools import product
from pathlib import Path

sys.dont_write_bytecode = True
import check_r10pairs as old   # noqa: E402
import r10lp_check as new      # noqa: E402

HERE = Path(__file__).parent
OLD_KINDS = {'o', 'P', 'n', 'q', 'm', 'k', 'w', 'F', 'O'}
TARGET = {992: 844, 1056: 888}
LINE1 = (10, 0, 10, 14, 48, 50, 52, 56, 194, 196, 200, 208, 224)   # first line of the level8 lift (weight 10)
SECTION = {136: 10, 120: 12}        # S1: least section weight on a level of that size
NEXT136 = 16                         # S1: next section weight on a level of 136 points
COSET10 = {136: 22, 120: 20}         # S2: least weight of another section in the coset of the weight-10 section


# ---------------------------------------------------------------------------------------------------------
# The eight-bit record

def fwt(a):
    a = list(a)
    h = 1
    while h < len(a):
        for s in range(0, len(a), 2 * h):
            for k in range(s, s + h):
                a[k], a[k + h] = a[k] + a[k + h], a[k] - a[k + h]
        h *= 2
    return a


def Qf(x):
    return bin(x & (x >> 1) & 85).count('1') % 2


def record10():
    """Returns (weight on level 0, size of level 0, L1 of the active transform on level 1)."""
    h, e, n, *mons = LINE1
    assert n == len(mons)
    V = [(bin(i & (i >> 1) & 85).count('1') >> 1) & 1 for i in range(256)]   # Gamma_2 of the standard form
    for v in mons:
        for i in range(256):
            V[i] ^= int(i & v == v)
    assert all(bin(v).count('1') <= 3 for v in mons)
    w0 = sum(V[i] for i in range(256) if Qf(i) == 0)
    size0 = sum(1 for i in range(256) if Qf(i) == 0)
    W = fwt([(1 - 2 * V[i]) * Qf(i) for i in range(256)])
    assert sum(w * w for w in W) == 256 * 120
    return w0, size0, sum(abs(w) for w in W)


# ---------------------------------------------------------------------------------------------------------
# Fibre structure of a weight node with k0=256

def kappas(t, m0):
    """All (kappa of the good fibres sorted, kappa of E) with wt M = m0 and wt q = t/2."""
    out = []
    for good in product((0, 1), repeat=3):
        if list(good) != sorted(good):
            continue
        for ke in (0, 1):
            wm = sum(120 + 16 * k for k in good) + 120 + 16 * ke
            wq = sum(120 + 16 * k for k in good) + 256 - (120 + 16 * ke)
            if wm == m0 and wq == t // 2:
                out.append((good, ke))
    return out


def cell_floors(good, ke):
    lev0 = lambda k: 136 - 16 * k     # points of the fibre with M=0
    lev1 = lambda k: 120 + 16 * k
    return {(0, 0): sum(SECTION[lev0(k)] for k in good), (1, 1): sum(SECTION[lev1(k)] for k in good),
            (1, 0): SECTION[lev0(ke)], (0, 1): SECTION[lev1(ke)]}


def configurations(good):
    """Lower bounds for f on the cell (0,0), one per configuration of the three good sections, and whether the
    configuration is the aligned one (three copies of the weight-10 section).  Uses S1 and S2 only."""
    sizes = [136 - 16 * k for k in good]
    out = []
    # some fibre of 136 points carries the section of weight 10: the others lie in its coset
    for r in range(3):
        if sizes[r] != 136:
            continue
        choices = []
        for i, s in enumerate(sizes):
            if i == r:
                choices.append([('rec', 10)])
            elif s == 136:
                choices.append([('rec', 10), ('other', COSET10[136])])
            else:
                choices.append([('other', COSET10[120])])
        for combo in product(*choices):
            aligned = all(c[0] == 'rec' for c in combo)
            out.append((sum(c[1] for c in combo), aligned))
    # no fibre carries the section of weight 10
    out.append((sum(NEXT136 if s == 136 else SECTION[120] for s in sizes), False))
    return out


# ---------------------------------------------------------------------------------------------------------
# Rows and leaves

def word(h, bq, bm, cc, st):
    phase, q, x, y, f, g, m, u = st
    return (f * (h & 1)) ^ (u * ((h >> 1) & 1)) ^ (q * m * (h >> 2)) ^ (bq * q) ^ (bm * m) ^ cc


def coef(tag, st, ctx, floors, allowed):
    """allowed maps each new row kind permitted in the leaf to its required value (None for 'fib')."""
    k = tag[0]
    if k in OLD_KINDS:
        return new.row(tag, st, ctx)
    assert k in allowed, ('row not allowed in this leaf', tag)
    assert k == 'fib' or tag[1] == allowed[k], ('row value differs from the leaf', tag, allowed[k])
    phase, q, x, y, f, g, m, u = st
    if k == 'fib':
        _, h, bq, bm, cc, sq, sm, val = tag
        assert h in (1, 2, 5, 6) and (bq, bm, cc) in set(product((0, 1), repeat=3)), tag
        assert val == floors[sq, sm], ('fibre floor differs from the derived one', tag, floors[sq, sm])
        return -int(phase == 0 and q == sq and m == sm) * word(h, bq, bm, cc, st), -val
    if k == 'G':
        return -int(phase == 0 and q == 0 and m == 0) * f, -tag[1]
    if k == 'act':
        assert (x - y) % 2 == 0
        return int(phase == 0 and q == 1 and m == 1) * (1 - 2 * f) * (x - y) // 2, tag[1] // 2
    raise AssertionError(('unknown row', tag))


def check_leaf(states, ctx, leaf, floors, allowed):
    scale = leaf['scale']
    assert type(scale) is int and scale >= 0
    terms = [(literal_eval(t), v) for t, v in leaf['mult'].items()]
    assert all(type(v) is int and v > 0 for _, v in terms)
    limit = None
    for st in states:
        a = b = 0
        for tag, mult in terms:
            v, w = coef(tag, st, ctx, floors, allowed)
            a += mult * v
            b += mult * w
        assert a >= scale * st[0] * (st[4] + st[5]), ('pointwise check failed', st)
        if limit is None:
            limit = b
        assert limit == b, 'right side depends on the state'
    if scale == 0:
        assert limit < 0, 'Farkas certificate does not give a contradiction'
        return None
    return Fraction(limit, scale)


def check_split(t, m0, node, lam):
    """Checks that the leaves of a split node cover every configuration.  Returns the fibre floors."""
    ks = kappas(t, m0)
    assert len(ks) == 1, ('fibre pattern not unique', t, m0, ks)
    good, ke = ks[0]
    floors = cell_floors(good, ke)
    confs = configurations(good)
    kinds = [tuple(n['kind']) if n['kind'] else None for n in node]
    for g, aligned in confs:
        assert g >= floors[0, 0]
        covered = False
        for kind in kinds:
            if kind is None:
                covered = True                       # floors only
            elif kind[0] == 'G' and g >= kind[1]:
                covered = True
            elif kind[0] == 'act' and aligned and kind[1] == lam:
                covered = True
        assert covered, ('configuration not covered', t, m0, g, aligned, kinds)
    return floors


def check_cell(key, cert, lam):
    t, i, j = map(int, key.split(','))
    assert (i, j) == (4, 1) and t in (992, 1056), 'the split is proved only for the cell (4,1) with e=0'
    bounds = new.floors()[i, j]
    states = list(old.states(0))
    vals = []
    for leaf in cert['leaves']:
        fix = leaf['fix']
        assert set(fix) <= set(new.KEYS)
        ctx = (t // 2, i, j, bounds, fix)
        if 'plain' in leaf:
            assert set(leaf) == {'fix', 'plain'}
            vals.append(check_leaf(states, ctx, leaf['plain'], {}, {}))
            continue
        assert set(leaf) == {'fix', 'split'}
        assert fix.get('k0') == 256 and 'm0' in fix, ('split only at a node with wt(q+M)=256', fix)
        floors = check_split(t, fix['m0'], leaf['split'], lam)
        for n in leaf['split']:
            allowed = {'fib': None}
            if n['kind']:
                allowed[n['kind'][0]] = n['kind'][1]
            vals.append(check_leaf(states, ctx, n['cert'], floors, allowed))
    for full in product(new.allowed(i), new.allowed(j), new.allowed(i), new.allowed(j)):
        d = dict(zip(new.KEYS, full))
        assert any(all(d[k] == v for k, v in leaf['fix'].items()) for leaf in cert['leaves']), ('uncovered', d)
    live = [v for v in vals if v is not None]
    bound = 4 * (max(live) // 4)
    assert bound <= cert['target'], ('the leaves do not prove the stated bound', bound, cert['target'])
    return max(live), bound, len(vals)


def expect_failure(label, fn):
    try:
        fn()
    except AssertionError as exc:
        print(f'  control passed (rejected): {label}: {str(exc)[:90]}')
        return
    raise SystemExit(f'NEGATIVE CONTROL FAILED: {label} was accepted')


def controls(cert, lam):
    print('negative controls (each must be rejected):')
    key = '992,4,1'
    c = cert[key]

    def split_node(bad, m0):
        return next(l for l in bad['leaves'] if 'split' in l and l['fix']['m0'] == m0)['split']

    def no_active():
        bad = json.loads(json.dumps(c))
        n = next(n for n in split_node(bad, 480) if n['kind'] and n['kind'][0] == 'act')
        n['cert']['mult'] = {t: v for t, v in n['cert']['mult'].items() if not t.startswith("('act'")}
        check_cell(key, bad, lam)
    expect_failure('aligned leaf without the active row', no_active)

    def no_cancellation():
        check_cell(key, c, 12 * 1440)
    expect_failure('active row with the value 12 L1 that ignores the alignment', no_cancellation)

    def strong_g():
        bad = json.loads(json.dumps(c))
        n = next(n for n in split_node(bad, 480) if n['kind'] and n['kind'][0] == 'G')
        n['kind'] = ['G', 44]
        check_cell(key, bad, lam)
    expect_failure('leaf G>=44 where only 42 follows from S1 and S2', strong_g)

    def wrong_floor():
        bad = json.loads(json.dumps(c))
        for n in split_node(bad, 480):
            n['cert']['mult'] = {t.replace(", 0, 0, 30)", ", 0, 0, 36)"): v for t, v in n['cert']['mult'].items()}
        check_cell(key, bad, lam)
    expect_failure('floor 12 per fibre on levels of 136 points', wrong_floor)

    def other_pattern():
        bad = json.loads(json.dumps(c))
        next(l for l in bad['leaves'] if 'split' in l and l['fix']['m0'] == 512)['fix']['m0'] = 480
        check_cell(key, bad, lam)
    expect_failure('split of the node m0=512 used for m0=480', other_pattern)

    def claim_lower():
        bad = json.loads(json.dumps(c))
        bad['target'] -= 4
        check_cell(key, bad, lam)
    expect_failure('claimed bound lowered by four', claim_lower)

    def missing_leaf():
        bad = json.loads(json.dumps(c))
        bad['leaves'] = [l for l in bad['leaves'] if l['fix'].get('k0') != 512]
        check_cell(key, bad, lam)
    expect_failure('weight leaves with wt(q+M)=512 removed', missing_leaf)

    def other_cell():
        check_cell('992,5,0', c, lam)
    expect_failure('certificate used in the cell (5,0)', other_cell)


def main():
    t0 = time.time()
    w0, size0, l1 = record10()
    assert (w0, size0, l1) == (10, 136, 1440), (w0, size0, l1)
    lam = 6 * l1
    print(f'section of weight {w0} on the level of {size0} points: active transform absolute sum {l1}, '
          f'aligned value 6*{l1} = {lam}')
    for t in (992, 1056):
        for m0 in (480, 512, 544):
            ks = kappas(t, m0)
            if ks:
                good, ke = ks[0]
                print(f'  t={t} wt M={m0}: kappa of the good fibres {good}, of E {ke}; floors {cell_floors(good, ke)}; '
                      f'least f on cell (0,0) by configuration {sorted(set(configurations(good)))}')
            else:
                print(f'  t={t} wt M={m0}: no fibre pattern')
    cert = json.loads((HERE / 'top11_gap41.json').read_text())
    print('cell (4,1), fibre split of top11_gap.md')
    print('   t   leaves   largest leaf bound   bound on w   r10lp.md')
    for key in sorted(cert, key=lambda s: int(s.split(',')[0])):
        best, bound, n = check_cell(key, cert[key], lam)
        t = int(key.split(',')[0])
        assert bound == cert[key]['target'] == TARGET[t]
        print(f'{t:5d}   {n:6d}   {float(best):18.4f}   {bound:10d}   {(872, 912)[t == 1056]:8d}')
    if '--no-controls' not in sys.argv:
        controls(cert, lam)
    print(f'all certificates verified in exact arithmetic, time {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
