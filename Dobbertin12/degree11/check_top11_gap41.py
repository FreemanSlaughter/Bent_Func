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
weight 10 directly.  With --valid VALID --fib FIB (as verify_top11_gap41.sh runs it), VALID being the output of
level8_lift.py and FIB that of top11_gap_fib.cpp with cap 20, it reads S1 and S2 from these files, asserts that
they give the constants below, and asserts that LINE1 is the first line of VALID.  Without them it says that the
constants were not tied.

Run python3 check_top11_gap41.py [--valid VALID --fib FIB] from the degree11 directory.  Standard library only
(plus the archive files).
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
import check_top11_gap as g50  # noqa: E402  (objective and the pins of the local states)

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
        assert a >= scale * g50.objective(st), ('pointwise check failed', st)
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


def cell_guard(key):
    t, i, j = map(int, key.split(','))
    assert (i, j) == (4, 1) and t in (992, 1056), 'the split is proved only for the cell (4,1) with e=0'
    return t, i, j


def check_cell(key, cert, lam, states=None):
    t, i, j = cell_guard(key)
    bounds = new.floors()[i, j]
    states = list(old.states(0)) if states is None else states
    assert len(states) == 343, ('the local states of e=0 are 343', len(states))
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


def check_entry(key, entry, lam):
    """check_cell and the equality of the proved bound with the entry's target and with TARGET."""
    best, bound, n = check_cell(key, entry, lam)
    t = int(key.split(',')[0])
    assert bound == entry['target'] == TARGET[t], ('bound, stated target, and TARGET differ', bound, entry['target'])
    return best, bound, n


def check_file(cert):
    """The certificate file must hold exactly the two cells of the note, with the stated bounds."""
    assert set(cert) == {f'{t},4,1' for t in TARGET}, ('certificate entries', sorted(cert))
    for t, b in TARGET.items():
        assert cert[f'{t},4,1']['target'] == b, ('claimed bound', t, cert[f'{t},4,1']['target'])


def tie_sections(valid_path, fib_path):
    """S1 from the lift output and S2 from the fibre scan with cap 20, compared with the constants of this file."""
    lines = [tuple(map(int, l.split())) for l in Path(valid_path).read_text().splitlines() if l.strip()]
    assert lines[0] == LINE1, ('LINE1 differs from the first line of the lift output', lines[0])
    least = {}
    for h, e, *_ in lines:
        least.setdefault((136, 120)[e], []).append(h)
    assert least == {136: [10], 120: [12, 14, 14]}, least
    assert SECTION == {136: min(least[136]), 120: min(least[120])}
    assert NEXT136 == 16                       # no other line on 136 points: the next weight is even and >= 16
    fib = {}
    for l in Path(fib_path).read_text().splitlines():
        head, _, tail = l.partition(':')
        p = head.split()
        if p[:1] == ['line'] and 'weight <=20' in head:
            fib[int(p[1]), int(p[7])] = [tuple(map(int, x.split('@'))) for x in tail.split()]
    assert fib[1, 0] == [(10, 1)], fib[1, 0]          # on 136 points only the section itself, up to 20
    assert min(w for w, _ in fib[1, 1]) == 20        # on 120 points every section has weight >= 20
    assert COSET10 == {136: 22, 120: 20}
    return lines, fib


class SetupError(Exception):
    """A control whose own setup went wrong: it must not count as a rejection."""


def setup(cond, what):
    if not cond:
        raise SetupError(what)


def expect_failure(label, fn):
    try:
        fn()
    except AssertionError as exc:
        print(f'  control passed (rejected): {label}: {str(exc)[:90]}')
        return
    raise SystemExit(f'NEGATIVE CONTROL FAILED: {label} was accepted')


def controls(cert, lam, tied=None):
    print('negative controls (each must be rejected):')
    key = '992,4,1'
    c = cert[key]

    def split_node(bad, m0):
        return next(l for l in bad['leaves'] if 'split' in l and l['fix']['m0'] == m0)['split']

    def no_active():
        bad = json.loads(json.dumps(c))
        n = next(n for n in split_node(bad, 480) if n['kind'] and n['kind'][0] == 'act')
        setup(any(t.startswith("('act'") for t in n['cert']['mult']), 'no active row in the aligned leaf')
        n['cert']['mult'] = {t: v for t, v in n['cert']['mult'].items() if not t.startswith("('act'")}
        check_cell(key, bad, lam)
    expect_failure('aligned leaf without the active row', no_active)

    def no_cancellation():
        check_cell(key, c, 12 * 1440)
    expect_failure('active row with the value 12 L1 that ignores the alignment', no_cancellation)

    def strong_g():
        # kind and row both changed: the certificate stays valid pointwise (the G row has the same coefficients and
        # a lower right side), so only the coverage of the configurations can reject it
        bad = json.loads(json.dumps(c))
        n = next(n for n in split_node(bad, 480) if n['kind'] and n['kind'][0] == 'G')
        setup("('G', 42)" in n['cert']['mult'], 'no row G>=42 in the leaf')
        n['kind'] = ['G', 44]
        n['cert']['mult'] = {t.replace("('G', 42)", "('G', 44)"): v for t, v in n['cert']['mult'].items()}
        check_cell(key, bad, lam)
    expect_failure('leaf G>=44 (kind and row) where only 42 follows from S1 and S2', strong_g)

    def act_alone():
        bad = json.loads(json.dumps(c))
        node = split_node(bad, 480)
        node[:] = [n for n in node if not (n['kind'] and n['kind'][0] == 'G')]
        check_cell(key, bad, lam)
    expect_failure('node wt M=480 with the aligned leaf alone, which must not cover the other configurations',
                   act_alone)

    def no_items():
        bad = json.loads(json.dumps(cert['1056,4,1']))
        next(l for l in bad['leaves'] if 'split' in l and l['fix']['m0'] == 544)['split'] = []
        check_cell('1056,4,1', bad, lam)
    expect_failure('split of the node (1056, wt M=544) with no leaf, leaving the configuration without the '
                   'section of weight 10 uncovered', no_items)

    def split_k512():
        bad = json.loads(json.dumps(cert['1056,4,1']))
        leaf = next(l for l in bad['leaves'] if l['fix'] == {'m0': 512, 'k0': 512})
        leaf['split'] = [{'kind': None, 'cert': leaf.pop('plain')}]
        check_cell('1056,4,1', bad, lam)
    expect_failure('fibre split at a node with wt(q+M)=512', split_k512)

    def fib_h3():
        st = next(s for s in old.states(0) if s[0] == 0 and s[1] == 0 and s[6] == 0)
        coef(('fib', 3, 0, 0, 0, 0, 0, 30), st, (496, 4, 1, new.floors()[4, 1], {}), {(0, 0): 30}, {'fib': None})
    expect_failure('fibre row for the word f+u (h=3), whose quartic part vanishes on the fibres', fib_h3)

    def lowered_multiplier():
        bad = json.loads(json.dumps(cert['1056,4,1']))
        leaf = bad['leaves'][0]['plain']
        setup(leaf['mult'].get("('q', 0, 1)") == 880, 'multiplier of the row q')
        leaf['mult']["('q', 0, 1)"] = 879
        check_cell('1056,4,1', bad, lam)
    expect_failure('one multiplier lowered by one (fails at one state by exactly one)', lowered_multiplier)

    def few_states():
        check_cell(key, c, lam, states=[s for s in old.states(0) if s[0] == 0])
    expect_failure('state list cut to the X side', few_states)

    def guard():
        cell_guard('992,5,0')
    expect_failure('cell guard on the key 992,5,0', guard)

    def raised_target():
        bad = json.loads(json.dumps(c))
        bad['target'] += 4
        check_entry(key, bad, lam)
    expect_failure('claimed bound raised by four', raised_target)

    def one_entry():
        check_file({key: c})
    expect_failure('certificate file with the entry t=992 only', one_entry)

    if tied is None:
        print('  (the control of LINE1 needs --valid and --fib and was skipped)')
    else:
        def other_line1():
            import tempfile
            text = Path(tied[0]).read_text().splitlines()
            text[0] = text[0] + ' 255'
            with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False) as fh:
                fh.write('\n'.join(text) + '\n')
            try:
                tie_sections(fh.name, tied[1])
            finally:
                Path(fh.name).unlink()
        expect_failure('lift output whose first line differs from LINE1', other_line1)

    def wrong_floor():
        bad = json.loads(json.dumps(c))
        setup(any(t.endswith(", 0, 0, 30)") for n in split_node(bad, 480) for t in n['cert']['mult']),
              'no fibre row on the cell (0,0)')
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
    expect_failure('certificate used in the cell (5,0) (rejected by the cell guard, and without it by the weights '
                   'of r10lp_check.row)', other_cell)


def main():
    t0 = time.time()
    args = sys.argv[1:]
    tied = None
    if '--valid' in args and '--fib' in args:
        tied = (args[args.index('--valid') + 1], args[args.index('--fib') + 1])
        tie_sections(*tied)
        print('S1 and S2 read from the lift output and the fibre scan: LINE1, SECTION, NEXT136 and COSET10 agree')
    else:
        print('S1 and S2 constants NOT tied to the program outputs (run with --valid and --fib, as '
              'verify_top11_gap41.sh does)')
    states = list(old.states(0))
    print(f'local states: {g50.pin_states(states)}, bits and objective pinned')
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
    check_file(cert)
    print('cell (4,1), fibre split of top11_gap.md')
    print('   t   leaves   largest leaf bound   bound on w   r10lp.md')
    for key in sorted(cert, key=lambda s: int(s.split(',')[0])):
        best, bound, n = check_entry(key, cert[key], lam)
        t = int(key.split(',')[0])
        print(f'{t:5d}   {n:6d}   {float(best):18.4f}   {bound:10d}   {(872, 912)[t == 1056]:8d}')
    if '--no-controls' not in sys.argv:
        controls(cert, lam, tied)
    print(f'all certificates verified in exact arithmetic, time {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
