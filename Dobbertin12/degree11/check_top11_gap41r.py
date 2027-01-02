"""Exact verifier for top11_gap41r.json: the refined fibre split of the cell (4,1) (top11_gap.md, section "The cell
(4,1), refined").  Cell (i,j)=(4,1) at t=992 and t=1056, where e=0.  Rows, fibres and floors are those of
check_top11_gap41.py (imported).  Each split node has items {G: g, act: lam}: the rows 'fib', 'G' with value g and,
if lam is not None, 'act' with value lam.

Section facts.  S1: the level8 support and lift steps of fixedrad_end.md give exactly four sections of weight at
most 14 on a level of an eight-bit nonsingular quadric, up to symmetry: 10 on a level of 136 points (line 1) and
12, 14, 14 on a level of 120 points (lines 2, 3, 4).  S3: the lists of top11_gap_secscan.cpp (method 1) and
top11_gap_secbrute.cpp (method 2) give every section of weight at most 28 in the coset of each line, on both levels.
The checker asserts that the two lists agree, recomputes every weight, and computes every transform it uses.

Configurations.  The three good fibres of a node carry sections in one coset.  Either the coset is that of a line
(up to symmetry), and then each section is a listed one or has weight at least 30, or it contains no section of
weight at most 14, and then every section has weight at least 16.  If two good fibres carry the same section, their
active transforms agree up to sign, with one shift common to all fibres, and the active row (1) of top11_gap.md,
restricted to the good fibres, holds with
   L1 = 6 L1(T)                                            (three equal sections, transform T), or
   L1 = sum_b 2 max(2|T_B(b)|,|T_A(b)|) + 2|T_A(b)|       (two equal sections B, a third A).
The checker enumerates every configuration with f-weight G below the least g of the items without 'act', and checks
that an item with 'act' covers it: g <= G and the configuration's L1 is at most lam.

Run from the degree11 directory:
  python3 check_top11_gap41r.py --valid VALID --scan SCAN [--brute BRUTE]
where VALID is the output of level8_lift.py and SCAN, BRUTE the outputs of the two section programs with cap 28.
verify_top11_gap41r.sh makes these files.  Standard library only (plus the archive files).
"""
import json
import sys
import time
from ast import literal_eval
from fractions import Fraction
from itertools import product
from pathlib import Path

sys.dont_write_bytecode = True
import check_r10pairs as old     # noqa: E402
import r10lp_check as new        # noqa: E402
import check_top11_gap41 as f41  # noqa: E402  (rows, fibre patterns, floors of the cell (4,1))
import check_top11_gap as g50    # noqa: E402  (objective and the pins of the local states)

HERE = Path(__file__).parent
TARGET = {992: 832, 1056: 872}
PRIOR = {992: 844, 1056: 888}       # Theorem 2 of top11_gap.md (top11_gap41.json)
CAP = 28                            # the section lists are complete up to this weight
LINES = ((10, 0, 10, 14, 48, 50, 52, 56, 194, 196, 200, 208, 224),        # the output of level8_lift.py
         (12, 1, 0),
         (14, 1, 3, 3, 7, 11),
         (14, 1, 15, 3, 11, 12, 20, 36, 68, 84, 96, 112, 132, 144, 164, 176, 208, 224))
OTHER = 16                          # S1: a coset with no section of weight <= 14 has all sections >= 16
PAIRS = [(a, b) for a in range(8) for b in range(a + 1, 8)]


# ---------------------------------------------------------------------------------------------------------
# Eight-bit words

def Q(y):
    return bin(y & (y >> 1) & 85).count('1') % 2


def line_word(line):
    h, e, n, *mons = line
    assert n == len(mons) and all(bin(v).count('1') <= 3 for v in mons)
    V = [(bin(i & (i >> 1) & 85).count('1') >> 1) & 1 for i in range(256)]
    for v in mons:
        for i in range(256):
            V[i] ^= int(i & v == v)
    return V


def bits(fn):
    """The truth table of fn on F_2^8 as an integer, bit y for the point y."""
    return sum(1 << y for y in range(256) if fn(y))


MONO = [bits(lambda y, a=a, b=b: (y >> a) & (y >> b) & 1) for a, b in PAIRS]     # the monomials y_a y_b
LIN = [bits(lambda y, i=i: (y >> i) & 1) for i in range(8)]                     # the coordinates y_i
LEVEL = [bits(lambda y: Q(y) == 0), bits(lambda y: Q(y) == 1)]                  # 136 and 120 points


class Section:
    """V_line + quad + beta.y on the level Q=t, with the better constant; its transform on the level Q=1-t."""

    def __init__(self, Vbits, t, quad, beta):
        self.t, self.quad, self.beta = t, quad, beta
        v = Vbits
        for k in range(28):
            if quad >> k & 1:
                v ^= MONO[k]
        for i in range(8):
            if beta >> i & 1:
                v ^= LIN[i]
        self.vals = v
        ones = bin(v & LEVEL[t]).count('1')
        self.size = bin(LEVEL[t]).count('1')
        self.weight = min(ones, self.size - ones)
        self._T = None

    @property
    def T(self):
        if self._T is None:
            act = LEVEL[1 - self.t]
            self._T = f41.fwt([(1 - 2 * (self.vals >> y & 1)) if act >> y & 1 else 0 for y in range(256)])
            assert sum(x * x for x in self._T) == 256 * bin(act).count('1')
        return self._T

    @property
    def L1(self):
        return sum(abs(x) for x in self.T)


def read_sections(path):
    secs, totals = set(), {}
    for line in Path(path).read_text().splitlines():
        p = line.split()
        if p and p[0] == 'sec':
            j, t, w, q, b = int(p[1]), int(p[2]), int(p[3]), int(p[4], 16), int(p[5])
            assert 0 <= b < 256 and 0 <= q < 1 << 28 and not q & 1 and w <= CAP, ('bad section line', line)
            assert (j, t, w, q, b) not in secs, ('repeated section', line)
            secs.add((j, t, w, q, b))
        elif p and p[0] == 'total':
            totals[int(p[1]), int(p[2])] = int(p[3])
    assert sorted(totals) == [(j, t) for j in range(1, 5) for t in (0, 1)], ('totals', sorted(totals))
    for (j, t), n in totals.items():
        assert n == sum(1 for s in secs if s[:2] == (j, t)), ('total differs', j, t)
    assert len({(s[0], s[1], s[3], s[4]) for s in secs}) == len(secs), 'a section listed with two weights'
    return secs


def read_valid(path):
    lines = tuple(tuple(map(int, l.split())) for l in Path(path).read_text().splitlines() if l.strip())
    assert lines == LINES, ('the lift output differs from the four lines of fixedrad_end.md', lines)
    return lines


class Facts:
    """The section lists of the four lines, every weight recomputed."""

    def __init__(self, secs):
        self.V = [bits(lambda y, V=line_word(l): V[y]) for l in LINES]
        for j, l in enumerate(LINES):
            s = Section(self.V[j], l[1], 0, 0)
            assert (s.weight, s.size) == (l[0], (136, 120)[l[1]]), ('least section of the line', j + 1)
        self.by = {}
        for j, t, w, q, b in sorted(secs):
            s = Section(self.V[j - 1], t, q, b)
            assert s.weight == w, ('listed weight differs', j, t, w, hex(q), b, s.weight)
            s.id = (j, t, q, b)
            self.by.setdefault((j, t), []).append(s)
        for j in range(1, 5):
            for t in (0, 1):
                self.by[j, t].sort(key=lambda s: (s.weight, s.quad, s.beta))
        # S1 restated on the lists: the least section of each line is unique on its level, and below 16 the lists
        # hold only the four least sections
        for j, l in enumerate(LINES, 1):
            low = [s.weight for t in (0, 1) for s in self.by[j, t] if s.weight < OTHER]
            assert low == [l[0]], ('sections below 16 in the coset of line', j, low)

    def table(self, wmax=26):
        out = []
        for j in range(1, 5):
            for t in (0, 1):
                ws = {}
                for s in self.by[j, t]:
                    if s.weight <= wmax:
                        ws.setdefault(s.weight, set()).add(s.L1)
                count = {w: sum(1 for s in self.by[j, t] if s.weight == w) for w in range(CAP + 1)}
                out.append((j, (136, 120)[t], {w: (count[w], sorted(l)) for w, l in sorted(ws.items())},
                            {w: c for w, c in count.items() if c and w > wmax}))
        return out


def pair_l1(B, A):
    return sum(2 * max(2 * abs(b), abs(a)) + 2 * abs(a) for b, a in zip(B.T, A.T))


def configurations(facts, good, gmax):
    """Every configuration of the three good fibres with f-weight G < gmax on the cell (0,0).
    Yields (G, L1 or None, description).  L1 is None when no two fibres carry the same section."""
    levels = [k for k in good]              # inactive level Q=kappa: 136 points for kappa 0, 120 for kappa 1
    out = []
    # the coset contains no section of weight <= 14: every section has weight >= 16
    if 3 * OTHER < gmax:
        out.append((3 * OTHER, None, 'other coset'))
    wt = lambda s: s.weight if s else CAP + 2
    for j in range(1, 5):
        lists = [facts.by[j, t] + [None] for t in levels]      # None: a section of weight >= CAP+2, sorted last
        low = [min(wt(s) for s in l) for l in lists]
        combos = []
        for s1 in lists[0]:
            if wt(s1) + low[1] + low[2] >= gmax:
                break
            for s2 in lists[1]:
                if wt(s1) + wt(s2) + low[2] >= gmax:
                    break
                for s3 in lists[2]:
                    if wt(s1) + wt(s2) + wt(s3) >= gmax:
                        break
                    combos.append((s1, s2, s3))
        for combo in combos:
            G = sum(wt(s) for s in combo)
            assert G < gmax
            ids = [s.id if s else None for s in combo]
            if None not in ids and ids[0] == ids[1] == ids[2]:
                out.append((G, 6 * combo[0].L1, f'line {j}, three equal sections'))
                continue
            l1 = None
            for b, c, a in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
                if ids[b] is not None and ids[b] == ids[c] and ids[a] is not None:
                    l1 = pair_l1(combo[b], combo[a])
            out.append((G, l1, f'line {j}, weights {[s.weight if s else "30+" for s in combo]}'
                                + (', two equal sections' if l1 is not None else '')))
    return out


# ---------------------------------------------------------------------------------------------------------
# Certificates

def check_leaf(states, ctx, leaf, floors, allowed):
    scale = leaf['scale']
    assert type(scale) is int and scale >= 0
    terms = [(literal_eval(t), v) for t, v in leaf['mult'].items()]
    assert all(type(v) is int and v > 0 for _, v in terms)
    limit = None
    for st in states:
        a = b = 0
        for tag, mult in terms:
            v, w = f41.coef(tag, st, ctx, floors, allowed)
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


def check_split(facts, t, m0, items, report=None):
    ks = f41.kappas(t, m0)
    assert len(ks) == 1, ('fibre pattern not unique', t, m0, ks)
    good, ke = ks[0]
    floors = f41.cell_floors(good, ke)
    plain = [it['G'] for it in items if it['act'] is None]
    assert plain, 'a split node needs an item without the active row'
    g0 = min(plain)
    confs = configurations(facts, good, g0)
    for G, l1, what in confs:
        assert G >= floors[0, 0]
        assert any(it['act'] is not None and it['G'] <= G and l1 is not None and l1 <= it['act'] for it in items), \
            ('configuration not covered', t, m0, G, l1, what)
    if report is not None:
        report.append((t, m0, good, ke, g0, len(confs), min(G for G, _, _ in confs),
                       max(l1 for _, l1, _ in confs if l1 is not None)))
    return floors


def check_cell(facts, key, cert, report=None):
    t, i, j = map(int, key.split(','))
    assert (i, j) == (4, 1) and t in (992, 1056), 'the split is proved only for the cell (4,1) with e=0'
    bounds = new.floors()[i, j]
    states = list(old.states(0))
    assert len(states) == 343
    vals = []
    for leaf in cert['leaves']:
        fix = leaf['fix']
        assert set(fix) <= set(new.KEYS)
        ctx = (t // 2, i, j, bounds, fix)
        kind = set(leaf) - {'fix'}
        assert len(kind) == 1, leaf.keys()
        if 'plain' in leaf:
            vals.append(check_leaf(states, ctx, leaf['plain'], {}, {}))
            continue
        assert fix.get('k0') == 256 and 'm0' in fix, ('fibre split only at a node with wt(q+M)=256', fix)
        if 'empty' in leaf:
            assert f41.kappas(t, fix['m0']) == [], ('node with a fibre pattern declared empty', t, fix['m0'])
            continue
        floors = check_split(facts, t, fix['m0'], leaf['split'], report)
        for it in leaf['split']:
            assert set(it) == {'G', 'act', 'cert'} and type(it['G']) is int
            allowed = {'fib': None, 'G': it['G']}
            if it['act'] is not None:
                assert type(it['act']) is int
                allowed['act'] = it['act']
            vals.append(check_leaf(states, ctx, it['cert'], floors, allowed))
    for full in product(new.allowed(i), new.allowed(j), new.allowed(i), new.allowed(j)):
        d = dict(zip(new.KEYS, full))
        assert any(all(d[k] == v for k, v in leaf['fix'].items()) for leaf in cert['leaves']), ('uncovered', d)
    live = [v for v in vals if v is not None]
    bound = 4 * (max(live) // 4)
    assert bound <= cert['target'], ('the leaves do not prove the stated bound', bound, cert['target'])
    return max(live), bound, len(vals)


def check_file(cert):
    assert set(cert) == {f'{t},4,1' for t in TARGET}, ('certificate entries', sorted(cert))
    for t, b in TARGET.items():
        assert cert[f'{t},4,1']['target'] == b, ('claimed bound', t, cert[f'{t},4,1']['target'])


# ---------------------------------------------------------------------------------------------------------
# Negative controls

def expect_failure(label, fn):
    try:
        fn()
    except AssertionError as exc:
        print(f'  control passed (rejected): {label}: {str(exc)[:100]}')
        return
    raise SystemExit(f'NEGATIVE CONTROL FAILED: {label} was accepted')


def controls(facts, cert, scan, brute):
    print('negative controls (each must be rejected):')
    key = '992,4,1'
    c = cert[key]

    def node(bad, m0):
        return next(l for l in bad['leaves'] if 'split' in l and l['fix']['m0'] == m0)['split']

    def act_item(bad, m0):
        return next(it for it in node(bad, m0) if it['act'] is not None)

    def no_active():
        bad = json.loads(json.dumps(c))
        it = act_item(bad, 480)
        it['cert']['mult'] = {t: v for t, v in it['cert']['mult'].items() if not t.startswith("('act'")}
        check_cell(facts, key, bad)
    expect_failure('item with the active row, the row removed', no_active)

    def triple_value():
        bad = json.loads(json.dumps(c))
        it = act_item(bad, 480)
        it['cert']['mult'] = {t.replace("('act', 11136)", "('act', 8640)"): v for t, v in it['cert']['mult'].items()}
        it['act'] = 8640
        check_cell(facts, key, bad)
    expect_failure('active row with the value 6*1440 of three equal sections, where two are equal', triple_value)

    def below_pair():
        bad = json.loads(json.dumps(c))
        it = act_item(bad, 480)
        it['cert']['mult'] = {t.replace("('act', 11136)", "('act', 11000)"): v for t, v in it['cert']['mult'].items()}
        it['act'] = 11000
        check_cell(facts, key, bad)
    expect_failure('active row 11000, below the pair value 11136', below_pair)

    def high_rest():
        bad = json.loads(json.dumps(c))
        it = next(it for it in node(bad, 480) if it['act'] is None)
        it['cert']['mult'] = {t.replace("('G', 48)", "('G', 50)"): v for t, v in it['cert']['mult'].items()}
        it['G'] = 50
        check_cell(facts, key, bad)
    expect_failure('item G>=50 without the active row, above the other cosets at 48', high_rest)

    def false_empty():
        bad = json.loads(json.dumps(c))
        leaf = next(l for l in bad['leaves'] if 'split' in l and l['fix']['m0'] == 480)
        del leaf['split']
        leaf['empty'] = 'kappa'
        check_cell(facts, key, bad)
    expect_failure('node wt M=480 declared empty', false_empty)

    def wrong_floor():
        bad = json.loads(json.dumps(c))
        for it in node(bad, 480):
            it['cert']['mult'] = {t.replace(", 0, 0, 30)", ", 0, 0, 36)"): v for t, v in it['cert']['mult'].items()}
        check_cell(facts, key, bad)
    expect_failure('fibre floor 12 on levels of 136 points', wrong_floor)

    def moved_node():
        bad = json.loads(json.dumps(c))
        next(l for l in bad['leaves'] if 'split' in l and l['fix']['m0'] == 512)['fix']['m0'] = 480
        check_cell(facts, key, bad)
    expect_failure('split of the node wt M=512 used for wt M=480', moved_node)

    def claim_lower():
        bad = json.loads(json.dumps(c))
        bad['target'] -= 4
        check_cell(facts, key, bad)
    expect_failure('claimed bound lowered by four', claim_lower)

    def missing_leaf():
        bad = json.loads(json.dumps(c))
        bad['leaves'] = [l for l in bad['leaves'] if l['fix'].get('k0') != 512]
        check_cell(facts, key, bad)
    expect_failure('weight leaves with wt(q+M)=512 removed', missing_leaf)

    def other_cell():
        check_cell(facts, '992,5,0', c)
    expect_failure('certificate used in the cell (5,0) (tests the guard on the cell)', other_cell)

    def one_entry():
        check_file({key: c})
    expect_failure('certificate file with the entry t=992 only', one_entry)

    def wrong_weight():
        s = sorted(scan)[0]
        Facts((scan - {s}) | {(s[0], s[1], s[2] - 2, s[3], s[4])})
    expect_failure('a listed section weight lowered by two', wrong_weight)

    if brute is None:
        print('  (the control of the two section lists needs --brute and was skipped)')
        return

    def dropped():
        s = next(x for x in sorted(scan) if x[:3] == (1, 0, 24))
        assert scan - {s} == brute, 'the two section lists differ'
    expect_failure('one section of weight 24 dropped from the list of method 1', dropped)


def main():
    t0 = time.time()
    args = sys.argv[1:]
    opt = {k: args[args.index(k) + 1] for k in ('--valid', '--scan', '--brute') if k in args}
    assert '--valid' in opt and '--scan' in opt, 'usage: check_top11_gap41r.py --valid V --scan S [--brute B]'
    read_valid(opt['--valid'])
    print('S1: the level8 lift gives the four lines of fixedrad_end.md (10 on 136 points, 12, 14, 14 on 120 points)')
    scan = read_sections(opt['--scan'])
    brute = read_sections(opt['--brute']) if '--brute' in opt else None
    if brute is None:
        print('S3: section lists of method 1 only (run with --brute for the second method)')
    else:
        assert scan == brute, ('the two section lists differ', len(scan ^ brute))
        print(f'S3: the section lists of methods 1 and 2 agree, {len(scan)} sections of weight <= {CAP}')
    facts = Facts(scan)
    states = list(old.states(0))
    print(f'local states: {g50.pin_states(states)}, bits and objective pinned')
    print('sections by line and level, weight: count and absolute sums of the opposite transform (up to 26), '
          'then the counts at 28')
    for j, size, ws, more in facts.table():
        print(f'  line {j}, level of {size} points: ' + '; '.join(f'{w}: {c} {l}' for w, (c, l) in ws.items())
              + ''.join(f'; {w}: {c}' for w, c in more.items()))
    cert = json.loads((HERE / 'top11_gap41r.json').read_text())
    check_file(cert)
    report = []
    print('cell (4,1), refined fibre split of top11_gap.md')
    print('   t   leaves   largest leaf bound   bound on w   Theorem 2   r10lp.md')
    for key in sorted(cert, key=lambda s: int(s.split(',')[0])):
        best, bound, n = check_cell(facts, key, cert[key], report)
        t = int(key.split(',')[0])
        assert bound == cert[key]['target'] == TARGET[t]
        print(f'{t:5d}   {n:6d}   {float(best):18.4f}   {bound:10d}   {PRIOR[t]:9d}   {(872, 912)[t == 1056]:8d}')
    for t in TARGET:
        for m0 in (480, 512, 544):
            if not f41.kappas(t, m0):
                print(f'  t={t} wt M={m0}: no fibre pattern, the node is empty')
    for t, m0, good, ke, g0, n, gmin, lmax in report:
        print(f'  t={t} wt M={m0}: kappa {good}, E {ke}; {n} configurations with G<{g0}, all with two or three '
              f'equal sections, least G {gmin}, largest L1 {lmax}')
    if '--no-controls' not in args:
        controls(facts, cert, scan, brute)
    print(f'all certificates verified in exact arithmetic, time {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
