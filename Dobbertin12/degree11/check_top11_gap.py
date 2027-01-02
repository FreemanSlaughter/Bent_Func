"""Exact verifier for top11_gap.json (see top11_gap.md).

Cell (i,j)=(5,0) at t=992 and t=1056, where e=0.  The local states, the rows and the weight floors are those of
r10lp.md, imported from check_r10pairs.py and r10lp_check.py.  New row families, with f=F0=A on the X side:

  'Arec' (h):   sum over X states with q=0 of f is at most h.          Record leaf: (A,q) is a level-gap record.
  'act'  (L1):  sum over X states with q=1 of (-1)^f (x-y)/2 is at most L1/2.   Record leaf only.
  'Anon' (h'):  sum over X states with q=0 of f is at least h'=h+4.    Non-record leaf.
  'II', 'hi', 'lo':  the rows of the cubic split of top11_rows.md (case II floors 128, case I Dickson boxes).

The record constants (h, L1) are (86, 13376) at t=992 and (82, 13880) at t=1056.  h is the level bound of
fixedrad_end.md (table LEVEL_LIMIT), and L1 is the largest absolute sum of the active transform over its records.
With --l1 PATH (as verify_top11_gap.sh runs it), PATH is the output of top11_gap_l1.cpp on the rerun enumeration,
and the script recomputes (h, L1) for each t from it, from the records with n'=t/2, and asserts that they are the
constants of the certificates.  Without --l1 the certificates are still checked, but the constants are not tied.
This script also recomputes h=66 and L1=11296 for the weight-232 model directly, tests the Fourier identity behind
'act' on random data, pins the 343 local states, the objective, and the level of every new row family against
independent formulas, and counts the Dickson points covered by each case I tree.

Run python3 check_top11_gap.py [--l1 PATH] from the degree11 directory.  Standard library only (plus the archive
files).
"""
import json
import random
import re
import sys
import time
from ast import literal_eval
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, prod
from pathlib import Path

sys.dont_write_bytecode = True
import check_r10pairs as old   # noqa: E402
import r10lp_check as new      # noqa: E402

HERE = Path(__file__).parent
D13 = (0, 256, 384, 448, 480, 496, 512, 528, 544, 576, 640, 768, 1024)   # weights of quadratic words, ten bits
WORDS = ('X', 'Xq', 'Xm', 'Xqm', 'Z', 'Zq', 'Zm', 'Zqm')
OLD_KINDS = {'o', 'P', 'n', 'q', 'm', 'k', 'w', 'F', 'O'}
CUBIC_FLOOR = 128                          # minimum distance of RM(3,10)
GAP = {992: (86, 13376), 1056: (82, 13880)}  # level-gap record limit and largest active L1 (top11_gap_l1.cpp)
TARGET = {992: 848, 1056: 896}
# The level bound of fixedrad_end.md ("Level bound"): n'=496 and h<=86, or n'=528 and h<=82.  Keyed by the number
# 1024-n' of points of the level T'=0.  The enumeration there is complete exactly up to these limits.
LEVEL_LIMIT = {528: 86, 496: 82}
STATE_COUNTS = {(0, 0): 81, (0, 1): 100, (1, 0): 81, (1, 1): 81}   # local states of old.states(0), 343 in all
OBJECTIVE_SUM = 144                                                 # sum of the objective over the 343 states


def objective(state):
    """w counts the ones of F and J on the Z side, as in r10lp_check.check_leaf."""
    phase, q, x, y, f, g, m, u = state
    return phase * (f + g)


def zeta(state):
    phase, q, x, y, f, g, m, u = state
    return f ^ u ^ (q & m)


def rho(name, state):
    phase, q, x, y, f, g, m, u = state
    return {'': 0, 'q': q, 'm': m, 'qm': q ^ m}[name]


def word(name, state):
    side = 0 if name[0] == 'X' else 1
    return int(state[0] == side) * (zeta(state) ^ rho(name[1:], state))


def coef(tag, state, ctx, box, allowed, gap, sign=1):
    """Coefficient and right side of one row at one state.  sign=-1 is used by a negative control only."""
    k = tag[0]
    if k in OLD_KINDS:
        return new.row(tag, state, ctx)
    assert k in allowed, ('row not allowed in this leaf', tag)
    phase, q, x, y, f, g, m, u = state
    hrec, l1 = gap
    if k == 'Arec':
        assert tag[1] == hrec, ('record limit differs from the level-gap limit', tag)
        return int(phase == 0 and q == 0) * f, hrec
    if k == 'Anon':
        assert tag[1] == hrec + 4, ('non-record limit is not the next admissible level weight', tag)
        return -int(phase == 0 and q == 0) * f, -(hrec + 4)
    if k == 'act':
        assert tag[1] == l1, ('active absolute sum differs from the record value', tag)
        assert (x - y) % 2 == 0
        return sign * int(phase == 0 and q == 1) * (1 - 2 * f) * (x - y) // 2, l1 // 2
    if k == 'II':
        _, side, r, c = tag
        assert side in (0, 1) and r in ('', 'q', 'm', 'qm') and c in (0, 1)
        return -int(state[0] == side) * (zeta(state) ^ rho(r, state) ^ c), -CUBIC_FLOOR
    if k == 'hi':
        return word(tag[1], state), box[tag[1]][1]
    if k == 'lo':
        return -word(tag[1], state), -box[tag[1]][0]
    raise AssertionError(('unknown row', tag))


def check_leaf(states, ctx, leaf, box, allowed, gap, sign=1):
    """Returns None for a proved contradiction, else the exact bound on w."""
    scale = leaf['scale']
    assert type(scale) is int and scale >= 0
    terms = [(literal_eval(t), v) for t, v in leaf['mult'].items()]
    assert all(type(v) is int and v > 0 for _, v in terms)
    limit = None
    for st in states:
        a = b = 0
        for tag, mult in terms:
            v, w = coef(tag, st, ctx, box, allowed, gap, sign)
            a += mult * v
            b += mult * w
        assert a >= scale * objective(st), ('pointwise check failed', st)
        if limit is None:
            limit = b
        assert limit == b, 'right side depends on the state'
    if scale == 0:
        assert limit < 0, 'Farkas certificate does not give a contradiction'
        return None
    return Fraction(limit, scale)


def check_tree(states, ctx, node, box, out, gap):
    if 'split' in node:
        k, a, b = node['split']
        assert k in WORDS and a in D13 and b in D13 and a < b, ('bad split', node['split'])
        assert not any(a < d < b for d in D13), ('split skips a Dickson weight', node['split'])
        lo, hi = box[k]
        assert lo <= a and b <= hi, ('split outside the box', node['split'], box[k])
        check_tree(states, ctx, node['low'], {**box, k: (lo, a)}, out, gap)
        check_tree(states, ctx, node['high'], {**box, k: (b, hi)}, out, gap)
        return
    out.append(check_leaf(states, ctx, node, box, {'hi', 'lo', 'Anon'}, gap))


def tree_cover(node, box):
    """Second, independent coverage check of a case I tree: the number of points of D13^8 in its leaf boxes.
    The leaves of a correct tree partition the root box, so the count is 13^8 exactly.  A skipped Dickson weight
    lowers it and an overlap raises it, whatever the local assertions of check_tree do."""
    if 'split' not in node:
        return prod(sum(1 for d in D13 if box[k][0] <= d <= box[k][1]) for k in WORDS)
    k, a, b = node['split']
    lo, hi = box[k]
    return tree_cover(node['low'], {**box, k: (lo, a)}) + tree_cover(node['high'], {**box, k: (b, hi)})


def check_cell(key, cert, sign=1, override=None):
    t, i, j = map(int, key.split(','))
    assert (i, j) == (5, 0) and t in (992, 1056), 'the split is proved only for the cell (5,0) with e=0'
    gap = tuple(cert['gap'])
    assert gap == (override or GAP[t]), ('level-gap constants differ', gap, GAP[t])
    bounds = new.floors()[i, j]
    states = list(old.states(0))
    assert len(states) == sum(STATE_COUNTS.values()) == 343, len(states)
    vals, kinds = [], {'plain': [], 'rec': [], 'II': [], 'I': []}
    for leaf in cert['leaves']:
        fix = leaf['fix']
        assert set(fix) <= set(new.KEYS)
        ctx = (t // 2, i, j, bounds, fix)
        if 'plain' in leaf:
            assert set(leaf) == {'fix', 'plain'}
            v = check_leaf(states, ctx, leaf['plain'], {}, set(), gap)
            vals.append(v)
            kinds['plain'].append(v)
            continue
        assert set(leaf) == {'fix', 'rec', 'non'} and set(leaf['non']) == {'I', 'II'}
        v = check_leaf(states, ctx, leaf['rec'], {}, {'Arec', 'act'}, gap, sign)
        vals.append(v)
        kinds['rec'].append(v)
        v = check_leaf(states, ctx, leaf['non']['II'], {}, {'II', 'Anon'}, gap)
        vals.append(v)
        kinds['II'].append(v)
        tree = []
        check_tree(states, ctx, leaf['non']['I'], {k: (0, 1024) for k in WORDS}, tree, gap)
        cover = tree_cover(leaf['non']['I'], {k: (0, 1024) for k in WORDS})
        assert cover == len(D13) ** len(WORDS), ('case I tree does not cover D13^8 exactly once', cover)
        vals.extend(tree)
        kinds['I'].extend(tree)
    for full in product(new.allowed(i), new.allowed(j), new.allowed(i), new.allowed(j)):
        d = dict(zip(new.KEYS, full))
        assert any(all(d[k] == v for k, v in leaf['fix'].items()) for leaf in cert['leaves']), ('uncovered', d)
    live = [v for v in vals if v is not None]
    bound = 4 * (max(live) // 4)
    assert bound <= cert['target'], ('the leaves do not prove the stated bound', bound, cert['target'])
    top = {k: max([float(v) for v in s if v is not None], default=None) for k, s in kinds.items()}
    return max(live), bound, len(vals), top


def check_file(cert):
    """The certificate file must hold exactly the two cells of the note, with the stated bounds."""
    assert set(cert) == {f'{t},5,0' for t in TARGET}, ('certificate entries', sorted(cert))
    for t, b in TARGET.items():
        assert cert[f'{t},5,0']['target'] == b, ('claimed bound', t, cert[f'{t},5,0']['target'])


# ---------------------------------------------------------------------------------------------------------
# The record constants, tied to the enumeration

L1_LINE = re.compile(r"^n' (\d+) h (\d+) records (\d+) L1 min (\d+) max (\d+)$")


def read_l1(path):
    """Parse the summary lines of top11_gap_l1.cpp: {(n', h): (records, least L1, largest L1)}."""
    recs = {}
    for line in Path(path).read_text().splitlines():
        mt = L1_LINE.match(line)
        if mt:
            n, h, c, lo, hi = map(int, mt.groups())
            assert (n, h) not in recs and c > 0 and 0 < lo <= hi, ('bad record line', line)
            recs[n, h] = (c, lo, hi)
    assert recs, ('no record lines in', path)
    return recs


def tie_constants(recs, gap=None):
    """For each t, the level limit from LEVEL_LIMIT (fixedrad_end.md) and the largest L1 over the enumerated
    records with n'=t/2 and h at most that limit.  Asserts that they are the constants gap[t] of the certificates.
    Records above the limit are reported and not used: the enumeration is complete only up to the limit."""
    gap = GAP if gap is None else gap
    out = {}
    for t in sorted(TARGET):
        n = t // 2
        limit = LEVEL_LIMIT[1024 - n]
        hs = sorted(h for nn, h in recs if nn == n)
        assert hs and all(h % 4 == 2 for h in hs), ('record weights', t, hs)
        inside = [h for h in hs if h <= limit]
        assert inside, ('no records within the level limit', t)
        l1 = max(recs[n, h][2] for h in inside)
        assert (limit, l1) == tuple(gap[t]), ('record constants differ from the enumeration', t, (limit, l1), gap[t])
        out[t] = (n, limit, l1, [(h, recs[n, h][0]) for h in inside], [h for h in hs if h > limit])
    return out


# ---------------------------------------------------------------------------------------------------------
# Pins of the local model: independent formulas from the raw integers of each state

def raw_bits(state):
    """f, g, m, u recomputed from (phase, q, x, y) for e=0, following the definitions of check_r10pairs.states."""
    phase, q, x, y = state[:4]
    if phase:
        r = 1 - 2 * q
        f, g = ((r * x - 1) // 4) % 2, ((r * y - 1) // 4) % 2
    else:
        f, g = ((x - 2 * q) // 4) % 2, ((y - 2 * q) // 4) % 2
    m = f ^ g
    assert (x - y - 4 * m) % 8 == 0
    return f, g, m, ((x - y - 4 * m) // 8) % 2


def pin_states(states, objective_fn=None):
    """The 343 local states of e=0 and the objective.  objective_fn replaces the objective in a negative control."""
    objective_fn = objective if objective_fn is None else objective_fn
    assert len(states) == len(set(states)) == 343, len(states)
    assert Counter((st[0], st[1]) for st in states) == STATE_COUNTS
    for phase, q in STATE_COUNTS:
        xs = {st[2] for st in states if st[:2] == (phase, q)}
        ys = {st[3] for st in states if st[:2] == (phase, q)}
        if phase == 0:
            assert xs == ys == set(range(-16 - 2 * q, 19, 4)), ('X side range', q)   # |x|=18 occurs at q=1
        else:
            assert xs == ys == {(1 - 2 * q) * a for a in range(-15, 18, 4)}, ('Z side range', q)
    for st in states:
        assert st[4:] == raw_bits(st), ('state bits', st)
        assert objective_fn(st) == st[0] * (raw_bits(st)[0] + raw_bits(st)[1]), ('objective', st)
    assert sum(objective_fn(st) for st in states) == OBJECTIVE_SUM
    return len(states)


def pin_rows(states, coef_fn=None):
    """Each new row family against a formula in the raw integers, on every state.  'Arec' and 'Anon' live on the
    X side at q=0, where f=1 exactly when x=4 mod 8.  'act' lives on the X side at q=1, where (-1)^f=-1 exactly when
    x=6 mod 8.  'II', 'hi' and 'lo' are the zeta words of top11_rows.md on their side.  coef_fn replaces coef in a
    negative control."""
    coef_fn = coef if coef_fn is None else coef_fn
    box = {k: (D13[1], D13[-2]) for k in WORDS}
    allowed = {'Arec', 'Anon', 'act', 'II', 'hi', 'lo'}
    count = 0
    for t, (hrec, l1) in GAP.items():
        for st in states:
            phase, q, x, y = st[:4]
            f, g, m, u = raw_bits(st)
            level0 = int(phase == 0 and q == 0 and x % 8 == 4)
            assert coef_fn(('Arec', hrec), st, None, box, allowed, (hrec, l1)) == (level0, hrec), ('Arec', st)
            assert coef_fn(('Anon', hrec + 4), st, None, box, allowed, (hrec, l1)) == (-level0, -hrec - 4), \
                ('Anon', st)
            act = (-1 if x % 8 == 6 else 1) * (x - y) // 2 if phase == 0 and q == 1 else 0
            assert coef_fn(('act', l1), st, None, box, allowed, (hrec, l1)) == (act, l1 // 2), ('act', st)
            z = f ^ u ^ (q & m)
            for side, r, c in product((0, 1), ('', 'q', 'm', 'qm'), (0, 1)):
                extra = {'': 0, 'q': q, 'm': m, 'qm': q ^ m}[r]
                val = int(phase == side) * (z ^ extra)
                assert coef_fn(('II', side, r, c), st, None, box, allowed, (hrec, l1)) == \
                    (-int(phase == side) * (z ^ extra ^ c), -CUBIC_FLOOR), ('II', st)
                k = ('X', 'Z')[side] + r
                assert coef_fn(('hi', k), st, None, box, allowed, (hrec, l1)) == (val, D13[-2]), ('hi', st)
                assert coef_fn(('lo', k), st, None, box, allowed, (hrec, l1)) == (-val, -D13[1]), ('lo', st)
                count += 1
    return count


# ---------------------------------------------------------------------------------------------------------
# Independent recomputations

def fwt(a):
    a = list(a)
    h = 1
    while h < len(a):
        for s in range(0, len(a), 2 * h):
            for k in range(s, s + h):
                a[k], a[k + h] = a[k] + a[k + h], a[k] - a[k + h]
        h *= 2
    return a


def model232():
    """The weight-232 model B0=1+s3+s4 with q=s2: level weight on q=0 and absolute sum of the active transform."""
    wt = [bin(v).count('1') for v in range(1024)]
    s2 = [comb(k, 2) % 2 for k in wt]
    B0 = [(1 + comb(k, 3) + comb(k, 4)) % 2 for k in wt]
    assert sum(B0) == 232 and sum(s2) == 496
    h = sum(b for b, s in zip(B0, s2) if s == 0)
    W = fwt([s * (1 - 2 * b) for b, s in zip(B0, s2)])
    assert sum(w * w for w in W) == 1024 * 496
    return h, sum(abs(w) for w in W), max(abs(w) for w in W)


def local_active():
    """At T=1 with M=1: (-1)^A X0 = 2 and (-1)^A X1 = 6 modulo eight, |Xi|<=18.  The local cost
    (324-X0^2)+(324-X1^2)+R^2/4 with R=(X0+X1)/2 is at least 8(18-(-1)^A O), O=(X0-X1)/2.
    Returns the set of values of (-1)^A O where equality holds.  Not used by the certificates."""
    tight = set()
    for A in (0, 1):
        s = 1 - 2 * A
        for x0, x1 in product(range(-18, 19, 2), repeat=2):
            if (s * x0 - 2) % 8 or (s * x1 - 6) % 8:
                continue
            R, O = (x0 + x1) // 2, (x0 - x1) // 2
            cost4 = 4 * (324 - x0 * x0) + 4 * (324 - x1 * x1) + R * R     # four times the local cost
            assert cost4 >= 32 * (18 - s * O), (A, x0, x1)
            if cost4 == 32 * (18 - s * O):
                tight.add(s * O)
    return tight


def record_arithmetic():
    """Heuristic only, not proved and not used by the certificates: the direct count for the records with the
    allowance 136n+63232-112w, active level at least 144n-4 L1, inactive F ones 224 each (top11_gap.md)."""
    out = []
    for n, h, l1 in ((496, 66, 11296), (496, 86, 13376), (528, 82, 13880)):
        cost = 144 * n - 4 * l1 + 224 * h
        w = (136 * n + 63232 - cost) // 112
        out.append((n, h, 144 * n - 4 * l1, cost, 4 * (w // 4)))
    assert [c for *_, c in out] == [800, 832, 856]
    return out


def fourier_identity_test(trials=20, seed=2027):
    """sum_{q=1} (-1)^A O equals (1/1024) sum_b O^(b) W(b), and is at most L1(W)/2 when |O^|<=512."""
    rng = random.Random(seed)
    for _ in range(trials):
        spec = [rng.choice((0, 0, 512, -512)) for _ in range(1024)]
        O = [v // 1024 if v % 1024 == 0 else Fraction(v, 1024) for v in fwt(spec)]
        q = [rng.randrange(2) for _ in range(1024)]
        A = [rng.randrange(2) for _ in range(1024)]
        W = fwt([qq * (1 - 2 * a) for qq, a in zip(q, A)])
        lhs = sum(o * (1 - 2 * a) for o, qq, a in zip(O, q, A) if qq)
        assert 1024 * lhs == sum(s * w for s, w in zip(spec, W))
        assert 2 * lhs <= sum(abs(w) for w in W)
    return trials


def expect_failure(label, fn):
    try:
        fn()
    except AssertionError as exc:
        print(f'  control passed (rejected): {label}: {str(exc)[:90]}')
        return
    raise SystemExit(f'NEGATIVE CONTROL FAILED: {label} was accepted')


def controls(cert, recs=None):
    print('negative controls (each must be rejected):')
    key = '992,5,0'
    c = cert[key]
    states = list(old.states(0))

    def split_leaf(bad):
        return next(l for l in bad['leaves'] if 'rec' in l)

    def no_active_row():
        bad = json.loads(json.dumps(c))
        leaf = split_leaf(bad)
        leaf['rec']['mult'] = {t: v for t, v in leaf['rec']['mult'].items() if not t.startswith("('act'")}
        check_cell(key, bad)
    expect_failure('record leaf without the active transform row', no_active_row)

    def generic_l1():
        # Cauchy-Schwarz gives only 1024*sqrt(496) < 22806 for an arbitrary A.  With that value in the active
        # row (tag and right side consistent) the record leaf no longer proves the bound.
        bad = json.loads(json.dumps(c))
        bad['gap'] = [86, 22806]
        for leaf in bad['leaves']:
            if 'rec' in leaf:
                leaf['rec']['mult'] = {t.replace("('act', 13376)", "('act', 22806)"): v
                                       for t, v in leaf['rec']['mult'].items()}
        check_cell(key, bad, override=(86, 22806))
    expect_failure('active row with the generic absolute sum 22806', generic_l1)

    def hole():
        bad = json.loads(json.dumps(c))
        for leaf in bad['leaves']:
            if 'non' in leaf:
                for part in (leaf['non']['II'],):
                    part['mult'] = {t.replace("('Anon', 90)", "('Anon', 94)"): v for t, v in part['mult'].items()}
        check_cell(key, bad)
    expect_failure('non-record leaf starting at 94, leaving h=90 uncovered', hole)

    def flipped_sign():
        check_cell(key, c, sign=-1)
    expect_failure('active row with the sign of O reversed (valid in either sign; this tests only that the '
                   'certificate depends on the sign)', flipped_sign)

    def drop_child():
        bad = json.loads(json.dumps(c))
        leaf = next(l for l in bad['leaves'] if 'non' in l and 'split' in l['non']['I'])
        leaf['non']['I'] = leaf['non']['I']['low']
        check_cell(key, bad)
    expect_failure('case I tree with one child removed', drop_child)

    def claim_lower():
        bad = json.loads(json.dumps(c))
        bad['target'] -= 4
        check_cell(key, bad)
    expect_failure('claimed bound lowered by four', claim_lower)

    def missing_weight_leaf():
        bad = json.loads(json.dumps(c))
        bad['leaves'] = bad['leaves'][1:]
        check_cell(key, bad)
    expect_failure('one weight leaf removed', missing_weight_leaf)

    def other_cell():
        check_cell('992,4,1', c)
    expect_failure('certificate used in the cell (4,1)', other_cell)

    def one_entry():
        check_file({key: c})
    expect_failure('certificate file with the entry t=992 only', one_entry)

    def skipped_weight():
        bad = json.loads(json.dumps(c))
        node = next(l for l in bad['leaves'] if 'non' in l and 'split' in l['non']['I'])['non']['I']
        k, a, b = node['split']
        node['split'] = [k, a, D13[D13.index(b) + 1]]
        cover = tree_cover(node, {w: (0, 1024) for w in WORDS})
        assert cover == len(D13) ** len(WORDS), ('case I tree does not cover D13^8 exactly once', cover)
    expect_failure('split that skips a Dickson weight, seen by the count of Dickson points alone', skipped_weight)

    def no_x18():
        pin_states([st for st in states if abs(st[2]) != 18])
    expect_failure('local states with |x|=18 dropped', no_x18)

    def j_only():
        pin_states(states, objective_fn=lambda st: (1 - st[0]) * st[5])
    expect_failure('objective counting only the J one at z=0', j_only)

    def arec_level1(tag, st, *args, **kw):
        if tag[0] == 'Arec':
            return int(st[0] == 0 and st[1] == 1) * st[4], tag[1]
        return coef(tag, st, *args, **kw)
    expect_failure("row 'Arec' on the level q=1", lambda: pin_rows(states, coef_fn=arec_level1))

    if recs is None:
        print('  (the two controls of the record constants need --l1 and were skipped)')
        return

    def l1_12000():
        tie_constants(recs, {992: (86, 12000), 1056: (82, 13880)})
    expect_failure('L1=12000 at t=992, changed consistently in code and file', l1_12000)

    def limit86():
        tie_constants(recs, {992: (86, 13376), 1056: (86, 13880)})
    expect_failure('record limit 86 on the level of 496 points (t=1056)', limit86)


def main():
    t0 = time.time()
    recs = None
    if '--l1' in sys.argv:
        recs = read_l1(sys.argv[sys.argv.index('--l1') + 1])
    states = list(old.states(0))
    print(f'local states: {pin_states(states)}, bits and objective agree with independent formulas')
    print(f'new row families pinned to their levels: {pin_rows(states)} checks')
    if recs is None:
        print('record constants NOT tied to the enumeration (run with --l1 PATH, as verify_top11_gap.sh does)')
    else:
        for t, (n, limit, l1, inside, above) in tie_constants(recs).items():
            print(f"record constants of t={t} from the enumeration: n'={n}, level of {1024 - n} points, limit h<={limit} "
                  f"(fixedrad_end.md), records (h, count) {inside}, largest L1 {l1}; equal to the certificate's"
                  + (f'; records above the limit ignored: h in {above}' if above else ''))
    h, l1, peak = model232()
    print(f'weight-232 model, q=s2: level weight on q=0 {h}, active transform peak {peak}, absolute sum {l1}')
    assert (h, l1, peak) == (66, 11296, 164) and l1 <= GAP[992][1]
    print(f'Fourier identity for the active row: {fourier_identity_test()} random trials passed')
    tight = local_active()
    assert tight == {18, -14}, tight
    print(f'local active inequality cost >= 8(18-(-1)^A O) at M=1: holds, equality for (-1)^A O in {sorted(tight)}')
    for n, h, act, cost, w in record_arithmetic():
        print(f'  heuristic count (not proved, not used), n={n}, h={h}: active {act}, with the level {cost}, w<={w}')
    cert = json.loads((HERE / 'top11_gap.json').read_text())
    check_file(cert)
    print('cell (5,0), level-gap split of top11_gap.md (with the cubic split of top11_rows.md)')
    print('   t  leaves  largest leaf bound  record  case II  case I  bound on w  top11_rows.md  r10lp.md')
    prior = {992: (896, 948), 1056: (944, 984)}
    for key in sorted(cert, key=lambda s: int(s.split(',')[0])):
        best, bound, n, top = check_cell(key, cert[key])
        t = int(key.split(',')[0])
        assert bound == cert[key]['target'] == TARGET[t], (bound, cert[key]['target'])
        print(f'{t:5d}  {n:6d}  {float(best):18.4f}  {top["rec"]:6.1f}  {top["II"]:7.1f}  {top["I"]:6.1f}  '
              f'{bound:10d}  {prior[t][0]:13d}  {prior[t][1]:8d}')
    if '--no-controls' not in sys.argv:
        controls(cert, recs)
    print(f'all certificates verified in exact arithmetic, time {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
