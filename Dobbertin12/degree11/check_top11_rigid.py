"""Exact verifier for top11_rigid.json (see top11_rigid.md).

Cell (i,j)=(5,0) at t=992 and t=1056, where e=0.  top11_rigid.json gives a new case I tree for each non-record
weight leaf of top11_gap.json.  Every other part of top11_gap.json (plain leaves, record leaves, case II leaves)
is checked again here by check_leaf of check_top11_gap.py, imported and not copied, as are all rows of
top11_gap.md ('Anon', the Dickson boxes 'hi' and 'lo' of the eight zeta words, and the rows of r10lp.md).

New rows, valid in case I of the cell (5,0), where zeta_X and zeta_Z are quadratic:

  ('zl', side, h, bq, bm, c, lev, fl):  the word w_h+bq q+bm m+c, with w_1=f, w_2=u, w_5=f+qm, w_6=u+qm, has at
      least fl ones among the points of the side in the set lev.  lev is a level of zeta, zeta+q, zeta+m or
      zeta+q+m, or a cell {q=b1, zeta=b2} or {m=b1, zeta=b2}.  fl must be at most the least floor
      FL[(i',j')][1,k] of r10lp_check.floors() over the classes (i',j') of (Q, polar of zeta) that the Dickson
      boxes allow, with k=2 for zeta and zeta+q+m, k=3 for zeta+q and zeta+m, and k=4 for the cells.
  ('s16hi', side), ('s16lo', side):  the weight of s16=floor((x+y)/16) mod 2 on the side lies in the box of
      'SX' or 'SZ'.  Trees split these boxes only at the gaps (0,64) and (960,1024) of RM(4,10).
  {'empty': side}:  a leaf whose boxes allow no class on that side, so no function lies in it.

The classes allowed by a box come from the table of joint weights (wt zeta, wt zeta+q) -> classes, which this
script recomputes from the 512 simultaneous normal forms of check_r10pairs.forms() and all 2048 affine shifts,
by two Walsh transforms per form.  It reads the table at the pairs (zeta, zeta+q) and (zeta+q+m, zeta+m), since
q+m is affine when P=Q.  It also tests the table on random quadratic pairs, and pins the 16-digit formulas and
the level sets on all 343 local states.

Run python3 check_top11_rigid.py from the degree11 directory.  Standard library only (plus the archive files).
"""
import json
import random
import sys
import time
from ast import literal_eval
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path

sys.dont_write_bytecode = True
import check_r10pairs as old     # noqa: E402
import r10lp_check as new        # noqa: E402
import check_top11_gap as G      # noqa: E402

HERE = Path(__file__).parent
D13, WORDS = G.D13, G.WORDS
TARGET = {992: 844, 1056: 888}
PRIOR = {992: 848, 1056: 896}          # Theorem 1 of top11_gap.md
S16 = ('SX', 'SZ')
S16_GAPS = ((0, 64), (960, 1024))
S16_ATOMS = ((0, 0), (64, 960), (1024, 1024))
LEVELS = ([('z', b) for b in (0, 1)] + [('zq', b) for b in (0, 1)] + [('zm', b) for b in (0, 1)]
          + [('zqm', b) for b in (0, 1)] + [('cq', b1, b2) for b1 in (0, 1) for b2 in (0, 1)]
          + [('cm', b1, b2) for b1 in (0, 1) for b2 in (0, 1)])
LEVEL_K = {'z': 2, 'zqm': 2, 'zq': 3, 'zm': 3, 'cq': 4, 'cm': 4}
HTYPES = (1, 2, 5, 6)
FL = new.floors()


# ---------------------------------------------------------------------------------------------------------
# Local labels

def s16(state):
    return ((state[2] + state[3]) // 16) % 2


def inlevel(lev, state):
    q, m, z = state[1], state[6], G.zeta(state)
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
    raise AssertionError(('unknown level', lev))


def hword(h, bq, bm, c, state):
    phase, q, x, y, f, g, m, u = state
    return (f * (h & 1)) ^ (u * ((h >> 1) & 1)) ^ (q * m * (h >> 2)) ^ (bq * q) ^ (bm * m) ^ c


def pin_digits(states, zside=None):
    """S_X = 4(m+q) + 8(zeta+m) and S_Z = 2 + 4(m+q) + 8(zeta+m+q) modulo 16, on every local state, with the bits
    recomputed by check_top11_gap.raw_bits.  zside replaces the formula of the Z side in a negative control."""
    zside = (lambda m, q, z: 2 + 4 * (m ^ q) + 8 * (z ^ m ^ q)) if zside is None else zside
    count = 0
    for st in states:
        phase, q, x, y = st[:4]
        f, g, m, u = G.raw_bits(st)
        z = f ^ u ^ (q & m)
        want = 4 * (m ^ q) + 8 * (z ^ m) if phase == 0 else zside(m, q, z)
        assert (x + y) % 16 == want, ('16-digit formula', st)
        assert s16(st) == ((x + y) // 16) % 2
        count += 1
    return count


def pin_levels(states):
    """Each level set and word against the raw bits, on every local state."""
    count = 0
    for st in states:
        f, g, m, u = G.raw_bits(st)
        q = st[1]
        z = f ^ u ^ (q & m)
        direct = {('z', 0): z == 0, ('z', 1): z == 1, ('zq', 0): z == q, ('zq', 1): z != q,
                  ('zm', 0): z == m, ('zm', 1): z != m, ('zqm', 0): (z + q + m) % 2 == 0,
                  ('zqm', 1): (z + q + m) % 2 == 1}
        for b1, b2 in product((0, 1), repeat=2):
            direct['cq', b1, b2] = q == b1 and z == b2
            direct['cm', b1, b2] = m == b1 and z == b2
        assert set(direct) == set(LEVELS)
        for lev in LEVELS:
            assert inlevel(lev, st) == int(direct[lev]), ('level', lev, st)
            count += 1
        words = {1: f, 2: u, 5: f ^ (q & m), 6: u ^ (q & m)}
        for h, bq, bm, c in product(HTYPES, (0, 1), (0, 1), (0, 1)):
            assert hword(h, bq, bm, c, st) == words[h] ^ (bq & q) ^ (bm & m) ^ c
    return count


def pin_tops():
    """Fourth parts in the cell (5,0), in the model of r10lp.md: f has Gamma(Q), u has Gamma(P), qm has Q^P.
    With P=Q the words of HTYPES have fourth part Gamma(Q), and the other three have none.  The polars of
    zeta+q+m and zeta+m are those of zeta and zeta+q, and the cells of (q,zeta) and (m,zeta) have the same top."""
    F = [old.sq(old.Q), old.sq(old.Q), old.mul(old.Q, old.Q)]
    tops = {}
    for h in range(1, 8):
        top = set()
        for b in range(3):
            if h >> b & 1:
                top ^= F[b]
        tops[h] = top
    assert all(tops[h] == old.sq(old.Q) for h in HTYPES), 'word types'
    assert all(not tops[h] for h in (3, 4, 7)), 'words without a fourth part'
    assert len(old.sq(old.Q)) > 0
    return tops


# ---------------------------------------------------------------------------------------------------------
# The class table

def quad_vec(edges):
    out = []
    for x in range(1024):
        v = 0
        for e in edges:
            v ^= int(x & e == e)
        out.append(v)
    return out


def joint_tables():
    """{cq: {(wt zeta, wt zeta+q): set of classes}} with q=q0+cq, q0 the form of check_r10pairs.Q (weight 496).
    Every quadratic zeta is zeta0+l+c, zeta0 the form of one of the 512 normal forms p, l linear, c constant."""
    q0 = quad_vec(old.Q)
    assert sum(q0) == 496
    tables = {0: {}, 1: {}}
    count = 0
    for p in old.forms():
        count += 1
        cls = (old.hr(p), old.hr(set(p) ^ set(old.Q)))
        z0 = quad_vec(p)
        for cq in (0, 1):
            Wz = G.fwt([1 - 2 * v for v in z0])
            Wzq = G.fwt([1 - 2 * (v ^ w ^ cq) for v, w in zip(z0, q0)])
            tab = tables[cq]
            for a, b in zip(Wz, Wzq):
                wa, wb = (1024 - a) // 2, (1024 - b) // 2
                tab.setdefault((wa, wb), set()).add(cls)
                tab.setdefault((1024 - wa, 1024 - wb), set()).add(cls)
    assert count == 512
    for tab in tables.values():
        assert all(a in D13 and b in D13 for a, b in tab)
    return tables


def random_pairs_test(tables, trials=300, seed=2027):
    """Random quadratic zeta (random polar, random affine part), q=q0+cq in a random symplectic-free position:
    its class, computed directly, must be listed at its weights.  A test of the normal forms, not a proof."""
    rng = random.Random(seed)
    q0 = quad_vec(old.Q)
    edges = [(1 << a) | (1 << b) for a in range(10) for b in range(a + 1, 10)]
    for _ in range(trials):
        R = [e for e in edges if rng.randrange(2)]
        lin = rng.randrange(1024)
        c = rng.randrange(2)
        z = [v ^ (bin(x & lin).count('1') & 1) ^ c for x, v in enumerate(quad_vec(R))]
        polar = set()
        for e in R:
            polar ^= {e}
        cls = (old.hr(sorted(polar)), old.hr(polar ^ set(old.Q)))
        for cq in (0, 1):
            q = [v ^ cq for v in q0]
            wz, wzq = sum(z), sum(a ^ b for a, b in zip(z, q))
            assert cls in tables[cq].get((wz, wzq), set()), ('class missing from the table', cls, wz, wzq, cq)
    return trials


def classes(table, box, side):
    s = 'XZ'[side]

    def union(w1, w2):
        out = set()
        for a in D13:
            if box[w1][0] <= a <= box[w1][1]:
                for b in D13:
                    if box[w2][0] <= b <= box[w2][1]:
                        out |= table.get((a, b), set())
        return out
    return union(s, s + 'q') & union(s + 'qm', s + 'm')


# ---------------------------------------------------------------------------------------------------------
# Leaves and trees

def coef(tag, state, ctx, box, allowed, gap, floors):
    """New rows here, all others through check_top11_gap.coef.  floors[side][k] is the least floor of the box."""
    k = tag[0]
    if k == 'zl':
        assert 'zl' in allowed, ('row not allowed in this leaf', tag)
        _, side, h, bq, bm, c, lev, fl = tag
        assert side in (0, 1) and h in HTYPES and {bq, bm, c} <= {0, 1} and lev in LEVELS, ('bad zeta-level row', tag)
        assert type(fl) is int and 0 < fl <= floors[side][LEVEL_K[lev[0]]], ('zeta-level floor not justified', tag)
        return -int(state[0] == side) * inlevel(lev, state) * hword(h, bq, bm, c, state), -fl
    if k in ('s16hi', 's16lo'):
        assert 's16' in allowed, ('row not allowed in this leaf', tag)
        side = tag[1]
        assert side in (0, 1) and len(tag) == 2
        lo, hi = box[S16[side]]
        v = int(state[0] == side) * s16(state)
        return (v, hi) if k == 's16hi' else (-v, -lo)
    return G.coef(tag, state, ctx, box, allowed, gap)


def check_leaf(states, ctx, leaf, box, gap, table, stats):
    """Returns None for a proved contradiction or an empty box, else the exact bound on w."""
    cls = [classes(table, box, side) for side in (0, 1)]
    if 'empty' in leaf:
        assert set(leaf) == {'empty'} and leaf['empty'] in (0, 1)
        assert not cls[leaf['empty']], ('box is not empty', leaf, box)
        stats['empty'] += 1
        return None
    assert all(cls), ('a box with no class must be an empty leaf', box)
    floors = [{k: min(FL[c][1, k] for c in cls[side]) for k in (2, 3, 4)} for side in (0, 1)]
    scale = leaf['scale']
    assert type(scale) is int and scale >= 0
    terms = [(literal_eval(t), v) for t, v in leaf['mult'].items()]
    assert all(type(v) is int and v > 0 for _, v in terms)
    allowed = {'hi', 'lo', 'Anon', 'zl', 's16'}
    limit = None
    for st in states:
        a = b = 0
        for tag, mult in terms:
            v, w = coef(tag, st, ctx, box, allowed, gap, floors)
            a += mult * v
            b += mult * w
        assert a >= scale * G.objective(st), ('pointwise check failed', st)
        if limit is None:
            limit = b
        assert limit == b, 'right side depends on the state'
    stats['leaves'] += 1
    stats['zl'] += sum(1 for tag, _ in terms if tag[0] == 'zl')
    stats['s16'] += sum(1 for tag, _ in terms if tag[0] in ('s16hi', 's16lo'))
    if scale == 0:
        assert limit < 0, 'Farkas certificate does not give a contradiction'
        return None
    return Fraction(limit, scale)


def check_tree(states, ctx, node, box, out, gap, table, stats):
    if 'split' in node:
        assert set(node) == {'split', 'low', 'high'}
        k, a, b = node['split']
        lo, hi = box[k]
        if k in WORDS:
            assert a in D13 and b in D13 and a < b, ('bad split', node['split'])
            assert not any(a < d < b for d in D13), ('split skips a Dickson weight', node['split'])
        else:
            assert k in S16 and (a, b) in S16_GAPS, ('bad 16-digit split', node['split'])
        assert lo <= a and b <= hi, ('split outside the box', node['split'], box[k])
        check_tree(states, ctx, node['low'], {**box, k: (lo, a)}, out, gap, table, stats)
        check_tree(states, ctx, node['high'], {**box, k: (b, hi)}, out, gap, table, stats)
        return
    out.append(check_leaf(states, ctx, node, box, gap, table, stats))


def tree_cover(node, box):
    """Points of D13^8 x ATOMS^2 in the leaf boxes, counted with multiplicity.  Equal to 13^8 * 3^2 exactly when the
    leaves partition the root box, whatever the local assertions of check_tree do."""
    if 'split' not in node:
        n = prod(sum(1 for d in D13 if box[k][0] <= d <= box[k][1]) for k in WORDS)
        return n * prod(sum(1 for lo, hi in S16_ATOMS if box[w][0] <= lo and hi <= box[w][1]) for w in S16)
    k, a, b = node['split']
    lo, hi = box[k]
    return tree_cover(node['low'], {**box, k: (lo, a)}) + tree_cover(node['high'], {**box, k: (b, hi)})


def check_cell(key, gapcert, cert, tables, target=None):
    """All leaves of top11_gap.json[key], with the case I trees replaced by those of cert.  Returns the largest
    leaf bound, the bound on w, the largest bound of each kind, and counts."""
    t, i, j = map(int, key.split(','))
    assert (i, j) == (5, 0) and t in TARGET, 'the new rows are proved only for case I of the cell (5,0) with e=0'
    target = cert['target'] if target is None else target
    gap = tuple(cert['gap'])
    assert gap == G.GAP[t] == tuple(gapcert['gap']), ('level-gap constants differ', gap, G.GAP[t])
    table = tables[int(t == 1056)]
    bounds = new.floors()[i, j]
    states = list(old.states(0))
    assert len(states) == 343
    trees = {json.dumps(tr['fix'], sort_keys=True): tr['I'] for tr in cert['trees']}
    assert len(trees) == len(cert['trees']), 'two trees for one weight leaf'
    nonfix = [json.dumps(leaf['fix'], sort_keys=True) for leaf in gapcert['leaves'] if 'non' in leaf]
    assert sorted(nonfix) == sorted(trees), ('trees and non-record leaves differ', sorted(nonfix), sorted(trees))
    vals, kinds = [], {'plain': [], 'rec': [], 'II': [], 'I': []}
    stats = {'leaves': 0, 'empty': 0, 'zl': 0, 's16': 0}
    for leaf in gapcert['leaves']:
        fix = leaf['fix']
        assert set(fix) <= set(new.KEYS)
        ctx = (t // 2, i, j, bounds, fix)
        if 'plain' in leaf:
            assert set(leaf) == {'fix', 'plain'}
            v = G.check_leaf(states, ctx, leaf['plain'], {}, set(), gap)
            vals.append(v)
            kinds['plain'].append(v)
            continue
        assert set(leaf) == {'fix', 'rec', 'non'} and set(leaf['non']) == {'I', 'II'}
        v = G.check_leaf(states, ctx, leaf['rec'], {}, {'Arec', 'act'}, gap)
        vals.append(v)
        kinds['rec'].append(v)
        v = G.check_leaf(states, ctx, leaf['non']['II'], {}, {'II', 'Anon'}, gap)
        vals.append(v)
        kinds['II'].append(v)
        node = trees[json.dumps(fix, sort_keys=True)]
        root = {k: (0, 1024) for k in WORDS + S16}
        tree = []
        check_tree(states, ctx, node, root, tree, gap, table, stats)
        cover = tree_cover(node, root)
        assert cover == len(D13) ** len(WORDS) * len(S16_ATOMS) ** len(S16), ('case I tree is not a partition', cover)
        vals.extend(tree)
        kinds['I'].extend(tree)
    for full in product(new.allowed(i), new.allowed(j), new.allowed(i), new.allowed(j)):
        d = dict(zip(new.KEYS, full))
        assert any(all(d[k] == v for k, v in leaf['fix'].items()) for leaf in gapcert['leaves']), ('uncovered', d)
    live = [v for v in vals if v is not None]
    bound = 4 * (max(live) // 4)
    assert bound <= target, ('the leaves do not prove the stated bound', bound, target)
    top = {k: max([float(v) for v in s if v is not None], default=None) for k, s in kinds.items()}
    return max(live), bound, top, stats


def check_file(cert):
    assert set(cert) == {f'{t},5,0' for t in TARGET}, ('certificate entries', sorted(cert))
    for t, b in TARGET.items():
        assert cert[f'{t},5,0']['target'] == b, ('claimed bound', t, cert[f'{t},5,0']['target'])


# ---------------------------------------------------------------------------------------------------------
# Negative controls

def controls(gapcert, cert, tables):
    print('negative controls (each must be rejected):')
    key = '1056,5,0'
    c = cert[key]
    states = list(old.states(0))
    expect = G.expect_failure

    def copy():
        return json.loads(json.dumps(c))

    def leaves(node):
        if 'split' in node:
            yield from leaves(node['low'])
            yield from leaves(node['high'])
        else:
            yield node

    def first_leaf_with(bad, pred):
        for tr in bad['trees']:
            for lf in leaves(tr['I']):
                if pred(lf):
                    return lf
        raise AssertionError('control not applicable')

    def raised_floor():
        bad = copy()
        lf = first_leaf_with(bad, lambda lf: any(t.startswith("('zl'") for t in lf.get('mult', {})))
        tag = next(t for t in lf['mult'] if t.startswith("('zl'"))
        tt = literal_eval(tag)
        lf['mult'][repr(tt[:-1] + (tt[-1] + 2,))] = lf['mult'].pop(tag)
        check_cell(key, gapcert[key], bad, tables)
    expect('zeta-level row with its floor raised by two', raised_floor)

    def wrong_type():
        bad = copy()
        lf = first_leaf_with(bad, lambda lf: any(t.startswith("('zl'") for t in lf.get('mult', {})))
        tag = next(t for t in lf['mult'] if t.startswith("('zl'"))
        tt = literal_eval(tag)
        lf['mult'][repr(tt[:2] + (3,) + tt[3:])] = lf['mult'].pop(tag)
        check_cell(key, gapcert[key], bad, tables)
    expect('zeta-level row on the word f+u, which has no fourth part when P=Q', wrong_type)

    def wrong_table():
        check_cell(key, gapcert[key], c, {0: tables[1], 1: tables[0]})
    expect('class table of the other weight of q (q0+1 and q0 swapped)', wrong_table)

    def fake_empty():
        bad = copy()
        lf = first_leaf_with(bad, lambda lf: 'mult' in lf)
        lf.clear()
        lf['empty'] = 0
        check_cell(key, gapcert[key], bad, tables)
    expect('a live box declared empty', fake_empty)

    def wide_gap():
        bad = copy()

        def walk(node):
            if 'split' in node:
                if node['split'][0] in S16:
                    node['split'] = [node['split'][0], 0, 128] if node['split'][1] == 0 else node['split']
                    if node['split'][1] == 0:
                        return True
                return walk(node['low']) or walk(node['high'])
            return False
        assert any(walk(tr['I']) for tr in bad['trees'])
        check_cell(key, gapcert[key], bad, tables)
    expect('16-digit split at (0,128): degree four allows weight 64', wide_gap)

    def no_s16():
        bad = copy()
        lf = first_leaf_with(bad, lambda lf: any(t.startswith("('s16") for t in lf.get('mult', {})))
        lf['mult'] = {t: v for t, v in lf['mult'].items() if not t.startswith("('s16")}
        check_cell(key, gapcert[key], bad, tables)
    expect('a leaf with its 16-digit rows removed', no_s16)

    def one_leaf():
        # A split tree was split because the program of its root box exceeds the target, so no certificate
        # of the root box can prove the target.  A deep leaf moved to the root must be rejected.
        bad = copy()
        tr = next(tr for tr in bad['trees'] if 'split' in tr['I'])
        tr['I'] = next(lf for lf in leaves(tr['I']) if 'mult' in lf)
        check_cell(key, gapcert[key], bad, tables)
    expect('case I tree replaced by its first leaf', one_leaf)

    def skipped_weight():
        bad = copy()
        tr = next(tr for tr in bad['trees'] if 'split' in tr['I'] and tr['I']['split'][0] in WORDS)
        k, a, b = tr['I']['split']
        tr['I']['split'] = [k, a, D13[D13.index(b) + 1]]
        root = {w: (0, 1024) for w in WORDS + S16}
        cover = tree_cover(tr['I'], root)
        assert cover == len(D13) ** len(WORDS) * len(S16_ATOMS) ** len(S16), ('tree is not a partition', cover)
    expect('split that skips a Dickson weight, seen by the count of points alone', skipped_weight)

    def skipped_weight_full():
        bad = copy()
        tr = next(tr for tr in bad['trees'] if 'split' in tr['I'] and tr['I']['split'][0] in WORDS)
        k, a, b = tr['I']['split']
        tr['I']['split'] = [k, a, D13[D13.index(b) + 1]]
        check_cell(key, gapcert[key], bad, tables)
    expect('split that skips a Dickson weight, full check', skipped_weight_full)

    def missing_tree():
        bad = copy()
        bad['trees'] = bad['trees'][1:]
        check_cell(key, gapcert[key], bad, tables)
    expect('one non-record weight leaf without a tree', missing_tree)

    def claim_lower():
        check_cell(key, gapcert[key], c, tables, target=c['target'] - 4)
    expect('claimed bound lowered by four', claim_lower)

    def other_cell():
        check_cell('1056,4,1', gapcert[key], c, tables)
    expect('certificate used in the cell (4,1)', other_cell)

    def zside_as_x():
        pin_digits(states, zside=lambda m, q, z: 4 * (m ^ q) + 8 * (z ^ m))
    expect('16-digit formula of the X side used on the Z side', zside_as_x)

    def one_entry():
        check_file({key: c})
    expect('certificate file with the entry t=1056 only', one_entry)


def main():
    t0 = time.time()
    states = list(old.states(0))
    print(f'local states: {G.pin_states(states)}, bits and objective agree with independent formulas')
    print(f'16-digit formulas S_X=4(m+q)+8(zeta+m) and S_Z=2+4(m+q)+8(zeta+m+q) mod 16: {pin_digits(states)} states')
    print(f'level sets and words pinned to the raw bits: {pin_levels(states)} checks')
    pin_tops()
    print('fourth parts with P=Q: f, u, f+qm, u+qm have Gamma(Q); f+u, qm, f+u+qm have none')
    tables = joint_tables()
    print(f'class tables from 512 normal forms x 2048 affine shifts: {len(tables[0])} weight pairs (q0), '
          f'{len(tables[1])} (q0+1); time {time.time() - t0:.0f} s')
    print(f'random quadratic pairs found in the tables: {random_pairs_test(tables)} trials')
    gapcert = json.loads((HERE / 'top11_gap.json').read_text())
    G.check_file(gapcert)
    cert = json.loads((HERE / 'top11_rigid.json').read_text())
    check_file(cert)
    print('cell (5,0): top11_gap.json with the case I trees of top11_rigid.json')
    print('   t  trees  leaves  empty  zl rows  s16 rows  record  case II  case I  bound on w  top11_gap.md')
    for key in sorted(cert, key=lambda s: int(s.split(',')[0])):
        t = int(key.split(',')[0])
        best, bound, top, st = check_cell(key, gapcert[key], cert[key], tables)
        assert bound == cert[key]['target'] == TARGET[t], (bound, cert[key]['target'])
        print(f'{t:5d}  {len(cert[key]["trees"]):5d}  {st["leaves"]:6d}  {st["empty"]:5d}  {st["zl"]:7d}  '
              f'{st["s16"]:8d}  {top["rec"]:6.1f}  {top["II"]:7.1f}  {top["I"]:6.1f}  {bound:10d}  {PRIOR[t]:12d}')
        assert st['zl'] > 0 and st['s16'] > 0 and st['leaves'] > 0
    if '--no-controls' not in sys.argv:
        controls(gapcert, cert, tables)
    print(f'all certificates verified in exact arithmetic, time {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
