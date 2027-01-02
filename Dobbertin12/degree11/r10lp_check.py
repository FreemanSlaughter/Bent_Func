"""Exact verifier for the strengthened rank-pair table of r10lp.md.

Run  python3 r10lp_check.py            (needs r10lp.json and check_r10pairs.py beside the script)
     python3 r10lp_check.py --selftest (negative controls and brute-force tests of the row families)
     python3 r10lp_check.py --branches (needs r10lp_branches.json: closed weight branches)

Only the Python standard library is used.  The simultaneous normal forms, the Gram routine, and the
local states are imported from the archive's check_r10pairs.py.  Everything else is recomputed here.
"""
from ast import literal_eval
from fractions import Fraction
from itertools import product
from pathlib import Path
import json
import random
import sys

import check_r10pairs as old

N = 1024
KEYS = ('m0', 'k0', 'm1', 'k1')   # weights of M, q+M (X side) and L, q+L (Z side)


def allowed(k):
    """Weights of a quadratic or lower word of polar half-rank k on ten bits."""
    if k == 0:
        return (0, 512, 1024)
    if k == 5:
        return (496, 528)
    return (512 - (512 >> k), 512, 512 + (512 >> k))


def floors():
    """Floors indexed by (i,j) -> {(h, lev)}.
    lev 0: the whole ten-space.  lev 1,2,3: one level of q, m, q+m.  lev 4: one cell of (q,m).
    Each entry is the minimum over the simultaneous normal forms of the class."""
    r = [0, 0, 64, 128, 184, 232]
    out = {}
    count = 0
    for p in old.forms():
        count += 1
        i, j = old.hr(p), old.hr(set(p) ^ set(old.Q))
        d = out.setdefault((i, j), {})
        F = [old.sq(old.Q), old.sq(p), old.mul(old.Q, p)]
        for h in range(1, 8):
            top = set()
            for b in range(3):
                if h >> b & 1:
                    top ^= F[b]
            for k, g in enumerate(([0], old.Q, p, set(p) ^ set(old.Q), old.mul(old.Q, p))):
                v = old.gram(tuple(sorted(old.mul(top, g))))
                d[h, k] = min(d.get((h, k), 1024), v)
    assert count == 512 and len(out) == 21
    for (i, j), d in out.items():
        for h in range(1, 8):
            for k in (1, 2, 3):
                d[h, k] = max(d[h, k], 2 * d[h, 4])
            d[h, 0] = max(d[h, 0], 2 * max(d[h, k] for k in (1, 2, 3)), {1: 232, 2: r[i], 7: r[j]}.get(h, 0))
    return out


def level(lk, lb, q, m):
    if lk == 0:
        return 1
    if lk == 4:
        return int(q == (lb & 1) and m == (lb >> 1))
    return int((q, m, q ^ m)[lk - 1] == lb)


def row(tag, state, ctx):
    """Local coefficient and total upper bound of one row.  ctx = (nq, i, j, floor table, fixed weights)."""
    phase, q, x, y, f, g, m, u = state
    nq, i, j, bounds, fix = ctx
    kind = tag[0]
    if kind == 'o':
        return -int(phase == q == x == 0), -1
    if kind == 'P':
        _, s, sg = tag
        return sg * (x + s * y) ** 2, sg * N * N
    side = tag[1]
    A = int(phase == side)
    if kind == 'n':
        return tag[2] * A, tag[2] * N
    if kind == 'q':
        return tag[2] * A * q, tag[2] * nq
    if kind in ('m', 'k'):
        sg = tag[2]
        k = i if kind == 'm' else j
        word = m if kind == 'm' else q ^ m
        v = fix.get(kind + str(side))
        if v is None:
            v = 512 + sg * (512 >> k)
        else:
            assert v in allowed(k)
        return sg * A * word, sg * v
    if kind == 'w':
        _, _, h, bq, bm, cc, lk, lb = tag
        word = (f * (h & 1)) ^ (u * ((h >> 1) & 1)) ^ (q * m * (h >> 2)) ^ (bq * q) ^ (bm * m) ^ cc
        assert bounds[h, lk] > 0
        return -A * level(lk, lb, q, m) * word, -bounds[h, lk]
    assert kind in ('F', 'O')
    _, _, s, z, sign = tag
    D = (x + s * y) * A
    a = sign * (1 - 2 * (0, q, m, q ^ m)[z]) * D
    k = 1 << (0, 5, i, j)[z]
    return (a, N * k) if kind == 'F' else (k * a - D * D, 0)


def all_tags(bounds):
    tags = [('o',)]
    tags += [('P', s, sg) for s in (1, -1) for sg in (1, -1)]
    for side in (0, 1):
        tags += [(c, side, sg) for c in 'nqmk' for sg in (1, -1)]
        for h in range(1, 8):
            for bq, bm, cc in product((0, 1), repeat=3):
                for lk, lbs in ((0, (0,)), (1, (0, 1)), (2, (0, 1)), (3, (0, 1)), (4, (0, 1, 2, 3))):
                    if bounds[h, lk] > 0:
                        tags += [('w', side, h, bq, bm, cc, lk, lb) for lb in lbs]
        for kind in 'FO':
            tags += [(kind, side, s, z, sign) for s in (1, -1) for z in range(4) for sign in (1, -1)]
    return tags


def check_leaf(t, i, j, bounds, leaf):
    """Verify one certificate.  Returns None for a proved contradiction, else the exact bound on w."""
    e = int(t == 1024)
    fix, scale, terms = leaf['fix'], leaf['scale'], leaf['mult']
    assert set(fix) <= set(KEYS)
    assert type(scale) is int and scale >= 0
    ctx = (496 if e else t // 2, i, j, bounds, fix)
    weights = [(literal_eval(tag), mult) for tag, mult in terms.items()]
    assert all(type(v) is int and v > 0 for _, v in weights)
    limit = None
    for state in old.states(e):
        a = b = 0
        for tag, mult in weights:
            v, w = row(tag, state, ctx)
            a += mult * v
            b += mult * w
        phase, q, x, y, f, g, m, u = state
        assert a >= scale * phase * (f + g), ('pointwise check failed', t, i, j, state)
        if limit is None:
            limit = b
        assert limit == b
    if scale == 0:
        assert limit < 0
        return None
    return Fraction(limit, scale)


def check_cell(t, i, j, bounds, leaves):
    """Verify every leaf and that the leaves cover all weight assignments.  Returns the bound or None."""
    vals = []
    for leaf in leaves:
        vals.append(check_leaf(t, i, j, bounds, leaf))
    for full in product(allowed(i), allowed(j), allowed(i), allowed(j)):
        d = dict(zip(KEYS, full))
        assert any(all(d[k] == v for k, v in leaf['fix'].items()) for leaf in leaves), ('uncovered', t, i, j, d)
    live = [v for v in vals if v is not None]
    if not live:
        return None
    return 4 * (max(live) // 4)


def table(cert):
    fl = floors()
    assert len(cert) == 63
    out = {}
    for (i, j), bounds in sorted(fl.items()):
        out[i, j] = [check_cell(t, i, j, bounds, cert[f'{i}{j}-{t}']) for t in (992, 1024, 1056)]
    return out


def branch_table(closed):
    """Verify the closed nodes of r10lp_branches.json and list the weight branches that stay open.
    A node is closed by a certificate that its program is empty or that w < 580 there."""
    fl = floors()
    out = {}
    for (i, j), bounds in sorted(fl.items()):
        if i + j > 8:
            continue
        for t in (992, 1024, 1056):
            nodes = closed[f'{i}{j}-{t}']
            for node in nodes:
                v = check_leaf(t, i, j, bounds, node)
                assert v is None or v < 580, (t, i, j, node['fix'], v)
            live = []
            for full in product(allowed(i), allowed(j), allowed(i), allowed(j)):
                d = dict(zip(KEYS, full))
                if not any(all(d[k] == v for k, v in node['fix'].items()) for node in nodes):
                    live.append(full)
            out[i, j, t] = live
    return out


# ---------------------------------------------------------------------------------------------
# Self tests.

def _walsh(v):
    v = list(v)
    h = 1
    while h < len(v):
        for a in range(0, len(v), 2 * h):
            for b in range(a, a + h):
                v[b], v[b + h] = v[b] + v[b + h], v[b] - v[b + h]
        h *= 2
    return v


def selftest(cert):
    fl = floors()
    rng = random.Random(1)
    # 1. The two Fourier rows on random data: D is the transform of a function with values 0,1,-1
    #    and R is a quadratic of half-rank k.
    for trial in range(20):
        k = rng.randrange(6)
        lin = rng.randrange(1024)
        R = [(bin(a & (a >> 5) & ((1 << k) - 1)).count('1') + bin(a & lin).count('1')) % 2 for a in range(1024)]
        u = [rng.choice((0, 0, 1, -1)) for _ in range(1024)]
        D = _walsh(u)
        lhs = sum(d * (1 - 2 * r) for d, r in zip(D, R))
        sq = sum(d * d for d in D)
        assert sq == 1024 * sum(abs(c) for c in u)
        assert abs(lhs) <= 1024 << k and (abs(lhs) << k) <= sq
    print('Fourier rows hold on 20 random examples')
    # 2. Negative controls on certificates.
    failures = 0
    samples = ['50-992', '35-992', '05-1056', '52-1024']
    for key in samples:
        i, j, t = int(key[0]), int(key[1]), int(key[3:])
        leaves = cert[key]
        good = check_cell(t, i, j, fl[i, j], leaves)
        leaf = max((l for l in leaves if l['scale']), key=lambda l: Fraction(sum(1 for _ in l['mult']), 1))
        # (a) drop the largest multiplier
        bad = dict(leaf)
        big = max(leaf['mult'], key=leaf['mult'].get)
        bad['mult'] = {a: b for a, b in leaf['mult'].items() if a != big}
        try:
            check_leaf(t, i, j, fl[i, j], bad)
        except AssertionError:
            failures += 1
        # (b) double the scale, which would halve the bound
        bad = dict(leaf)
        bad['scale'] = 2 * leaf['scale']
        try:
            check_leaf(t, i, j, fl[i, j], bad)
        except AssertionError:
            failures += 1
        # (c) lose a leaf of a branched cell, or forge a weight that is not allowed
        if len(leaves) > 1:
            try:
                check_cell(t, i, j, fl[i, j], leaves[1:])
            except AssertionError:
                failures += 1
        else:
            bad = dict(leaf)
            bad['fix'] = {'m0': 500}
            bad['mult'] = dict(leaf['mult'])
            bad['mult']["('m', 0, 1)"] = 1
            try:
                check_leaf(t, i, j, fl[i, j], bad)
            except AssertionError:
                failures += 1
        print('negative controls at', key, 'bound', good)
    assert failures == 3 * len(samples), failures
    print('all', failures, 'corrupted certificates were rejected')


if __name__ == '__main__':
    cert = json.loads(Path(__file__).with_name('r10lp.json').read_text())
    if '--selftest' in sys.argv:
        selftest(cert)
        sys.exit(0)
    if '--branches' in sys.argv:
        closed = json.loads(Path(__file__).with_name('r10lp_branches.json').read_text())
        res = branch_table(closed)
        print('Open weight branches (wt M, wt(q+M) | wt L, wt(q+L)).  All others are certified empty or have w<580.')
        print('i j t     closed nodes, open branches of all, open X pairs, open Z pairs')
        for (i, j, t), live in sorted(res.items(), key=lambda kv: (kv[0][2], kv[0][:2])):
            X = sorted({k[:2] for k in live})
            Z = sorted({k[2:] for k in live})
            tot = len(allowed(i)) ** 2 * len(allowed(j)) ** 2
            print(i, j, t, ' ', len(closed[f'{i}{j}-{t}']), ' %d of %d ' % (len(live), tot), 'X', X, ' Z', Z)
        assert res[5, 0, 992] and {k[:2] for k in res[5, 0, 992]} == {(496, 0)}
        sys.exit(0)
    res = table(cert)
    print('P P+Q  t992 t1024 t1056  (upper bounds on w)   leaves')
    for (i, j), d in sorted(res.items()):
        n = [len(cert[f'{i}{j}-{t}']) for t in (992, 1024, 1056)]
        print(i, j, *[x if x is not None else 'excluded' for x in d], '  ', *n)
    assert res[5, 5] == [None] * 3 and res[4, 5][0] is None and res[5, 4][0] is None
    live = {k: v for k, v in res.items() if k[0] + k[1] <= 8}
    print('Maxima over the cells with i+j<=8:', *[max(a[k] for a in live.values()) for k in range(3)])
