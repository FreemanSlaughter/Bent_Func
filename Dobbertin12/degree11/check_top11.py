"""Exact verifier for top11.json (see top11_rows.md).

Cell (i,j)=(5,0) at t=992 and t=1056, where e=0.  The local states, the rows and the weight floors are those of
r10lp.md, imported from check_r10pairs.py and r10lp_check.py.  Two row families are new.  On each side put

    zeta = f + u + q m        (labels of that side)

  'II' rows (case II, zeta not quadratic):  for rho in {0, q, m, q+m} and c in {0,1}, the weight of
        zeta + rho + c on the side is at least 128.
  'hi', 'lo' rows (case I, zeta quadratic):  for the eight words zeta + rho on the two sides, the weight lies
        in a box [lo, hi] whose ends are Dickson weights.  The box comes from the tree in the certificate.

A weight leaf fixes some of the four quadratic weights (m0,k0,m1,k1) as in r10lp_check.py.  It is either plain
(old rows only) or split into a case II leaf and a case I tree.  A tree node splits one word at two consecutive
Dickson weights a<b into the boxes [lo,a] and [b,hi].  The checker verifies every leaf pointwise in integers,
the covering of all weight assignments, and the tree splits.  The bound on w is four times the floor of a quarter
of the largest leaf bound, as in r10lp_check.py.

Run python3 check_top11.py from the degree11 directory.  Standard library only (plus the archive files).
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
D13 = (0, 256, 384, 448, 480, 496, 512, 528, 544, 576, 640, 768, 1024)   # weights of quadratic words, ten bits
WORDS = ('X', 'Xq', 'Xm', 'Xqm', 'Z', 'Zq', 'Zm', 'Zqm')
OLD_KINDS = {'o', 'P', 'n', 'q', 'm', 'k', 'w', 'F', 'O'}
CUBIC_FLOOR = 128   # minimum distance of RM(3,10)


def zeta(state, variant=0):
    phase, q, x, y, f, g, m, u = state
    if variant == 1:          # used only by a negative control
        return f ^ u
    return f ^ u ^ (q & m)


def rho(name, state):
    phase, q, x, y, f, g, m, u = state
    return {'': 0, 'q': q, 'm': m, 'qm': q ^ m}[name]


def word(name, state, variant=0):
    side = 0 if name[0] == 'X' else 1
    return int(state[0] == side) * (zeta(state, variant) ^ rho(name[1:], state))


def coef(tag, state, ctx, box, kind_allowed, variant=0, floor=CUBIC_FLOOR):
    """Coefficient and right side of one row at one state."""
    k = tag[0]
    if k in OLD_KINDS:
        return new.row(tag, state, ctx)
    assert k in kind_allowed, ('row not allowed in this leaf', tag)
    if k == 'II':
        _, side, r, c = tag
        assert side in (0, 1) and r in ('', 'q', 'm', 'qm') and c in (0, 1)
        return -int(state[0] == side) * (zeta(state, variant) ^ rho(r, state) ^ c), -floor
    if k == 'hi':
        return word(tag[1], state, variant), box[tag[1]][1]
    if k == 'lo':
        return -word(tag[1], state, variant), -box[tag[1]][0]
    raise AssertionError(('unknown row', tag))


def check_leaf(states, ctx, leaf, box, kinds, variant=0, floor=CUBIC_FLOOR):
    """Returns None for a proved contradiction, else the exact bound on w."""
    scale = leaf['scale']
    assert type(scale) is int and scale >= 0
    terms = [(literal_eval(t), v) for t, v in leaf['mult'].items()]
    assert all(type(v) is int and v > 0 for _, v in terms)
    limit = None
    for st in states:
        a = b = 0
        for tag, mult in terms:
            v, w = coef(tag, st, ctx, box, kinds, variant, floor)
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


def check_tree(states, ctx, node, box, out, variant=0):
    if 'split' in node:
        k, a, b = node['split']
        assert k in WORDS and a in D13 and b in D13 and a < b, ('bad split', node['split'])
        assert not any(a < d < b for d in D13), ('split skips a Dickson weight', node['split'])
        lo, hi = box[k]
        assert lo <= a and b <= hi, ('split outside the box', node['split'], box[k])
        check_tree(states, ctx, node['low'], {**box, k: (lo, a)}, out, variant)
        check_tree(states, ctx, node['high'], {**box, k: (b, hi)}, out, variant)
        return
    out.append(check_leaf(states, ctx, node, box, {'hi', 'lo'}, variant))


def check_cell(key, cert, variant=0, floor=CUBIC_FLOOR, plain_out=None):
    """Checks every leaf and the coverage. If plain_out is a list, the outcome of each plain leaf is
    appended to it as (fix, value), with value None for a Farkas certificate."""
    t, i, j = map(int, key.split(','))
    assert (i, j) == (5, 0) and t in (992, 1056), 'the new rows are proved only for the cell (5,0) with e=0'
    bounds = new.floors()[i, j]
    states = list(old.states(0))
    vals = []
    for leaf in cert['leaves']:
        fix = leaf['fix']
        assert set(fix) <= set(new.KEYS)
        ctx = (t // 2, i, j, bounds, fix)
        if 'plain' in leaf:
            assert set(leaf) == {'fix', 'plain'}
            vals.append(check_leaf(states, ctx, leaf['plain'], {}, set()))
            if plain_out is not None:
                plain_out.append((fix, vals[-1]))
            continue
        assert set(leaf) == {'fix', 'I', 'II'}
        vals.append(check_leaf(states, ctx, leaf['II'], {}, {'II'}, variant, floor))
        check_tree(states, ctx, leaf['I'], {k: (0, 1024) for k in WORDS}, vals, variant)
    for full in product(new.allowed(i), new.allowed(j), new.allowed(i), new.allowed(j)):
        d = dict(zip(new.KEYS, full))
        assert any(all(d[k] == v for k, v in leaf['fix'].items()) for leaf in cert['leaves']), ('uncovered', d)
    live = [v for v in vals if v is not None]
    bound = 4 * (max(live) // 4)
    assert bound <= cert['target'], ('the leaves do not prove the stated bound', bound, cert['target'])
    return max(live), bound, len(vals)


CLAIMED = {992: 896, 1056: 944}    # the bounds on w stated in top11_rows.md


def check_file(cert):
    """The certificate file must hold exactly the two cells of the note, with the stated bounds."""
    assert set(cert) == {'992,5,0', '1056,5,0'}, ('certificate entries', sorted(cert))
    for t, b in CLAIMED.items():
        assert cert[f'{t},5,0']['target'] == b, ('claimed bound', t, cert[f'{t},5,0']['target'])


def matches(d, fix):
    return all(d[k] == v for k, v in fix.items())


def check_branches(t, plain):
    """Claim 4 of top11_rows.md. At t=992 every weight assignment with wt(q+M)!=0 lies in a plain leaf
    with a Farkas certificate, which uses the rows of r10lp.md only, so M=q. At t=1056 this holds for
    wt(q+M)=1024, and the assignments with wt(q+M)=512 lie in plain leaves with bound at most 652."""
    farkas = [fix for fix, v in plain if v is None]
    count = 0
    for full in product(new.allowed(5), new.allowed(0), new.allowed(5), new.allowed(0)):
        d = dict(zip(new.KEYS, full))
        if d['k0'] == 0:
            continue
        count += 1
        if t == 992 or d['k0'] == 1024:
            assert any(matches(d, fix) for fix in farkas), ('branch with q+M nonzero not refuted', t, d)
        else:
            assert d['k0'] == 512
            low = [fix for fix, v in plain if v is None or 4 * (v // 4) <= 652]
            assert any(matches(d, fix) for fix in low), ('branch above 652', t, d)
    assert count == 24
    return count


def expect_failure(label, fn):
    try:
        fn()
    except AssertionError as exc:
        print(f'  control passed (rejected): {label}: {str(exc)[:90]}')
        return
    raise SystemExit(f'NEGATIVE CONTROL FAILED: {label} was accepted')


def controls(cert):
    print('negative controls (each must be rejected):')
    key = '992,5,0'
    c = cert[key]
    split_leaf = next(l for l in c['leaves'] if 'I' in l)

    def drop_child():
        bad = json.loads(json.dumps(c))
        leaf = next(l for l in bad['leaves'] if 'I' in l and 'split' in l['I'])
        leaf['I'] = leaf['I']['low']          # the lower box is promoted to the root, so its rows weaken
        check_cell(key, bad)
    expect_failure('case I tree with one child removed', drop_child)

    def skip_weight():
        bad = json.loads(json.dumps(c))
        leaf = next(l for l in bad['leaves'] if 'I' in l and 'split' in l['I'])
        k, a, b = leaf['I']['split']
        nxt = min(d for d in D13 if d > b) if b < 1024 else None
        leaf['I']['split'] = [k, a, nxt] if nxt else [k, max(d for d in D13 if d < a), b]
        check_cell(key, bad)
    expect_failure('split that skips a Dickson weight', skip_weight)

    def wrong_zeta():
        check_cell(key, c, variant=1)
    expect_failure('rows built from f+u instead of f+u+qm', wrong_zeta)

    def no_case_rows():
        bad = json.loads(json.dumps(c))
        leaf = next(l for l in bad['leaves'] if 'II' in l)
        leaf['II']['mult'] = {t: v for t, v in leaf['II']['mult'].items() if not t.startswith("('II'")}
        check_cell(key, bad)
    expect_failure('case II leaf without its new rows', no_case_rows)

    def lower_floor():
        check_cell(key, c, floor=0)
    expect_failure('case II rows with floor 0 instead of 128', lower_floor)

    def claim_lower():
        bad = json.loads(json.dumps(c))
        bad['target'] -= 4
        check_cell(key, bad)
    expect_failure('claimed bound lowered by four', claim_lower)

    def missing_weight_leaf():
        bad = json.loads(json.dumps(c))
        bad['leaves'] = [l for l in bad['leaves'] if l is not None][1:]
        check_cell(key, bad)
    expect_failure('one weight leaf removed', missing_weight_leaf)

    def other_cell():
        check_cell('992,5,1', c)
    expect_failure('certificate used in the cell (5,1), caught by the cell guard', other_cell)

    def missing_entry():
        check_file({k: v for k, v in cert.items() if k != '1056,5,0'})
    expect_failure('certificate file without the entry for t=1056', missing_entry)

    def wrong_claim():
        bad = json.loads(json.dumps(cert))
        bad['1056,5,0']['target'] = 948
        check_file(bad)
    expect_failure('stated bound at t=1056 changed to 948', wrong_claim)

    def farkas_replaced():
        plain = []
        check_cell(key, c, plain_out=plain)
        i = next(n for n, (fix, v) in enumerate(plain) if v is None and fix.get('k0', 0) != 0)
        plain[i] = (plain[i][0], Fraction(600))
        check_branches(992, plain)
    expect_failure('M=q at t=992 with one Farkas leaf replaced by a bounded leaf', farkas_replaced)

    def corrupt_multiplier():
        bad = json.loads(json.dumps(c))
        leaf = next(l for l in bad['leaves'] if 'II' in l)
        t = max(leaf['II']['mult'], key=lambda s: leaf['II']['mult'][s])
        leaf['II']['mult'][t] //= 2
        check_cell(key, bad)
    expect_failure('largest multiplier of a case II leaf halved', corrupt_multiplier)
    _ = split_leaf


def main():
    t0 = time.time()
    cert = json.loads((HERE / 'top11.json').read_text())
    print('cell (5,0), cubic split of top11_rows.md')
    print('   t   leaves   largest leaf bound   bound on w   published (r10lp.md)')
    published = {992: 948, 1056: 984}
    check_file(cert)
    branches = {}
    for key in sorted(cert, key=lambda s: int(s.split(',')[0])):
        plain = []
        best, bound, n = check_cell(key, cert[key], plain_out=plain)
        t = int(key.split(',')[0])
        assert bound == cert[key]['target'] == CLAIMED[t], (bound, cert[key]['target'])
        branches[t] = check_branches(t, plain)
        print(f'{t:5d}   {n:6d}   {float(best):18.4f}   {bound:10d}   {published[t]:8d}')
    print(f'M=q at t=992: all {branches[992]} weight assignments with wt(q+M)!=0 refuted by Farkas leaves.',
          'At t=1056 those with wt(q+M)=1024 are refuted and those with wt(q+M)=512 are at most 652.')
    if '--no-controls' not in sys.argv:
        controls(cert)
    print(f'all certificates verified in exact arithmetic, time {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
