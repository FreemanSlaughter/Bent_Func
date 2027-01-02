"""Generator for nineup.json: solves the degree-nine linear programs of nineup.md and extracts exact
integer certificates from the optimal bases.  About ten seconds.

python3 nineup_gen.py           write nineup.json
python3 nineup_gen.py ablate    float optima with and without the two new odd-case rows
python3 nineup_gen.py evensign  float optima of the even case with the analogous signed rows (no gain)

Needs numpy, scipy, and highspy.  The verifier nineup_check.py needs none of them.
"""
from pathlib import Path
import json
import sys

import numpy as np

import nineup_check as chk
from r10lp_gen import solve, certify

HERE = Path(__file__).parent


def build(ctx, drop=()):
    S = chk.states(ctx[0])
    tags = [t for t in chk.all_tags(ctx[0]) if t[0] not in drop]
    A = np.array([[chk.row(t, s, ctx)[0] for s in S] for t in tags], dtype=np.int64)
    b = np.array([chk.row(t, S[0], ctx)[1] for t in tags], dtype=np.int64)
    c = np.array([chk.is_T(s) for s in S], dtype=np.int64)
    return tags, A, b, c


def main():
    cert = {}
    for ctx in chk.cases():
        tags, A, b, c = build(ctx)
        slack = [tags.index(('cnt', 1)), tags.index(('scnt', 1))]
        name, val, bound, den, im, how = certify(c, A, b, slack)
        assert name == 'Optimal' and abs(float(bound) - val) < 1e-6
        cert[chk.name(ctx)] = [den, {repr(tags[r]): k for r, k in sorted(im.items())}]
        assert chk.check(ctx, cert[chk.name(ctx)]) == bound
        print(chk.name(ctx), 'LP optimum', round(val, 4), 'exact', bound, 'method', how, flush=True)
    (HERE / 'nineup.json').write_text(json.dumps(cert, separators=(',', ':')))
    print('wrote nineup.json')


def ablate():
    print('odd case: k, floor, optimum without both rows, with lam only, with self only, with both')
    for ctx in chk.cases():
        if ctx[0] != 'odd':
            continue
        vals = []
        for drop in (('lam', 'self'), ('self',), ('lam',), ()):
            tags, A, b, c = build(ctx, drop)
            vals.append(solve(c, A, b)[1])
        print(ctx[2], ctx[1], *['%8.2f' % v for v in vals])


def evensign():
    """Even case with the sign of hat r as part of the spectral state (x, sigma, v), and the rows
    |sum sigma x (-1)^x| <= 64*2^k,  sum sigma x = 64 or -64,  |sum v (-1)^x| <= 36*2^k,  |sum v| <= 36.
    Floating point.  The optimum is compared with the program without signs."""
    print('p, k, optimum without signs, optimum with signs (both values of the sign of r(0))')
    for p, k in ((512, 1), (768, 2), (896, 3), (1024, 1), (1536, 1)):
        ctx = ('even', 80, p)
        tags, A, b, c = build(ctx)
        base = solve(c, A, b)[1]
        S = [st for st in chk.states('even') if st[0] == 'a']
        S += [('t', x, sg, v) for x in range(0, 65) for sg in (1, -1) for v in (0, 1, -1)]
        vals = []
        for r0 in (1, -1):
            rows, rhs = [], []
            for t in tags:
                rows.append([chk.row(t, st if st[0] == 'a' else ('s', st[1], st[2] * st[3]), ctx)[0] for st in S])
                rhs.append(chk.row(t, S[0], ctx)[1])
            sp = lambda f: [0 if st[0] == 'a' else f(st) for st in S]
            for sg in (1, -1):
                rows.append(sp(lambda st: sg * st[2] * st[1] * (1 - 2 * (st[1] % 2)))); rhs.append(64 << k)
                rows.append(sp(lambda st: sg * st[2] * st[1])); rhs.append(sg * 64 * r0)
                rows.append(sp(lambda st: sg * st[3] * (1 - 2 * (st[1] % 2)))); rhs.append(36 << k)
                rows.append(sp(lambda st: sg * st[3])); rhs.append(36)
            cc = np.array([chk.is_T(st) for st in S], dtype=np.int64)
            vals.append(solve(cc, np.array(rows, dtype=np.int64), np.array(rhs, dtype=np.int64))[1])
        print(p, k, '%.3f' % base, *['%.3f' % v for v in vals])


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'ablate':
        ablate()
    elif len(sys.argv) > 1 and sys.argv[1] == 'evensign':
        evensign()
    else:
        main()
