"""Exact verifier for the degree-nine upper bounds of nineup.md.

Run  python3 nineup_check.py             (needs nineup.json beside the script, standard library only)
     python3 nineup_check.py --selftest  (brute-force tests of the digit rule on cubics, negative controls)

Counting variables.  On the frequency side a state is a pair (Y0, rho) with Y0 even in [-8,8] and
rho = r*Y1 in {-7,-3,1,5,9}.  On the spectral side of the cubic sign r a state is (x, s), where
|hat r| = unit*x with unit 16 in the odd case (x odd) and 32 in the even case, and s = v*sign(hat r)
in {0,1,-1}.  There are 2048 positions on each side.
"""
from ast import literal_eval
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json
import random
import sys

NPOS = 2048


def chi(x):
    return 1 if x % 4 == 1 else -1


def states(case):
    out = [('a', y, rho) for y in range(-8, 9, 2) for rho in (-7, -3, 1, 5, 9)]
    xs = range(1, 128, 2) if case == 'odd' else range(0, 65)
    out += [('s', x, s) for x in xs for s in (0, 1, -1)]
    return out


def is_T(state):
    return int(state[0] == 'a' and state[1] % 4 != 0)


def row(tag, state, ctx):
    """Local coefficient and total upper bound.  ctx = (case, hmin, k or p)."""
    case, hmin, par = ctx
    unit = 16 if case == 'odd' else 32
    kind, sg = tag
    A = state[0] == 'a'
    if kind == 'cnt':
        return sg * int(A), sg * NPOS
    if kind == 'scnt':
        return sg * int(not A), sg * NPOS
    if kind == 'par':
        return (sg * (state[1] ** 2 + state[2] ** 2) if A else 0), sg * 2 ** 18
    if kind == 'm':
        return sg * (state[2] ** 2 if A else -128 * abs(state[2])), 0
    if kind == 'corr':
        return sg * (4 * state[2] if A else -unit * state[1] * state[2]), 0
    if kind == 's2':
        return (0 if A else sg * state[1] ** 2), sg * (2 ** 22 // unit ** 2)
    if kind == 'orig':
        assert sg == -1
        return -int(A and state[1] == 0), -1
    if kind == 'H':
        assert sg == -1
        return -int(A and state[2] in (5, -3)), -hmin
    if kind == 'lam':
        assert case == 'odd'
        return (0 if A else sg * state[2] * chi(state[1])), 36 << par
    if kind == 'self':
        assert case == 'odd'
        return (0 if A else sg * state[1] * chi(state[1])), 128 << par
    assert kind == 'p' and case == 'even'
    return (0 if A else sg * (state[1] % 2)), sg * par


def all_tags(case):
    tags = [(k, sg) for k in ('cnt', 'scnt', 'par', 'm', 'corr', 's2') for sg in (1, -1)]
    tags += [('orig', -1), ('H', -1)]
    if case == 'odd':
        tags += [(k, sg) for k in ('lam', 'self') for sg in (1, -1)]
    else:
        tags += [('p', 1), ('p', -1)]
    return tags


def check(ctx, proof):
    """Exact bound on w = wt T, or None when the case is contradictory."""
    scale, terms = proof
    assert type(scale) is int and scale >= 0
    weights = [(literal_eval(tag), mult) for tag, mult in terms.items()]
    assert all(type(v) is int and v > 0 for _, v in weights)
    limit = None
    for state in states(ctx[0]):
        a = b = 0
        for tag, mult in weights:
            v, w = row(tag, state, ctx)
            a += mult * v
            b += mult * w
        assert a >= scale * is_T(state), ('pointwise check failed', ctx, state)
        if limit is None:
            limit = b
        assert limit == b
    if scale == 0:
        assert limit < 0
        return None
    return Fraction(limit, scale)


def cases():
    out = [('odd', 68, 0)] + [('odd', 80, k) for k in range(1, 6)]
    out += [('even', 48, p) for p in (0, 1024, 2048)]
    out += [('even', 80, p) for p in (512, 768, 896, 960, 992, 1024, 1056, 1088, 1152, 1280, 1536)]
    return out


def name(ctx):
    return '%s-%d-%d' % ctx


# ---------------------------------------------------------------------------------------------
# Brute force on actual cubics.

def walsh(v):
    v = list(v)
    h = 1
    while h < len(v):
        for a in range(0, len(v), 2 * h):
            for b in range(a, a + h):
                v[b], v[b + h] = v[b] + v[b + h], v[b] - v[b + h]
        h *= 2
    return v


def anf(tt, n):
    a = list(tt)
    for i in range(n):
        for x in range(1 << n):
            if x >> i & 1:
                a[x] ^= a[x ^ (1 << i)]
    return a


def rank2(rows):
    d = {}
    for x in rows:
        while x:
            k = x.bit_length()
            if k not in d:
                d[k] = x
                break
            x ^= d[k]
    return len(d)


def cubic_test(rng, nmono, extra):
    """One random polynomial of degree three on eleven bits.  Returns (case, k)."""
    n = 11
    triples = rng.sample(list(combinations(range(n), 3)), nmono)
    lower = [c for d in (1, 2) for c in combinations(range(n), d) if rng.random() < extra]
    monos = [sum(1 << i for i in c) for c in triples + lower]
    q = [sum(1 for m in monos if x & m == m) % 2 for x in range(1 << n)]
    hat = walsh([1 - 2 * b for b in q])
    res = {h % 32 for h in hat}
    assert res in ({0}, {16}), res
    case = 'odd' if res == {16} else 'even'
    # third divided power of the cubic part and the dual two-form
    tmask = [sum(1 << i for i in c) for c in triples]
    polar = [0] * n
    for i, j in combinations(range(n), 2):
        rest = ((1 << n) - 1) ^ (1 << i) ^ (1 << j)
        inside = [m for m in tmask if m & rest == m]
        cnt = 0
        for a, b, c in combinations(inside, 3):
            if a | b | c == rest:
                cnt += 1
        if cnt % 2:
            polar[i] |= 1 << j
            polar[j] |= 1 << i
    k = rank2(polar) // 2
    if case == 'odd':
        xi = [((h - hat[0]) // 32) % 2 for h in hat]
    else:
        xi = [(h // 32) % 2 for h in hat]
    co = anf(xi, n)
    assert all(bin(x).count('1') <= 2 for x in range(1 << n) if co[x]), 'digit is not quadratic'
    for i, j in combinations(range(n), 2):
        assert co[(1 << i) | (1 << j)] == (polar[i] >> j & 1), 'polar form is not dual to the third divided power'
    sign = walsh([1 - 2 * b for b in xi])
    assert sum(abs(c) for c in sign) == 1 << (n + k)
    if case == 'odd':
        h = [c // 16 for c in hat]
        assert all(chi(c) == chi(h[0]) * (1 - 2 * b) for c, b in zip(h, xi))
        self_sum = sum(abs(c) * chi(abs(c)) for c in h)
        assert abs(self_sum) <= 128 << k
        assert sum(c * c for c in h) == 16384
        # the correlation row for an arbitrary v with values 0,1,-1: identity and bound by max |hat v|
        v = [rng.choice((0, 1, -1)) for _ in range(1 << n)]
        lam = sum(a * (1 - 2 * b) for a, b in zip(v, xi))
        hv = walsh(v)
        assert lam * (1 << n) == sum(a * b for a, b in zip(hv, sign))
        assert abs(lam) * (1 << n) <= max(abs(a) for a in hv) * (1 << (n + k))
        s = [a * (1 if c > 0 else -1) for a, c in zip(v, h)]
        assert lam == chi(h[0]) * sum(a * chi(abs(c)) for a, c in zip(s, h))
    else:
        assert sum((c // 32) ** 2 for c in hat) == 4096
    return case, k


def selftest(cert):
    rng = random.Random(7)
    seen = {}
    for nmono, extra, reps in ((3, 0.0, 4), (3, 0.3, 10), (4, 0.2, 20), (5, 0.3, 30), (6, 0.3, 30), (8, 0.3, 30),
                               (10, 0.4, 30), (12, 0.5, 30), (16, 0.5, 20), (40, 0.5, 10), (80, 0.5, 10)):
        for _ in range(reps):
            key = cubic_test(rng, nmono, extra)
            seen[key] = seen.get(key, 0) + 1
    print('digit rule, polar form, and both odd-case rows verified on', sum(seen.values()), 'cubics')
    print('cases met (case, k): count', dict(sorted(seen.items())))
    # No cubic in the odd case with vanishing third divided power (k=0) is known to me, so that case is
    # tested only through the common formulas.  Require several ranks in the odd case.
    assert len({k for c, k in seen if c == 'odd'}) >= 3 and len({k for c, k in seen if c == 'even'}) >= 3
    # negative controls
    failures = 0
    for ctx in (('odd', 68, 0), ('odd', 80, 2), ('even', 80, 512)):
        scale, terms = cert[name(ctx)]
        big = max(terms, key=terms.get)
        for bad in ([scale, {a: b for a, b in terms.items() if a != big}], [2 * scale, terms]):
            try:
                check(ctx, bad)
            except AssertionError:
                failures += 1
    # a certificate is not valid for a stronger claim: the k=0 multipliers with the k=1 bounds give a weaker value
    a = check(('odd', 68, 0), cert[name(('odd', 68, 0))])
    b = check(('odd', 68, 1), cert[name(('odd', 68, 0))])
    assert b > a
    assert failures == 6
    print('all 6 corrupted certificates were rejected')


if __name__ == '__main__':
    cert = json.loads(Path(__file__).with_name('nineup.json').read_text())
    if '--selftest' in sys.argv:
        selftest(cert)
        sys.exit(0)
    print('case  floor for wt H  invariant   exact LP bound   w at most')
    worst = 0
    for ctx in cases():
        v = check(ctx, cert[name(ctx)])
        w = 8 * (v // 8)
        if ctx == ('odd', 68, 0):
            # here w is 8 modulo 16
            while w % 16 != 8:
                w -= 8
        worst = max(worst, w)
        inv = ('k=%d' % ctx[2]) if ctx[0] == 'odd' else ('p=%d' % ctx[2])
        print('%-5s %3d  %-7s  %10.3f  %5d' % (ctx[0], ctx[1], inv, float(v), w))
    print('uniform bound', worst)
    assert worst == 1008
