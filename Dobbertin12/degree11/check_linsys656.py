"""The class system over F2 for the budget steps at 656 with b below 16.  See linsys656.md.
Needs NumPy 2+ and g++.

    python3 check_linsys656.py [WORKDIR]

The run selects the budget steps of finish656.md with the incidence tests of
check_finish656.py, keeps those with b below 16, and asserts that they are the four steps
listed in EXPECTED.  For each it joins the points along the radicals with binary sums of the
direction vectors, builds the linear system for the coefficients of C below degree five,
finds a set of forced pairs whose equations add up to 0=1, and verifies that set by direct
counting, independently of the elimination.  Known-answer controls cover the join, the
transform, R, and the solver in both outcomes.

check_finish656.py can call excluded(n, g, x, r, e) in place of J.period(n, g, x, r, e).
The working directory then needs the files gen*.in and c* written there by that run.
"""
import sys, os, json, random, subprocess, tempfile, itertools
from collections import Counter
from pathlib import Path

import numpy as np

import check_high656hi as H

HERE = Path(__file__).resolve().parent
Y = np.arange(2048)
LOW = np.array([m for m in range(2048) if m.bit_count() <= 4])      # the 562 unknowns
PAIRS = [(i, j) for i in range(8) for j in range(i)]                # bit order of a polar
EXPECTED = [('t3', 36292490493952, 0, 688), ('t3', 36292490493952, 2, 681),
            ('t3', 36292490493952, 5, 674), ('t3', 36292624711680, 0, 688)]
FLAT = [1, 2, 8, 128, 1028]          # the linear five-flat of the certificate, see linsys656.md


def parity(v):
    return np.bitwise_count(v).astype(np.int64) % 2


def sections(a, b, c):
    """Section labels of the cut with normals a, b, c, and its direction basis.  The basis is
    the greedy one of check_high656hi.prepare, in which the polars are written."""
    h = parity(Y & a) + 2 * parity(Y & b) + 4 * parity(Y & c)
    u, span = [], {0}
    for y in np.flatnonzero(h == 0).tolist():
        if y not in span:
            u.append(y)
            span |= {s ^ y for s in span}
    assert len(u) == 8 and len(span) == 256
    return h, u


def radical(p):
    """The radical of the alternating form with polar mask p, as codes on the basis."""
    rows = [0] * 8
    for k, (i, j) in enumerate(PAIRS):
        if p >> k & 1:
            rows[i] ^= 1 << j
            rows[j] ^= 1 << i
    return [c for c in range(256) if all((row & c).bit_count() % 2 == 0 for row in rows)]


def translation(u, c):
    """The vector of F2^11 with coordinates c on the basis u: a binary sum."""
    z = 0
    for k, v in enumerate(u):
        if c >> k & 1:
            z ^= v
    return z


def monomials(n, g):
    """The monomials of q: those of T from gen{n}.in and the pairs of the quadratic mask g."""
    d, k, *a = map(int, Path('gen' + n + '.in').read_text().split())
    M = set(a[:k])
    M ^= {(1 << int(i)) | (1 << int(j)) for z, (i, j) in enumerate(zip(*np.tril_indices(11, -1))) if g >> z & 1}
    return M


def residue(M):
    """R on all points, pointwise: if s monomials of q are one at y then R(y) = C(s,2) mod 2.
    Also its algebraic normal form, symbolically: the monomials s|t of odd multiplicity over
    the unordered pairs of distinct monomials s, t of q."""
    s = sum(((Y & m) == m).astype(np.int64) for m in M)
    values = (s * (s - 1) // 2) % 2
    odd = Counter(a | b for a, b in itertools.combinations(sorted(M), 2))
    rho = {m for m, v in odd.items() if v % 2}
    return values, rho


def mobius(f):
    """Algebraic normal form of a 0/1 word on eleven bits.  The transform is an involution."""
    a = np.asarray(f, np.int64) & 1
    for i in range(11):
        m = (Y >> i & 1) == 1
        a[m] ^= a[Y[m] ^ (1 << i)]
    return a


def tight(x, r, cap):
    """The cuts whose rank-six sections are rigid at this cap, or None if the cost of some
    cut with all ranks at most six exceeds the cap."""
    six = (r == 3).sum(1)
    t0 = 96 * six + 48 * (r == 2).sum(1)
    plain = r.max(1) <= 3
    if (t0[plain] > cap).any():
        return None
    return np.flatnonzero(plain & (six > 0) & (cap - t0 < 36))


def forced_pairs(cuts, x, use, integer=False):
    """For each section of rank six on the cuts in use, each point y and each nonzero radical
    code c: the pair of y and y+z(c), as (smaller, larger).  With integer=True the direction
    vectors are added as integers along the two least codes, as check_high640.join did before
    January 2027.  That variant is kept only to show its effect."""
    out = set()
    for j in use:
        h, u = sections(*cuts[j][:3])
        for l in range(8):
            rad = radical(int(x[j][l]))
            if len(rad) != 4:
                continue
            v = np.flatnonzero(h == l)
            for c in (rad[1:3] if integer else rad[1:]):
                if integer:
                    z = sum(y for k, y in enumerate(u) if c >> k & 1)
                    assert 0 < z < 2048
                else:
                    z = translation(u, c)
                    assert z and h[z] == 0                  # a nonzero direction of the cut
                out.update(zip(np.minimum(v, v ^ z).tolist(), np.maximum(v, v ^ z).tolist()))
    return out


def classes(pairs):
    """Connected components by union and find.  Returns the least point of each class, and
    the pairs that joined two classes, a spanning forest."""
    up = list(range(2048))

    def root(y):
        while up[y] != y:
            up[y] = up[up[y]]
            y = up[y]
        return y
    forest = []
    for y, z in sorted(pairs):
        a, b = root(y), root(z)
        if a != b:
            up[max(a, b)] = min(a, b)
            forest.append((y, z))
    lab = np.array([root(y) for y in range(2048)])
    least = np.full(2048, 2048)
    np.minimum.at(least, lab, Y)
    return least[lab], forest


def classes_again(pairs):
    """The same components by propagating least labels, a second algorithm."""
    p = np.array(sorted(pairs)).reshape(-1, 2)
    A = Y.copy()
    while True:
        B = A.copy()
        np.minimum.at(B, p[:, 0], A[p[:, 1]])
        np.minimum.at(B, p[:, 1], A[p[:, 0]])
        B = B[B]
        if np.array_equal(A, B):
            return A
        A = B


LOWMASK = None


def lowmask():
    """For each point y, the set of unknowns (monomials of degree at most four below y)."""
    global LOWMASK
    if LOWMASK is None:
        inc = ((Y[:, None] & LOW[None, :]) == LOW[None, :])
        LOWMASK = [int(''.join('1' if b else '0' for b in row[::-1]), 2) for row in inc]
    return LOWMASK


def system(pairs, rho):
    """One equation for each pair (y, y'): the unknowns below y and below y' on the left, and
    on the right the part of R of degree at least five at y plus its value at y'."""
    hi = np.zeros(2048, np.int64)
    hi[[m for m in rho if m.bit_count() >= 5]] = 1
    hval = mobius(hi)
    L = lowmask()
    return [L[y] ^ L[z] for y, z in pairs], [int(hval[y] ^ hval[z]) for y, z in pairs]


def eliminate(rows, rhs):
    """Gaussian elimination over F2 with the combination of original equations tracked.
    Returns ('inconsistent', indices of the first combination of equations found to read 0=1,
    rank) or ('consistent', values of the unknowns, rank), where rank is that of the left sides."""
    piv = {}
    found = None
    for i, (v, b) in enumerate(zip(rows, rhs)):
        comb = 1 << i
        while v:
            t = v.bit_length() - 1
            if t not in piv:
                piv[t] = (v, b, comb)
                break
            pv, pb, pc = piv[t]
            v, b, comb = v ^ pv, b ^ pb, comb ^ pc
        if not v and b and found is None:
            found = [k for k in range(len(rows)) if comb >> k & 1]
    if found is not None:
        return 'inconsistent', found, len(piv)
    sol = 0
    for t in sorted(piv):
        pv, pb, pc = piv[t]
        if pb ^ ((pv ^ 1 << t) & sol).bit_count() % 2:
            sol |= 1 << t
    return 'consistent', sol, len(piv)


def verify_certificate(S, pairs, rho, values):
    """Direct check, without the elimination, that the equations of the forced pairs in S
    add up to 0=1.  With w the sum of the indicators of their end points: every monomial
    of degree at most four lies below an even number of points of w, so the left sides
    cancel, and the monomials of degree at least five of R lie below an odd number of
    points of w in total, so the right sides add up to one.  Also <w,R>=1 pointwise."""
    assert S and all(p in pairs for p in S)
    w = np.zeros(2048, np.int64)
    for y, z in S:
        w[y] ^= 1
        w[z] ^= 1
    pts = np.flatnonzero(w)
    below = lambda m: int(((pts & m) == m).sum())
    assert all(below(int(m)) % 2 == 0 for m in LOW)
    assert sum(below(m) for m in rho if m.bit_count() >= 5) % 2 == 1
    assert int(values[pts].sum()) % 2 == 1
    return w


def examine(n, g, x, r, cap):
    """The class test of linsys656.md for one budget step with b below 16."""
    cuts = np.loadtxt('c' + n, int, ndmin=2)
    use = tight(x, r, cap)
    if use is None:
        return {'excluded': True, 'by': 'cost'}
    if not len(use):
        return {'excluded': False, 'by': None}
    # The polars of all cuts are those of q on the sections, in the basis used here, at every
    # point of the section, and their ranks are those used above.
    M = monomials(n, g)
    q = sum(((Y & m) == m).astype(np.int64) for m in M) % 2
    assert len(cuts) == len(x) == len(r)
    for j in range(len(cuts)):
        h, u = sections(*cuts[j][:3])
        for l in range(8):
            v = np.flatnonzero(h == l)
            for k, (a, b) in enumerate(PAIRS):
                d2 = q[v] ^ q[v ^ u[a]] ^ q[v ^ u[b]] ^ q[v ^ u[a] ^ u[b]]
                assert (d2 == (int(x[j][l]) >> k & 1)).all()
            assert len(radical(int(x[j][l]))) == 1 << (8 - 2 * int(r[j][l]))
    pairs = forced_pairs(cuts, x, use)
    differ = 0                          # radical codes whose integer and binary sums differ
    for j in use:
        h, u = sections(*cuts[j][:3])
        for l in range(8):
            rad = radical(int(x[j][l]))
            if len(rad) == 4:
                differ += sum(sum(y for k, y in enumerate(u) if c >> k & 1) != translation(u, c) for c in rad[1:])
    lab, forest = classes(pairs)
    assert np.array_equal(lab, classes_again(pairs))
    values, rho = residue(M)
    assert set(np.flatnonzero(mobius(values)).tolist()) == rho
    assert max(m.bit_count() for m in rho) >= 5
    rows, rhs = system(forest, rho)
    kind, res, rank = eliminate(rows, rhs)
    out = {'by': 'classes', 'cuts': len(use), 'sections': int((r[use] == 3).sum()), 'pairs': len(pairs),
           't0': sorted(set((96 * (r[use] == 3).sum(1) + 48 * (r[use] == 2).sum(1)).tolist())), 'differ': differ,
           'classes': len(set(lab.tolist())), 'equations': len(rows), 'rank': rank,
           'periods': sum(bool(np.array_equal(lab, lab[Y ^ t])) for t in range(1, 2048))}
    out['excluded'] = kind == 'inconsistent'
    if kind == 'inconsistent':
        S = [forest[k] for k in res]
        w = verify_certificate(S, pairs, rho, values)
        out.update(certificate=S, w=w, weight=int(w.sum()),
                   degree=max(int(m).bit_count() for m in np.flatnonzero(mobius(w))))
    else:
        out['solution'] = res
    out['lab'], out['forest'], out['pairs_set'], out['rho'] = lab, forest, pairs, rho
    return out


def check_flat(info, values):
    """The certificate of linsys656.md, checked by counting: the span A of FLAT has 32 points,
    meets every class in an even number of points, and R has odd weight on A.  Also A is the
    certificate found by the elimination."""
    A = {0}
    for v in FLAT:
        A |= {a ^ v for a in A}
    A = np.array(sorted(A))
    assert len(A) == 32
    meet = Counter(info['lab'][A].tolist())
    assert all(k % 2 == 0 for k in meet.values())
    assert int(values[A].sum()) % 2 == 1
    assert np.array_equal(np.flatnonzero(info['w']), A)
    return sorted(meet.values()), int(values[A].sum())


def old_periods(n, g, x, r, cap):
    """The classes with integer sums, as formed before January 2027, their periods, and the
    periods along which the derivative of R has degree at least four, as the period test used."""
    cuts = np.loadtxt('c' + n, int, ndmin=2)
    lab = classes(forced_pairs(cuts, x, tight(x, r, cap), integer=True))[0]
    values = residue(monomials(n, g))[0]
    per = [t for t in range(1, 2048) if np.array_equal(lab, lab[Y ^ t])]
    good = [t for t in per if max(int(m).bit_count() for m in np.flatnonzero(mobius(values ^ values[Y ^ t]))) >= 4]
    return len(set(lab.tolist())), len(per), len(good)


def excluded(n, g, x, r, cap):
    """Drop-in replacement for check_joint656hi.period: True if the step with b below 16 and
    this cap on e is excluded by the cost of a cut or by the class system."""
    return examine(n, g, x, r, cap)['excluded']


def consistent_control(info, rng):
    """Known answer on the forced pairs of a real step: plant R with high part that of a word
    constant on the classes.  The system must be consistent, its solution must satisfy every
    forced pair, and the certificate of the real step must add up to 0 on the planted side."""
    lab, forest, pairs = info['lab'], info['forest'], info['pairs_set']
    value = {c: rng.getrandbits(1) for c in set(lab.tolist())}
    C0 = np.array([value[c] for c in lab.tolist()])
    coef = mobius(C0)
    rho = set(np.flatnonzero(coef).tolist())
    assert max(m.bit_count() for m in rho) >= 5
    kind, sol, rank = eliminate(*system(forest, rho))
    assert kind == 'consistent' and rank == info['rank']
    hi = np.where(np.bitwise_count(Y) >= 5, coef, 0)
    star = mobius(hi)
    L = lowmask()
    star = star ^ np.array([(L[y] & sol).bit_count() % 2 for y in range(2048)])
    p = np.array(sorted(pairs))
    assert (star[p[:, 0]] == star[p[:, 1]]).all()
    if 'certificate' in info:
        rows, rhs = system(info['certificate'], rho)
        assert sum(rhs) % 2 == 0


def controls(rng):
    # The transform, from the definition.
    for _ in range(20):
        mons = rng.sample(range(2048), 12)
        f = sum(((Y & m) == m).astype(np.int64) for m in mons) % 2
        assert np.flatnonzero(mobius(f)).tolist() == sorted(mons)
    # R pointwise and symbolically, on random monomial sets.
    for _ in range(5):
        M = set(rng.sample(range(2048), 9))
        values, rho = residue(M)
        direct = sum(((Y & (a | b)) == (a | b)).astype(np.int64) for a, b in itertools.combinations(M, 2)) % 2
        assert np.array_equal(values, direct) and set(np.flatnonzero(mobius(values)).tolist()) == rho
    # The solver on small systems with known answers.
    assert eliminate([0b011, 0b110, 0b101], [1, 1, 1])[:2] == ('inconsistent', [0, 1, 2])
    kind, sol, rank = eliminate([0b011, 0b110, 0b101], [1, 1, 0])
    assert kind == 'consistent' and rank == 2
    assert all((v & sol).bit_count() % 2 == b for v, b in zip([0b011, 0b110, 0b101], [1, 1, 0]))
    # The join on a cut whose first two basis vectors overlap.  Normals x0+x1+x2, x8, x9 give
    # the basis 3,5,8,16,32,64,128,1024 of section 0.  The polar with pairs (3,0),(3,1),(5,4),
    # (7,6) has radical codes 3,4,7, that is, the directions 3+5=6, 8, and 3+5+8=14 as binary
    # sums.  The integer sums along the two least codes, as formed before, are 8 and 8.
    cuts = np.array([[7, 256, 512, 0]])
    p = sum(1 << k for k, ij in enumerate(PAIRS) if ij in {(3, 0), (3, 1), (5, 4), (7, 6)})
    assert radical(p) == [0, 3, 4, 7]
    h, u = sections(7, 256, 512)
    assert u == [3, 5, 8, 16, 32, 64, 128, 1024] and [translation(u, c) for c in (3, 4, 7)] == [6, 8, 14]
    x = np.array([[p] + [0] * 7])
    pairs = forced_pairs(cuts, x, [0])
    lab, forest = classes(pairs)
    v = np.flatnonzero(h == 0)
    assert all((lab[v] == lab[v ^ t]).all() for t in (6, 8, 14)) and len(set(lab.tolist())) == 2048 - 256 + 64
    bad = classes(forced_pairs(cuts, x, [0], integer=True))[0]
    assert not (bad[v] == bad[v ^ 6]).all() and (bad[v] == bad[v ^ 8]).all() and len(set(bad.tolist())) == 2048 - 128
    from check_last624e import rad                # the radical used by check_high640.join
    for _ in range(300):
        q = rng.getrandbits(28)
        assert tuple(radical(q)[1:]) == rad(q)
    # Known answers for the system on these forced pairs.  The word w, the indicator of
    # y0=y1=y2=y8=y9=0, is the sum of the forced pairs (y, y+8) with y3=0 there, and has
    # degree five.  The monomial y3y4y5y6y7y10 lies below exactly one point of w, so R equal
    # to that monomial gives an inconsistent system.  A planted word constant on the classes
    # gives a consistent one.
    m = sum(1 << i for i in (3, 4, 5, 6, 7, 10))
    values = ((Y & m) == m).astype(np.int64)
    flat = [y for y in range(2048) if not y & (1 | 2 | 4 | 8 | 256 | 512)]
    verify_certificate([(y, y ^ 8) for y in flat], pairs, {m}, values)
    kind, S, rank = eliminate(*system(forest, {m}))
    assert kind == 'inconsistent'
    S = [forest[k] for k in S]
    verify_certificate(S, pairs, {m}, values)
    consistent_control({'lab': lab, 'forest': forest, 'pairs_set': pairs, 'rank': rank, 'certificate': S}, rng)
    # A certificate that is not a combination of forced pairs, or whose right sides add up to
    # zero, is rejected.
    for T, rho in (([(0, 1)], {m}), (S, {m | 1})):
        try:
            verify_certificate(T, pairs, rho, ((Y & min(rho)) == min(rho)).astype(np.int64))
        except AssertionError:
            continue
        raise AssertionError('an invalid certificate was accepted')
    print("controls: transform, R, solver, join with overlapping basis vectors, and both known answers agree", flush=True)


def selected_steps():
    """The budget steps of finish656.md with b below 16 that the incidence tests leave, as in
    check_finish656.run, with the data of their masks."""
    import check_finish656 as F        # imported here, since check_finish656 may import this module
    stored = json.loads((HERE / 'finish656.json').read_text())
    out = []
    total = Counter()
    for n, t in H.cls.models():
        if n == 'b0':
            continue
        d = len(t).bit_length() - 1
        terms = H.anf(t)
        with open('gen' + n + '.in', 'w') as f:
            print(d, len(terms), *terms, file=f)
        with open('gen' + n + '.in') as src, open('c' + n, 'w') as dst:
            subprocess.run(['./cuts'], stdin=src, stdout=dst, stderr=subprocess.PIPE, check=True)
        d, A, get, top = H.prepare(n)
        masks = H.masks(n, d)
        pool = H.Pool(A, stored[n])
        inc = A.sum(0).max()
        for line in H.LEFT.read_text().splitlines():
            name, s, *ends = line.split()
            if name != n:
                continue
            g = int(s)
            x = get(g)
            r = H.sj.ranks(x)
            slopes = H.slopes(d, g, top, masks)
            groups = [tuple(map(int, v.split(':'))) for v in ends]
            for b, e, y in F.recover(n, g, x, r, slopes, groups):
                total['steps'] += 1
                if y.max() > b or y.sum() > b * inc or pool.certified(b, y):
                    total['incidence'] += 1
                elif b < 16:
                    out.append((n, g, b, e, x, r))
    return out, total


def main(work):
    os.chdir(work)
    if not Path('cuts').exists():
        subprocess.run(['g++', '-std=c++17', '-O3', str(HERE / 'cuts656hi.cpp'), '-o', 'cuts'], check=True)
    rng = random.Random(656)
    controls(rng)
    steps, total = selected_steps()
    print("budget steps", total['steps'], "left by the incidence tests", total['steps'] - total['incidence'],
          "with b below 16", len(steps), flush=True)
    assert total['steps'] == 9269 and [s[:4] for s in steps] == EXPECTED
    for n, g, b, e, x, r in steps:
        info = examine(n, g, x, r, e)
        assert info['excluded'] and info['by'] == 'classes'
        old = old_periods(n, g, x, r, e)
        meet, weight = check_flat(info, residue(monomials(n, g))[0])
        print(n, g, "step %d:%d" % (b, e), "tight cuts", info['cuts'], "with t0", info['t0'], "rank-six sections", info['sections'],
              "forced pairs", info['pairs'], "classes", info['classes'], "periods", info['periods'],
              "equations", info['equations'], "unknowns", len(LOW), "rank", info['rank'],
              "certificate: pairs", len(info['certificate']), "points", info['weight'], "degree", info['degree'], flush=True)
        print("   the certificate is the span of", FLAT, "which meets", len(meet), "classes in", meet,
              "points, and R has", weight, "points on it", flush=True)
        print("   radical codes whose integer and binary sums differ", info['differ'], "of", 3 * info['sections'],
              "| with integer sums, as first written: classes", old[0], "periods", old[1],
              "with derivative of degree at least four", old[2], flush=True)
        consistent_control(info, rng)
    print("planted words constant on the classes give consistent systems for all", len(steps), "steps")
    print("All four budget steps are excluded by the class system.")


if __name__ == '__main__':
    assert __debug__
    if len(sys.argv) > 1:
        main(sys.argv[1])
    else:
        with tempfile.TemporaryDirectory() as tmp:
            main(tmp)
