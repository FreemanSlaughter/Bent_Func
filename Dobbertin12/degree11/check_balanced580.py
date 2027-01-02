"""Integer checks for balanced T at auxiliary weight 580. See balanced580.md.

    python3 check_balanced580.py             verify the stored multipliers and the section identities
    python3 check_balanced580.py configurations       print the stored configurations of class B
    python3 check_balanced580.py generate FILE        recompute the multipliers (needs SciPy, not needed
                                                      to verify). FILE is the output of check_sections580 B
"""
import json
import sys
from itertools import product
from pathlib import Path

import numpy as np

from check_bal10 import arrays, definitions, verify
from check_sparse16 import mob

X = np.arange(1024)
STORE = Path(__file__).with_name('balanced580.json')


def cnt(v):
    return np.bitwise_count(v).astype(int)


def setup(cls):
    """Ten-bit words of the class: B, r, d, E of the balanced proof, labels, and the bound for d."""
    if cls == 'A':
        B, r, d, E = definitions(464)
        e = (X & 1) | ((1 ^ cnt(X & 62)) & 1) << 1        # (x1, 1+x2+...+x6)
        gmax = 6144
    elif cls == '572':                                    # the archived class, for regression only
        B, r, d, E = definitions(464)
        e = (X & 1) | ((1 ^ cnt(X & 14)) & 1) << 1        # (x1, 1+x2+x3+x4)
        gmax = 6144
    else:
        B, r, d, E = definitions(520)
        e = ((1 ^ X ^ (X >> 1)) & 1) | ((1 ^ X ^ (X >> 2)) & 1) << 1      # (1+x1+x2, 1+x1+x3)
        gmax = 7168
    return B, r, d, E, e, gmax


def walsh(a):
    a = np.array(a, dtype=np.int64)
    h = 1
    while h < len(a):
        a = a.reshape(-1, 2, h)
        a = np.stack((a[:, 0]+a[:, 1], a[:, 0]-a[:, 1]), axis=1).reshape(-1)
        h *= 2
    return a


def hypotheses(cls):
    """The facts about the class that the four-section reduction uses."""
    B, r, d, E, e, gmax = setup(cls)
    L = (e == 3).astype(int)
    # The class is the one of vary580.md.
    from check_vary580 import integer_model
    m, B2 = integer_model(232 if cls == 'A' else 260, 1)
    assert np.array_equal(B, B2) and np.array_equal(r, 1-2*(m % 2)) and np.array_equal(d, 2*m-3)
    assert (B.sum(), (B ^ L).sum(), L.sum()) == ((232, 348, 256) if cls == 'A' else (260, 320, 256))
    # Normalized absolute spectral sum of d.
    assert np.abs(walsh(d)).sum() == gmax
    q0 = (r < 0).astype(int)
    unit = 1 << np.arange(10)
    def polar(f):
        return np.array([[int(f[0] ^ f[a] ^ f[b] ^ f[a ^ b]) if a != b else 0 for b in unit] for a in unit])
    Q, P = polar(q0), polar(L)
    # The labels are two independent affine words and L is their product.
    n = []
    for k in (0, 1):
        f = e >> k & 1
        lin = sum(int(f[0] ^ f[a]) << i for i, a in enumerate(unit))
        assert np.array_equal(f, int(f[0]) ^ (cnt(X & lin) & 1))
        n.append(lin)
    assert n[0] != n[1] and np.array_equal(L, (e & 1)*(e >> 1))
    # Radical of Q+P, by brute force. The two normals restrict to a basis of its dual.
    S = (Q+P) % 2
    rad = [v for v in range(1, 1024)
           if not ((S @ np.array([v >> i & 1 for i in range(10)])) % 2).any()]
    assert len(rad) == 3
    vals = {(int(v & n[0]).bit_count() % 2, int(v & n[1]).bit_count() % 2) for v in rad}
    assert vals == {(0, 1), (1, 0), (1, 1)}
    # Q is nonsingular on the common direction of the four sections.
    V = [v for v in range(1024) if int(v & n[0]).bit_count() % 2 == 0 and int(v & n[1]).bit_count() % 2 == 0]
    assert len(V) == 256
    Vn = np.array(V)
    assert not any(all(q0[0] ^ q0[a] ^ q0[b] ^ q0[a ^ b] == 0 for b in V) for a in V[1:])
    sizes = [int(B[e == k].sum()) for k in range(4)]
    assert sizes == ([46, 70, 46, 70] if cls == 'A' else [54, 54, 54, 98])
    print('Class', cls, 'hypotheses verified, section weights of B', sizes,
          'values of G', sorted(set((r*d).tolist())))


def model(cls, t):
    """Local states and rows of the four-section comparison, with M the indicator of label t."""
    B0, r, d, E, lab, gmax = setup(cls)
    st = []
    names = []
    for e in range(4):
        M = int(e == t)
        for A in (0, 1):
            for a, i in product(range(-18, 19, 4), range(-16, 17, 4)):
                if (a-2+4*(A ^ M)) % 8 or (i-4*A) % 8:
                    continue
                u, v = a-i, a+i
                P = ((v-2+4*M)//8) % 2
                st.append(dict(e=e, vv=((v-2+4*M)//16) % 2, pi=((a-2+4*(A ^ M))//8) % 2, D=A, P=P, DP=A ^ P,
                               u=u, v=v, s=u*u, b=v*v, origin=int(i == 0)))
        L = int(e == 3)
        for B, G in sorted(set(zip(B0[lab == e].tolist(), (r*d)[lab == e].tolist()))):
            names.append((e, B, G))
            for a, b in product(range(-15+4*B, 18, 8), range(-15+4*(L ^ B), 18, 8)):
                c, l = a+b, a-b
                P = ((l-4*L)//8) % 2
                V = (a-G)//8 % 2
                st.append(dict(Z=1, e=e, D=B, G=G, V=V, dtest=G*c, P=P, DP=B ^ P, c=c, l=l,
                               s=c*c, b=l*l, os=c*c))
    y = arrays(st)
    rows = []

    def add(a, b):
        rows.append((a, int(b)))

    def eq(a, b):
        add(a, b)
        add(-a, -b)
    eq(y['s'], 1024**2)
    eq(y['b'], 1024**2)
    for s in (-1, 1):
        add(s*y['v'], 1024)
        add(y['c']+s*y['u'], 32768)
        add(s*32*y['u']+y['os'], 1024**2)
    add(32*y['c']-y['os'], 0)
    add(-y['origin'], -1)
    for e in range(4):
        for n in (0, 1):
            sel = (y['e'] == e) & (y['Z'] == n)
            eq(sel.astype(int), 256)
            for w in ('D', 'DP'):
                add(-y[w]*sel, -46)
                add(y[w]*sel, 210)
    for i in range(4):
        ch = (-1)**(((y['e'] & 1)*(i & 1)+(y['e'] >> 1)*(i >> 1)) % 2)
        for j in (-1, 1):
            add(j*ch*y['v'], 1024)
            add(j*ch*(1-2*(y['e'] == 3))*y['v'], 2048)
    for e, B, G in names:
        eq(y['Z']*(y['e'] == e)*(y['D'] == B)*(y['G'] == G),
           np.count_nonzero((lab == e) & (B0 == B) & (r*d == G)))
    for sg in (-1, 1):
        add(sg*y['dtest'], gmax)
    return y, rows


def patterns(cls):
    """Counts of ones of L(q0+affine) at each value of G, over the 2048 affine words."""
    B, r, d, E, lab, gmax = setup(cls)
    G = r*d
    values = sorted(set(G.tolist()))
    out = {}
    for i in range(2048):
        h = (r < 0) ^ (cnt(i & X) % 2) ^ (i >> 10)
        key = tuple(int(np.sum(h*((lab == 3) & (G == g)))) for g in values)
        out.setdefault(key, []).append(i)
    return values, out


def trials(cls, t):
    """Yield (name, problem, strict upper bound) in a fixed order."""
    y, R = model(cls, t)
    g = y['Z']
    gmax = setup(cls)[5]

    def problem(o, rows=None):
        return (list(R) if rows is None else rows), o, g, [1024, 1024]
    P = y['P']*(1-g)
    H0 = y['P']*g
    S = (y['e'] == 3)*1
    H = H0*(1-S)
    D = y['D']*(1-g)
    N = y['vv']
    pi = y['pi']
    V = y['V']
    yield 'P', problem(P), 128
    R.append((P, 0))
    yield 'H outside', problem(H), 128
    R.append((H, 0))
    yield 'N', problem(N), 64
    R.append((N, 0))
    yield 'V outside', problem(V*(1-S)), 90
    for s in (-1, 1):
        R.append((s*y['l']*y['G'], gmax))
        for a in ('c', 'l'):
            R.append((s*(1-2*H0)*S*y[a], 1024))
    values, cs = patterns(cls)
    last = [k for k in cs if SPECIAL[cls] in cs[k]][0]
    for key in sorted(cs):
        rr = list(R)
        for f, v in zip(values, key):
            u = H0*(y['G'] == f)
            rr.extend([(u, v), (-u, -v)])
        pos, zero = rr+[(-V, -64)], rr+[(V, 0)]
        if cls != 'B':
            yield str(key)+' V positive pi', problem(pi, pos), 10
            if key != last:
                yield str(key)+' V zero pi', problem(pi, zero), 10
            else:
                yield str(key)+' V zero pi', problem(pi, zero), 22
                yield str(key)+' V zero joint', problem(22*pi-D, zero), 0
            continue
        yield str(key)+' V positive pi', problem(pi, pos), 12
        if key != last:
            yield str(key)+' V zero pi', problem(pi, zero), 4
            if t == 3:
                yield str(key)+' V positive joint', problem(22*pi-D, pos), -160
            continue
        yield str(key)+' V zero pi', problem(pi, zero), 22
        yield str(key)+' V zero joint', problem(22*pi-D, zero), 0
        if t != 3:
            continue
        # The light configurations, all with M on label 3.
        B0, r, d, E, lab, gmax = setup(cls)
        for k, (label, Dw, pw, floors, weights) in enumerate(configurations()):
            assert label == 3
            extra = []
            for e in range(4):
                for dd in (0, 1):
                    for pp in (0, 1):
                        sel = (1-g)*(y['e'] == e)*(y['D'] == dd)*(y['pi'] == pp)
                        n = int(np.sum((lab == e) & (Dw == dd) & (pw == pp)))
                        extra.extend([(sel, n), (-sel, -n)])
            side_v, side_u = sides(Dw ^ (lab == t), r)
            sg = (1-2*(y['D'] ^ (y['e'] == t)))*(1-g)
            tests = []
            for i in range(4):
                ch = (-1)**(((y['e'] & 1)*(i & 1)+(y['e'] >> 1)*(i >> 1)) % 2)
                for sgn in (-1, 1):
                    tests.append((sgn*ch*sg*y['v'], side_v))
                    for a in range(13):
                        tests.append((4*sgn*ch*sg*y['u']+a*y['c'], side_u[a]))
            if weights == [62]*4:
                yield f'configuration {k} V positive', problem(0*pi, pos+extra+tests), 0
                digit = g*(((1-2*H0)*y['l']-4*S)//16 % 2)
                yield f'configuration {k} V zero odd digit', problem(digit, zero+extra), 128
            elif weights == [90]*4:
                yield f'configuration {k} V zero', problem(0*pi, zero+extra+tests), 0
            else:
                assert weights == [58]*4 and floors == [3]*4


def sides(word, r):
    """Right sides of the tests with the fixed sign (-1)^word, as in cells532.md."""
    sign = 1-2*word
    spec = np.abs(walsh(sign))
    spec2 = np.abs(walsh(sign*r))
    return int(spec.sum()), [int(np.maximum(4*spec2, 32*a).sum()) for a in range(13)]


SPECIAL = {'A': 0, '572': 0, 'B': 1025}       # an affine word a with H0=L(q0+a) in the last pattern


LINES = []


def configurations():
    """Light configurations of class B as printed by check_sections580.cpp and stored with the
    multipliers: label of M, the word D, the word pi, floors, and section weights of D."""
    out = []
    for line in LINES:
        w = line.split()
        assert w[0] == 'config' and w[1] == 'M' and w[3] == 'floors' and w[8] == 'weights'
        D = np.array([(int(w[14][i//4], 16) >> (i % 4)) & 1 for i in range(1024)])
        pw = np.zeros(1024, dtype=np.int64)
        pw[list(map(int, w[16:]))] = 1
        out.append((int(w[2]), D, pw, list(map(int, w[4:8])), list(map(int, w[9:13]))))
    return out


def multipliers(data, limit):
    """Dual multipliers from HiGHS, rounded to integers. Used only to produce the stored file."""
    from scipy.optimize import linprog
    rows, obj, grp, sz = data
    n = len(obj)
    A = np.array([np.asarray(a, dtype=float) for a, _ in rows])
    b = np.array([float(v) for _, v in rows])
    G = np.zeros((len(sz), n))
    for j in range(len(sz)):
        G[j, np.asarray(grp) == j] = 1
    res = linprog(-np.asarray(obj, dtype=float), A_ub=A, b_ub=b, A_eq=G, b_eq=np.array(sz, dtype=float),
                  bounds=(0, None), method='highs')
    if res.status == 0:
        lam = -res.ineqlin.marginals
    else:
        # Infeasible rows. Minimize the largest violation and scale its multipliers.
        assert res.status == 2
        c = np.zeros(n+1)
        c[-1] = 1
        res = linprog(c, A_ub=np.hstack([A, -np.ones((len(rows), 1))]), b_ub=b,
                      A_eq=np.hstack([G, np.zeros((len(sz), 1))]), b_eq=np.array(sz, dtype=float),
                      bounds=[(0, None)]*n+[(None, None)], method='highs')
        assert res.status == 0 and res.fun > 1e-7
        span = float(sum(s*max(obj[np.asarray(grp) == j]) for j, s in enumerate(sz)))-limit+1
        lam = -res.ineqlin.marginals*(span/res.fun+1)
    for den in (10**3, 10**4, 10**5, 10**6, 10**7, 10**8, 10**9, 10**10):
        cert = [den, [[int(i), int(round(v*den))] for i, v in enumerate(lam) if round(v*den) > 0]]
        if verify(data, cert) < den*limit:
            return cert
    raise ValueError('no certificate')


def generate(source):
    LINES[:] = [line.strip() for line in open(source) if line.startswith('config ')]
    out = {'configurations': list(LINES)}
    for cls in CLASSES:
        out[cls] = []
        for t in range(4):
            certs = []
            for name, data, limit in trials(cls, t):
                certs.append(multipliers(data, limit))
                print(cls, t, name, limit, verify(data, certs[-1])/certs[-1][0], flush=True)
            out[cls].append(certs)
    STORE.write_text(json.dumps(out, separators=(',', ':'))+'\n')


def coordinates_A():
    """Affine coordinates (y,e) for class A. Sections are even or odd subsets of ten positions."""
    y = X & 255
    f1, f2 = X >> 8 & 1, X >> 9
    flip = cnt(y & 31) & 1                           # parity on the first five positions
    ten = y | (cnt(y) & 1) << 8                      # the even ten-set (y, parity y, 0)
    ten = ten ^ 1023*flip                            # representative with even intersection
    ten = ten ^ 31*(1 ^ f2) ^ 992*(1 ^ f1 ^ f2)      # base points: empty, all, first five, last five
    out = (ten & 511) << 1 | f1                      # x1=e1, then x2..x10 are the first nine positions
    B, r, d, E, lab, gmax = setup('A')
    assert len(set(out.tolist())) == 1024 and np.array_equal(lab[out], X >> 8)
    assert all(int(out[j] ^ out[j ^ i]) == int(out[0] ^ out[i]) for i in 1 << np.arange(10) for j in X)
    return out


def five(mask):
    """Sum of pair products on a set of positions, on the even ten-set (y, parity y, 0)."""
    y = X & 255
    ten = y | (cnt(y) & 1) << 8
    k = cnt(ten & mask)
    return (k*(k-1)//2) % 2


def sections(cls, Y, expected_polar):
    """Check B=A+U_e with U_e quadratic, q0=Q+affine, and E=delta+(A+Q)U_e+Gamma(pol U_e) mod cubics."""
    B, r, d, E, lab, gmax = setup(cls)
    y = X & 255
    w = cnt(y)
    A = ((w <= 2) | (w >= 7)).astype(int)
    Q = (w+1)//2 % 2
    q0 = (r[Y] < 0).astype(int)
    W = A ^ B[Y]
    polars = []
    for j in range(4):
        sel = slice(256*j, 256*j+256)
        # q0+Q is affine on the section.
        top = mob(np.tile(q0[sel] ^ Q[sel], 4)) % 2
        assert not top[cnt(X) > 1].any()
        u = np.tile(W[sel], 4)
        top = mob(u) % 2
        assert not top[cnt(X) > 2].any()
        h = 0
        sq = 0
        for k in np.flatnonzero(top*(cnt(X) == 2)):
            term = ((y & k) == k)*1
            sq ^= h*term
            h ^= term
        z = np.tile(E[Y][sel], 4)
        high = mob(z ^ ((y == 0)*1) ^ ((A ^ Q)*u) ^ sq) % 2
        assert not high[cnt(X) >= 4].any()
        polars.append(h)
    for j in range(4):
        want = expected_polar(j)
        top = mob(np.tile((polars[j] ^ want)[:256], 4)) % 2
        assert not top[cnt(X) > 1].any()
    return A, Q, W


def geometry_A():
    Y = coordinates_A()
    R5 = five(992)
    Qs = five(1023)
    A, Q, W = sections('A', Y, lambda j: (j & 1)*R5 ^ (j == 3)*Qs)
    # Exact form of the four sections.
    assert np.array_equal(W, (X >> 8 & 1)*(1 ^ five(992) ^ (X >> 9)*(five(31) ^ five(992))))
    print('Class A: coordinates and four section identities verified')


def regression_572():
    """The same code with the labels of weight 572 reproduces the archived rows, and the archived
    multipliers verify on it."""
    import check_balanced572 as old
    archived = json.loads(Path(__file__).with_name('balanced572.json').read_text())
    for t in range(4):
        y, rows = model('572', t)
        y2, rows2 = old.model(t)
        assert len(rows) == len(rows2)
        for (a, b), (a2, b2) in zip(rows, rows2):
            assert np.array_equal(a, a2) and b == b2
        new = list(trials('572', t))
        ref = list(old.trials(t))
        for k in range(4):
            assert new[k][0] == ref[k][0] and new[k][2] == ref[k][2]
            z = verify(new[k][1], archived[t][k])
            assert z == verify(ref[k][1], archived[t][k]) and z < archived[t][k][0]*new[k][2]
        # Problems with a triple imposed. The archive lists the counts at G=1,-3,5 and this program
        # at G=-3,1,5, so the rows are compared as multisets.
        mine = {}
        for name, data, limit in new[4:]:
            key, tag = name.split(') ')
            k = [int(w) for w in key[1:].split(', ')]
            mine[f'({k[1]}, {k[0]}, {k[2]}) '+tag] = data
        common = 0
        for name, data, limit in ref[4:]:
            if name not in mine:
                continue
            common += 1
            rows, obj, grp, sz = mine[name]
            assert sz == data[3] and np.array_equal(obj, data[1]) and np.array_equal(grp, data[2])
            canon = [sorted((np.asarray(a, dtype=np.int64).tobytes(), int(b)) for a, b in rr)
                     for rr in (rows, data[0])]
            assert canon[0] == canon[1]
        assert common == 2*14+1
    print('Regression: rows at weight 572 reproduced, including the rows with a triple imposed, '
          'and archived multipliers verified on them')


def spectral_control():
    """Known-answer test of the tests with a fixed D. For disjoint spectra of magnitude 1024 on
    eleven bits the two inequalities hold with the right sides used in the rows, for every affine
    change of q, every character of the labels, and both signs. Adversarial spectra attain them."""
    rng = np.random.default_rng(580)
    B, r, d, E, lab, gmax = setup('B')
    q0 = (r < 0).astype(int)
    confs = configurations()
    for trial in range(64):
        label, D, pw, floors, weights = confs[trial % len(confs)]
        i = int(rng.integers(2048))
        R = 1-2*(q0 ^ (cnt(i & X) & 1) ^ (i >> 10))
        f = (1-2*(trial >> 2 & 1))*(1-2*(D ^ (lab == label)))
        f = f*(-1)**(((lab & 1)*(trial & 1)+(lab >> 1)*(trial >> 1 & 1)) % 2)
        a = int(rng.integers(13))
        side_v, side_u = sides(D ^ (lab == label), r)
        for mode in range(3):
            nonzero = rng.integers(2, size=2048)             # which of X, Z carries the frequency
            signs = 1-2*rng.integers(2, size=2048)
            if mode == 1:
                nonzero[:1024] = 1
                signs[:1024] = np.where(walsh(f) >= 0, 1, -1)
            if mode == 2:
                tu, tc = walsh(-f*R), walsh(R)
                assert set(np.abs(tc).tolist()) == {32}
                pick = 4*np.abs(tu) >= a*np.abs(tc)
                nonzero[1024:] = pick
                signs[1024:] = np.where(pick, np.where(tu >= 0, 1, -1), np.where(tc >= 0, 1, -1))
            Xf = walsh(1024*nonzero*signs)                   # 2048 times X, index x+1024z
            Zf = walsh(1024*(1-nonzero)*signs)
            v = Xf[:1024]+Xf[1024:]
            u = -R*(Xf[:1024]-Xf[1024:])
            c = R*(Zf[:1024]-Zf[1024:])
            left_v = int((f*v).sum())
            left_u = int(4*(f*u).sum()+a*c.sum())
            assert left_v <= 2048*side_v and left_u <= 2048*side_u[a]
            assert mode != 1 or left_v == 2048*side_v
            assert mode != 2 or left_u == 2048*side_u[a]
    print('Control: the tests with fixed D hold for arbitrary disjoint spectra and are attained')


def controls(checks, certs):
    """A certificate must fail without its multipliers, and usually without its largest one."""
    weak = 0
    for (name, data, limit), (den, terms) in zip(checks, certs):
        assert verify(data, [den, []]) >= den*limit
        big = max(range(len(terms)), key=lambda k: terms[k][1])
        weak += verify(data, [den, terms[:big]+terms[big+1:]]) >= den*limit
    return weak


def anf(f):
    """Binary Moebius transform."""
    a = np.array(f, dtype=np.int64) % 2
    h = 1
    while h < len(a):
        a = a.reshape(-1, 2, h)
        a[:, 1] ^= a[:, 0]
        a = a.reshape(-1)
        h *= 2
    return a


def geometry_B():
    """The stored configurations of class B satisfy the section identity in common linear
    coordinates, with the stated polars. Final spectra of the configuration with four points."""
    from collections import Counter
    B, r, d, E, lab, gmax = setup('B')
    q0 = (r < 0).astype(int)
    L = (lab == 3).astype(int)
    # A basis of the common direction of the sections, by elimination on the two normals.
    span, basis = {0}, []
    for v in range(1, 1024):
        if lab[v] == lab[0] and v not in span:
            basis.append(v)
            span |= {s ^ v for s in span}
    assert len(basis) == 8 and all(lab[v] == lab[0] for v in span)
    y = np.arange(256)
    lin = np.zeros(256, dtype=np.int64)
    for k, v in enumerate(basis):
        lin ^= v*(y >> k & 1)
    Y = [int(np.flatnonzero(lab == e)[0]) ^ lin for e in range(4)]
    assert all(np.array_equal(lab[Y[e]], np.full(256, e)) for e in range(4))
    pairs = [int(k) for k in y if cnt(k) == 2]

    def quadratic(f):
        c = anf(f)
        assert not c[cnt(y) > 2].any()
        return {k for k in pairs if c[k]}
    omega = quadratic(q0[Y[0]])
    assert all(quadratic(q0[Y[e]]) == omega for e in range(4))
    kinds = Counter()
    for label, D, pw, floors, weights in configurations():
        assert label == 3
        first = None
        for e in range(4):
            K = (D ^ B)[Y[e]]
            edges = quadratic(K)
            first = edges if e == 0 else first
            assert edges == (first ^ omega if e == label else first)
            h = np.zeros(256, dtype=np.int64)
            gamma = np.zeros(256, dtype=np.int64)
            for k in sorted(edges):
                term = ((y & k) == k).astype(np.int64)
                gamma ^= h & term
                h ^= term
            rest = anf(pw[Y[e]] ^ E[Y[e]] ^ ((B ^ q0)[Y[e]] & K) ^ gamma)
            assert not rest[cnt(y) >= 4].any()
            assert int(pw[Y[e]].sum()) == floors[e] and int(D[Y[e]].sum()) == weights[e]
        kinds[(sum(floors), sum(weights))] += 1
        if sum(floors) > 4:
            continue
        # Final spectra. The sign of L in the odd template comes from the last pattern.
        values, cs = patterns('B')
        last = [k for k in cs if SPECIAL['B'] in cs[k]][0]
        fx = r*(1-2*L)*(1-4*D+8*pw)
        assert Counter(np.abs(walsh(fx)).tolist()) == {0: 1012, 512: 12}
        for i in cs[last]:
            alpha = (cnt(i & X) & 1) ^ (i >> 10)
            fz = d-2*(1-2*alpha)*L
            assert np.array_equal(np.abs(walsh(fx)), np.abs(walsh(fz)))
        assert np.abs(1-4*D+8*pw).max() == 5 and np.abs(d).max() == 7
        # Closed form of this configuration.
        x = [(X >> k) & 1 for k in range(10)]
        s3, t3 = x[0] ^ x[1] ^ x[2], x[3] ^ x[4] ^ x[5]
        U0 = 1 ^ ((1 ^ s3) & t3) ^ (x[3] & x[4]) ^ (x[3] & x[5]) ^ (x[4] & x[5])
        assert np.array_equal(D, B ^ (L & (q0 ^ 1 ^ x[0])) ^ U0)
        assert np.array_equal(pw, (1 ^ s3) & x[3] & x[4] & x[5] & (1 ^ (x[6] | x[7] | x[8] | x[9])))
        even = [np.flatnonzero(walsh(f)).tolist() for f in (1-2*L, 2*L)]
        assert even[0] == even[1] and len(even[0]) == 4
        assert set(np.abs(walsh(1-2*L)).tolist()) == {0, 512} == set(np.abs(walsh(2*L)).tolist())
    assert kinds == {(4, 248): 1, (12, 232): 2, (12, 360): 10}
    print('Class B: section identity verified on the 13 stored configurations, final spectra verified')


CLASSES = ('A', 'B')

if __name__ == '__main__':
    if sys.argv[1:2] == ['generate']:
        generate(sys.argv[2])
        sys.exit()
    stored = json.loads(STORE.read_text())
    LINES[:] = stored['configurations']
    if sys.argv[1:] == ['configurations']:
        print('\n'.join(LINES))
        sys.exit()
    regression_572()
    for cls in CLASSES:
        hypotheses(cls)
        for t in range(4):
            checks = list(trials(cls, t))
            certs = stored[cls][t]
            assert len(checks) == len(certs)
            for (name, data, limit), cert in zip(checks, certs):
                z = verify(data, cert)
                assert z < cert[0]*limit, (cls, t, name, z, limit)
            weak = controls(checks, certs)
            assert 10*weak >= 9*len(checks)
            print('Class', cls, 'M on label', t, 'integer certificates verified', len(checks),
                  '| controls: all fail without multipliers,', weak, 'fail without the largest one')
    geometry_A()
    geometry_B()
    spectral_control()
