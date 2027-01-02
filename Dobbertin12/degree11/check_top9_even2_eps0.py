# Checker for top9_even2.md, section "The case ε=0".
# Type k=2, p=768, D=408 at w=912 with c=96 and eps=0: every configuration of g=x-2v
# off the odd quadric Omega is excluded by exact Farkas certificates of linear programs
# in the fibre and point variables.  Certificates: top9_even2_eps0_certs.json.
# Run with assertions enabled: python3 -B check_top9_even2_eps0.py
import numpy as np, itertools, collections, json, time, os, sys
from fractions import Fraction as Fr
from math import comb

T0 = time.time()
def stamp():
    return '%.0f s' % (time.time() - T0)
def note_time(label):
    print('[%s at %s]' % (label, stamp()), file=sys.stderr, flush=True)
HERE = os.path.dirname(os.path.abspath(__file__))
CERTS = json.load(open(os.path.join(HERE, 'top9_even2_eps0_certs.json')))

# ---------------------------------------------------------------------------
# H.1 The characters of V, the quadric support Omega-bar of type I, its stabilizer,
# and the orbits of the off spectra (ten values in 8Z with l1-norm at most 48).
# ---------------------------------------------------------------------------
def dot(a, b):
    return bin(a & b).count('1') & 1
Om = [0, 1, 2, 4, 8, 15]
nOm = [b for b in range(16) if b not in Om]
CHI = np.array([[1 - 2 * dot(b, h) for h in range(16)] for b in range(16)], dtype=np.int64)
def apply(M, b):
    out = 0
    for i in range(4):
        if (b >> i) & 1:
            out ^= M[i]
    return out
STAB = []
for cols in itertools.product(range(1, 16), repeat=4):
    span = {0}
    for c in cols:
        span |= {s ^ c for s in span}
    if len(span) == 16 and {apply(cols, b) for b in Om} == set(Om):
        STAB.append(cols)
assert len(STAB) == 120
POS = {b: i for i, b in enumerate(nOm)}
PERMS = [[POS[apply(M, b)] for b in nOm] for M in STAB]
TWISTS = [[int(CHI[b, h]) for b in nOm] for h in range(16)]

def all_offvecs(L1max, unit=8):
    out = []
    def rec(i, rem, cur):
        if i == 10:
            out.append(tuple(cur)); return
        for k in range(-rem, rem + 1):
            cur.append(k * unit); rec(i + 1, rem - abs(k), cur); cur.pop()
    rec(0, L1max // unit, [])
    return out
VECS = all_offvecs(48)
IDX = {v: i for i, v in enumerate(VECS)}
parent = list(range(len(VECS)))
def find(i):
    while parent[i] != i:
        parent[i] = parent[parent[i]]; i = parent[i]
    return i
# the whole group, not only generators: all 120 permutations, the 16 twists and the sign
for i, v in enumerate(VECS):
    for p in PERMS:
        w = [0] * 10
        for k in range(10):
            w[p[k]] = v[k]
        a, b = find(i), find(IDX[tuple(w)])
        if a != b: parent[a] = b
    for t in TWISTS:
        a, b = find(i), find(IDX[tuple(t[k] * v[k] for k in range(10))])
        if a != b: parent[a] = b
    a, b = find(i), find(IDX[tuple(-x for x in v)])
    if a != b: parent[a] = b
ORB = collections.defaultdict(list)
for i in range(len(VECS)):
    ORB[find(i)].append(VECS[i])
CANON = {}
for members in ORB.values():
    rep = min(members)
    for v in members:
        CANON[v] = rep
REPS = sorted(set(CANON.values()))
assert len(VECS) == 134245 and len(REPS) == 158
def canon(v):
    return CANON[tuple(int(a) for a in v)]
print('H.1: %d off spectra with l1<=48 in %d orbits under a group of order %d' %
      (len(VECS), len(REPS), 120 * 16 * 2))

# ---------------------------------------------------------------------------
# H.2 Fibre patterns. For every orbit representative, all y on V with values in the
# alphabet and the prescribed transform at the ten characters off Omega-bar.
# The transform on Omega-bar is free. Information-set enumeration, then direct checks.
# ---------------------------------------------------------------------------
A0 = [s * v for s in (1, -1) for v in (1, 3, 11, 15)]
A1 = A0 + [7, -7]
def exact_inverse(M):
    n = len(M)
    A = [[Fr(int(x)) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for col in range(n):
        piv = next(i for i in range(col, n) if A[i][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for i in range(n):
            if i != col and A[i][col] != 0:
                f = A[i][col]
                A[i] = [x - f * y for x, y in zip(A[i], A[col])]
    return [row[n:] for row in A]
class Enumerator:
    def __init__(self, allowed):
        self.allowed = np.array(allowed, dtype=np.int64)
        M_full = CHI[Om].T
        for I in itertools.combinations(range(16), 6):
            if abs(round(np.linalg.det(M_full[list(I)].astype(float)))) > 0:
                break
        self.I = list(I)
        inv = exact_inverse(M_full[self.I].tolist())
        den = 1
        for row in inv:
            for x in row:
                den = den * x.denominator // np.gcd(den, x.denominator)
        self.den = den
        Mi = np.array([[int(x * den) for x in row] for row in inv], dtype=np.int64)
        self.P = M_full @ Mi
        k = len(allowed)
        self.yI = self.allowed[np.array(list(itertools.product(range(k), repeat=6)), dtype=np.int64)]
        self.lut = np.zeros(64, dtype=bool)
        self.lut[self.allowed + 32] = True
    def patterns(self, offvec):
        Yoff = np.array(offvec, dtype=np.int64)
        yoff16 = CHI[nOm].T @ Yoff
        yon16_I = 16 * self.yI - yoff16[self.I][None, :]
        yon = yon16_I @ self.P.T
        yon = yon[np.all(yon % self.den == 0, axis=1)] // self.den
        y16 = yon + yoff16[None, :]
        y = y16[np.all(y16 % 16 == 0, axis=1)] // 16
        y = y[np.all((np.abs(y) <= 31) & self.lut[np.clip(y + 32, 0, 63)], axis=1)]
        Yh = y @ CHI.T
        assert np.all(Yh[:, nOm] == Yoff[None, :])
        assert np.all(np.isin(y, self.allowed))
        return y
OMS = list(Om)
def agg_classes(y):
    """per pattern: R2 on/off Omega-bar, Y2 on/off, RY on/off, c', e', z1', bent flag"""
    r = np.where(((-y) % 4) == 1, 1, -1)
    G = (y * r + 1) // 4
    assert np.all(y == r * (4 * G - 1)) and G.min() >= 0 and G.max() <= 4
    R = r @ CHI.T
    YF = y @ CHI.T
    out = np.stack([(R[:, OMS] ** 2).sum(1), (R[:, nOm] ** 2).sum(1), (YF[:, OMS] ** 2).sum(1),
                    (YF[:, nOm] ** 2).sum(1), (R[:, OMS] * YF[:, OMS]).sum(1),
                    (R[:, nOm] * YF[:, nOm]).sum(1), (G % 2).sum(1), (G * (4 - G)).sum(1),
                    (G == 2).sum(1), np.all(R * R == 16, axis=1).astype(np.int64)], axis=1)
    return np.unique(out, axis=0)
CL = {}
NPAT = {}
for tag, allowed, L1max in (('A0', A0, 48), ('A1', A1, 32)):
    E = Enumerator(allowed)
    CL[tag] = {}
    npat = 0
    for rv in REPS:
        if sum(abs(x) for x in rv) > L1max:
            continue
        y = E.patterns(rv)
        npat += len(y)
        if len(y):
            CL[tag][rv] = agg_classes(y).astype(np.int64)
        if rv == (0,) * 10:
            NPAT[tag] = len(y)
    print('H.2: alphabet %s: %d spectra, %d with patterns, %d patterns in all, %d in the span' %
          (tag, sum(1 for rv in REPS if sum(abs(x) for x in rv) <= L1max), len(CL[tag]), npat, NPAT[tag]))
# cross-check with Part C of check_top9_even2.py, an independent enumeration of in-span patterns
assert NPAT['A0'] == 2112 and NPAT['A1'] == 23340
def has_type(tag, v, L1max):
    """fibre type lookup; vectors without patterns or with large l1-norm are impossible"""
    if sum(abs(x) for x in v) > L1max:
        return None
    cv = canon(v)
    return CL[tag].get(cv)

# ---------------------------------------------------------------------------
# H.3 Linear programs. Variables are numbers of fibres per pattern class and numbers
# of spectral positions per state (x, v). Rows: counts, c=96, z1, the odd slack budget,
# the six aggregated energy identities, m=1228, sum xv = 1760 + e, and moment identities.
# A certificate y gives every column a nonnegative value and b a negative value.
# Multipliers of count rows are recomputed here as exact minima over their columns.
# ---------------------------------------------------------------------------
D_, C_ = 408, 96
def point_columns(z1, Soff, gcount, desig):
    total = 48 - 16 * z1
    cols = []
    for x in range(-15, 16, 2):
        for v in (-1, 0, 1):
            if (x - 2 * v) ** 2 - 1 <= total - Soff:
                cols.append(('cntO', x, v, 'O', None))
    for v in (-1, 0, 1):
        cols.append(('cntE0', 2 * v, v, 'E', None))
    for gv in sorted(gcount):
        for v in (-1, 0, 1):
            cols.append((('cntG', gv), gv + 2 * v, v, 'E', None))
    for i, (g, cf) in enumerate(desig):
        for v in (-1, 0, 1):
            cols.append((('cntD', i), g + 2 * v, v, 'E', cf))
    return cols
# (x-2v)^2-1 <= 48 gives |x| <= 9, so the range |x| <= 15 of odd states is not binding
assert max(abs(x) for cnt, x, v, grp, cf in point_columns(0, 0, {}, ()) if grp == 'O') == 9
AGGN = ['R2O', 'R2E', 'Y2O', 'Y2E', 'RYO', 'RYE']
class LP:
    def __init__(self, z1, groups, gcount, desig=(), Soff=None, nmom=0, extra_rhs=None):
        self.z1 = z1; self.groups = groups; self.gcount = dict(gcount); self.desig = list(desig); self.nmom = nmom
        if Soff is None:
            Soff = sum(g * g * n for g, n in gcount.items()) + sum(g * g for g, cf in desig)
        assert Soff <= 48 - 16 * z1
        self.Soff = Soff
        self.pcols = point_columns(z1, Soff, self.gcount, self.desig)
        names = []
        for g in groups:
            for r in g['rows']:
                if r not in names:
                    names.append(r)
        names += ['c', 'z1', 'cntO', 'slackO', 'cntE0'] + [('cntG', gv) for gv in sorted(self.gcount)]
        names += [('cntD', i) for i in range(len(self.desig))]
        names += ['R2O', 'Y2O', 'RYO', 'R2E', 'Y2E', 'RYE', 'm', 'xv'] + [('mom', j) for j in range(nmom)]
        self.names = names
        self.idx = {n: i for i, n in enumerate(names)}
        rhs = {'c': C_, 'z1': z1, 'cntO': 768, 'slackO': 48 - 16 * z1 - Soff,
               'cntE0': 1280 - sum(self.gcount.values()) - len(self.desig), 'm': 1024 + D_ // 2, 'xv': 128 + 4 * D_}
        for gv, n in self.gcount.items():
            rhs[('cntG', gv)] = n
        for i in range(len(self.desig)):
            rhs[('cntD', i)] = 1
        for g in groups:
            for r, val in g['rhs'].items():
                rhs[r] = val
        if extra_rhs:
            rhs.update(extra_rhs)
        self.b = [int(rhs.get(n, 0)) for n in names]
    def matrix(self):
        m = len(self.names); I = self.idx; cols = []
        for g in self.groups:
            u = g['cls']
            M = np.zeros((m, len(u)), dtype=np.int64)
            for r, cf in g['rows'].items():
                M[I[r]] += cf
            M[I['c']] = u[:, 6]; M[I['z1']] = u[:, 8]
            for k, nm in enumerate(AGGN):
                M[I[nm]] = u[:, k]
            M[I['xv']] = -u[:, 7]
            for j, mem in enumerate(g.get('mem', ())):
                if mem:
                    M[I[('mom', j)]] = u[:, 5]
            cols.append(M)
        P = np.zeros((m, len(self.pcols)), dtype=np.int64)
        for k, (cnt, x, v, grp, cf) in enumerate(self.pcols):
            P[I[cnt], k] = 1
            gg = x - 2 * v
            if grp == 'O':
                P[I['slackO'], k] = gg * gg - 1
                P[I['R2O'], k] = -8 * x * x; P[I['Y2O'], k] = -512 * gg * gg; P[I['RYO'], k] = -64 * x * gg
            else:
                P[I['R2E'], k] = -8 * x * x; P[I['Y2E'], k] = -512 * gg * gg; P[I['RYE'], k] = -64 * x * gg
            P[I['m'], k] = abs(v); P[I['xv'], k] = x * v
            if cf is not None:
                for j, cc in enumerate(cf):
                    P[I[('mom', j)], k] = -cc * x
        cols.append(P)
        return np.hstack(cols)
GLOBAL = {'c', 'z1', 'slackO', 'R2O', 'Y2O', 'RYO', 'R2E', 'Y2E', 'RYE', 'm', 'xv'}
def is_global(n):
    return n in GLOBAL or (isinstance(n, tuple) and n[0] in ('mom', 'marg'))
def reduced_check(lp, yred):
    """exact check of a certificate given on the global, moment and marginal rows"""
    names = lp.names
    A = lp.matrix()
    gl = [i for i, n in enumerate(names) if is_global(n)]
    cnt = [i for i, n in enumerate(names) if not is_global(n)]
    yg = [int(yred.get(repr(names[i]), 0)) for i in gl]
    bound = sum(abs(v) for v in yg) * int(np.abs(A).max())
    assert bound < 2 ** 62                       # int64 arithmetic below is exact
    gcol = np.array(yg, dtype=np.int64) @ A[gl]
    Ac = A[cnt]
    nc = Ac.sum(axis=0)
    assert np.all((Ac == 0) | (Ac == 1)) and np.all(nc <= 1)
    free = np.nonzero(nc == 0)[0]
    if len(free) and gcol[free].min() < 0:
        return False, None
    rowof = np.where(nc == 1, np.argmax(Ac, axis=0), -1)
    obj = sum(yg[k] * lp.b[i] for k, i in enumerate(gl))
    for k, i in enumerate(cnt):
        sel = np.nonzero(rowof == k)[0]
        if len(sel):
            obj += -int(gcol[sel].min()) * lp.b[i]
    return obj < 0, obj
def family_R(tag, M, gcount, z1, L1max):
    groups = [{'rows': {'nfib': 1}, 'rhs': {'nfib': 128}, 'cls': cl} for rv, cl in sorted(CL[tag].items())
              if max(abs(x) for x in rv) <= M and sum(abs(x) for x in rv) <= L1max]
    return LP(z1, groups, gcount)
def joint_classes(tag, pos, vals, L1max):
    nz = [i for i, v in enumerate(vals) if v]
    seen = set(); cls = []
    for signs in itertools.product((1, -1), repeat=len(nz)):
        vec = [0] * 10
        for i, v in enumerate(vals):
            vec[pos[i]] = v
        for s, i in zip(signs, nz):
            vec[pos[i]] *= s
        if sum(abs(x) for x in vec) > L1max:
            continue
        cv = canon(vec)
        if cv in seen:
            continue
        seen.add(cv)
        if cv in CL[tag]:
            cls.append(CL[tag][cv])
    return cls
def family_M(tag, columns, gcount, z1, L1max=48):
    groups = []
    pos = [p for p, vals, h in columns]
    for vals in itertools.product(*[vl for p, vl, h in columns]):
        if sum(vals) > L1max:
            continue
        cls = joint_classes(tag, pos, vals, L1max)
        if not cls:
            continue
        groups.append({'rows': {('marg', j, vals[j]): 1 for j in range(len(columns))}, 'rhs': {},
                       'cls': np.concatenate(cls)})
    rhs = {}
    for j, (p, vl, h) in enumerate(columns):
        for v in vl:
            rhs[('marg', j, v)] = h.get(v, 0)
    return LP(z1, groups, gcount, extra_rhs=rhs)
def family_J(tag, pos, jhist, gcount, moment=False):
    groups = []
    for vals, n in sorted(jhist.items()):
        cls = joint_classes(tag, pos, vals, 48)
        assert cls, vals
        g = {'rows': {('joint', vals): 1}, 'rhs': {('joint', vals): n}, 'cls': np.concatenate(cls)}
        if moment:
            inP = (vals[0] == 32)
            if inP:
                assert all(v == 0 for v in vals[1:])
            g['mem'] = (inP,)
        groups.append(g)
    if moment:
        gc = dict(gcount); gc[2] -= 8
        if gc[2] == 0:
            del gc[2]
        return LP(0, groups, gc, desig=[(2, (128,))] * 8, nmom=1)
    return LP(0, groups, gcount)
def par(x):
    return bin(x).count('1') & 1
def span(vs):
    S = {0}
    for v in vs:
        S |= {s ^ v for s in S}
    return sorted(S)
def perp(U):
    return [t for t in range(128) if all(par(u & t) == 0 for u in U)]
def flat_subspaces(pts, dims=(2, 3)):
    out = set()
    bycos = collections.defaultdict(dict)
    for (p, rho), g in pts.items():
        if g:
            bycos[p][rho] = g
    for p, dct in bycos.items():
        R = sorted(dct)
        for a in R:
            others = [b for b in R if b > a]
            for k in dims:
                for dirs in itertools.combinations([b ^ a for b in others], k):
                    U = span(dirs)
                    if len(U) != 1 << k:
                        continue
                    if all((a ^ u) in dct and dct[a ^ u] == dct[a] for u in U):
                        out.add(tuple(U))
    return sorted(out)
def yvecs(pts):
    Ys = []
    for t in range(128):
        Y = [0] * 10
        for (p, rho), g in pts.items():
            Y[p] += 2 * g * (1 - 2 * par(rho & t))
        Ys.append(tuple(Y))
    return Ys
def family_X(tag, config, mode):
    """explicit configuration [(position, rho, g)]; moment identities for the subspaces U
    (mode 'main': the alignment flat of the first coset; mode 'auto': constant-g flats)"""
    pts = {}
    for p, rho, g in config:
        pts[(p, rho)] = pts.get((p, rho), 0) + g
    pts = {k: g for k, g in pts.items() if g}
    Ys = yvecs(pts)
    if mode == 'main':
        b1 = config[0][0]
        big = max(abs(Y[b1]) for Y in Ys)
        P = [t for t in range(128) if abs(Ys[t][b1]) == big]
        assert 0 in P and all((a ^ b) in set(P) for a in P for b in P)
        Us = [tuple(sorted(perp(P)))]
    else:
        Us = flat_subspaces(pts)
    Ps = [set(perp(U)) for U in Us]
    grp = collections.Counter((canon(Ys[t]), tuple(t in P for P in Ps)) for t in range(128))
    groups = []
    for (cv, mem), n in sorted(grp.items()):
        assert cv in CL[tag], cv
        groups.append({'rows': {('fib', cv, mem): 1}, 'rhs': {('fib', cv, mem): n}, 'cls': CL[tag][cv], 'mem': mem})
    coef = collections.defaultdict(lambda: [0] * len(Us))
    for j, U in enumerate(Us):
        Pn = len(Ps[j])
        Gc = collections.defaultdict(int)
        for (p, rho), g in pts.items():
            Gc[(p, min(rho ^ w for w in U))] += g
        for (p, rep), G in Gc.items():
            if G == 0:
                continue
            for w in U:
                coef[(p, rep ^ w)][j] += Pn // 2 * G
    desig_keys = sorted(coef)
    dset = set(desig_keys)
    gcount = collections.Counter(abs(g) for k, g in pts.items() if k not in dset)
    desig = [(pts.get(k, 0), tuple(coef[k])) for k in desig_keys]
    Soff = sum(g * g for g in pts.values())
    return LP(0, groups, dict(gcount), desig=desig, Soff=Soff, nmom=len(Us))

# ---------------------------------------------------------------------------
# H.3b The coordinate formulas and the moment identity, on random data. V is a random
# four-space of F_2^11, C a complement, and the frequency a has coordinates (rho, beta)
# with a = rho + c_beta, rho in R = V^perp and c_beta in C^perp. For t in C:
#   128 R_F(beta) = sum_{a in beta} hat r(a) (-1)^{a.t}      (x = hat r / 32)
#   128 Y_F(beta) = sum_{a in beta} hat y(a) (-1)^{a.t}      (g = hat y / 256)
# and for U in R, P = U^perp in C, integer functions X, G on the coset beta:
#   sum_{t in P} S_X(t) S_G(t) = |P| sum_{cosets K of U} X(K) G(K),  S_X(t) = sum X(rho)(-1)^{rho.t}
# ---------------------------------------------------------------------------
rng = np.random.default_rng(20270102)
N11 = 1 << 11
PAR11 = np.array([bin(i).count('1') & 1 for i in range(N11)], dtype=np.int64)
H11 = 1 - 2 * PAR11[np.bitwise_and.outer(np.arange(N11), np.arange(N11))]
def rank2(vs):
    rows = []
    for v in vs:
        for r in rows:
            v = min(v, v ^ r)
        if v:
            rows.append(v)
    return len(rows)
for trial in range(3):
    while True:
        Vb = [int(v) for v in rng.integers(1, N11, 4)]
        if rank2(Vb) == 4:
            break
    Cb = []
    for cand in rng.permutation(N11):
        if rank2(Vb + Cb + [int(cand)]) == len(Vb) + len(Cb) + 1:
            Cb.append(int(cand))
        if len(Cb) == 7:
            break
    V16 = [0]
    for b in Vb:
        V16 += [u ^ b for u in V16]
    C128 = [0]
    for b in Cb:
        C128 += [u ^ b for u in C128]
    Rset = [a for a in range(N11) if all(PAR11[a & u] == 0 for u in Vb)]
    Cperp = [a for a in range(N11) if all(PAR11[a & u] == 0 for u in Cb)]
    assert len(Rset) == 128 and len(Cperp) == 16 and len(set(Rset) & set(Cperp)) == 1
    r = 1 - 2 * rng.integers(0, 2, N11)
    y = rng.integers(-15, 16, N11)
    rh, yh = H11 @ r, H11 @ y
    for cb in Cperp[1:4]:
        beta = [cb ^ rr for rr in Rset]                 # a coset of R, rho = rr
        chi_beta = [1 - 2 * PAR11[cb & h] for h in V16]
        for t in C128[:8]:
            RF = sum(int(r[t ^ h]) * chi_beta[i] for i, h in enumerate(V16))
            YF = sum(int(y[t ^ h]) * chi_beta[i] for i, h in enumerate(V16))
            assert 128 * RF == sum(int(rh[a]) * (1 - 2 * PAR11[a & t]) for a in beta)
            assert 128 * YF == sum(int(yh[a]) * (1 - 2 * PAR11[a & t]) for a in beta)
            assert all(PAR11[a & t] == PAR11[rr & t] for a, rr in zip(beta, Rset))
for trial in range(20):
    k = int(rng.integers(1, 5))
    while True:
        Ub = [int(v) for v in rng.integers(1, 128, k)]
        if rank2(Ub) == k:
            break
    U = span(Ub)
    P = perp(U)
    Xf = rng.integers(-5, 6, 128)
    Gf = rng.integers(-5, 6, 128)
    S = lambda f, t: sum(int(f[q]) * (1 - 2 * par(q & t)) for q in range(128))
    lhs = sum(S(Xf, t) * S(Gf, t) for t in P)
    reps_U = sorted({min(q ^ u for u in U) for q in range(128)})
    rhs = len(P) * sum(sum(int(Xf[q ^ u]) for u in U) * sum(int(Gf[q ^ u]) for u in U) for q in reps_U)
    assert lhs == rhs
    # control: over a translate of P the identity fails in general
    tstar = next(t for t in range(128) if t not in set(P))
    lhs2 = sum(S(Xf, t ^ tstar) * S(Gf, t ^ tstar) for t in P)
    if trial == 0:
        assert lhs2 != rhs
print('H.3b: coordinate formulas on 3 random fibrations and the moment identity on 20 random subspaces;'
      ' control with a translate of P fails')

# ---------------------------------------------------------------------------
# H.4 All entries of the off spectra at most 24 in absolute value: relaxation with a
# free distribution of fibre types, for every vector of counts of |g| in {2,4,6} with
# sum g^2 <= 48-16 z1 and an even number of |g| in {2,6} (eps=0 in every coset).
# ---------------------------------------------------------------------------
def gcounts(budget):
    out = []
    for n2 in range(0, 13):
        for n4 in range(0, 4):
            for n6 in range(0, 2):
                if (n2 + n6) % 2:
                    continue
                cost = 4 * n2 + 16 * n4 + 36 * n6
                if cost == 0 or cost > budget:
                    continue
                out.append({g: n for g, n in ((2, n2), (4, n4), (6, n6)) if n})
    return out
RCERT = {(r['z1'], tuple(tuple(x) for x in r['gcount'])): r for r in CERTS['R']}
nR = 0
for z1, tag in ((0, 'A0'), (1, 'A1'), (2, 'A1')):
    for gc in gcounts(48 - 16 * z1):
        tot = sum(g * n for g, n in gc.items())
        M, L1 = min(24, 2 * tot), min(48, 2 * tot)
        r = RCERT[(z1, tuple(sorted(gc.items())))]
        assert (r['M'], r['L1']) == (M, L1)
        ok, obj = reduced_check(family_R(tag, M, gc, z1, L1), r['y'])
        assert ok, (z1, gc, obj)
        nR += 1
assert nR == len(CERTS['R']) == 28
# control: allowing entries 32 breaks the certificate for eight points |g|=2
r = RCERT[(0, ((2, 8),))]
ok, obj = reduced_check(family_R('A0', 32, {2: 8}, 0, 32), r['y'])
assert not ok
print('H.4: entries at most 24: %d relaxations, all certified; control with entries 32 fails' % nR)

# ---------------------------------------------------------------------------
# H.5 Some |Y_F(beta1)| >= 32. With h=g/2 on beta1 and a character shift, the Walsh value
# at t=0 is sum h >= 8. The possible weight multisets of h on beta1 (h^2 summing to at
# most 12, an even number of odd entries) are listed and asserted.
# ---------------------------------------------------------------------------
types = set()
for n1p in range(13):
    for n1m in range(13):
        for n2p in range(4):
            for n2m in range(4):
                for n3 in range(2):
                    for s3 in (1, -1):
                        h = [1] * n1p + [-1] * n1m + [2] * n2p + [-2] * n2m + [3 * s3] * n3
                        if sum(x * x for x in h) > 12 or sum(h) < 8:
                            continue
                        if sum(1 for x in h if x % 2) % 2:
                            continue
                        types.add(tuple(sorted(h, reverse=True)))
CORE_W = {'a': [1] * 8, 'b1': [1] * 10, 'b2': [1] * 9 + [-1], 'd1': [2] + [1] * 6, 'e': [2, 2, 1, 1, 1, 1],
          'd2': [2] + [1] * 8, 'd3': [2] + [1] * 7 + [-1], 'c1': [1] * 12, 'c2': [1] * 11 + [-1], 'c3': [1] * 10 + [-1, -1]}
assert types == {tuple(sorted(w, reverse=True)) for w in CORE_W.values()}
assert {t for t in types if sum(x * x for x in t) <= 8} == {(1,) * 8}     # z1=1: budget 8 units
print('H.5: ten weight multisets on the big coset:', sorted(types, key=lambda t: (len(t), t)))

# point sets up to affine equivalence: a set of n points with affine span of dimension d
# contains an affine basis, mapped to {0,e1,..,ed}; the other points are taken up to the
# permutations of that basis. Completeness is checked by the orbit-stabilizer count.
def affine_perms(d):
    pts = np.arange(1 << d)
    basis = [0] + [1 << i for i in range(d)]
    out = []
    for pi in itertools.permutations(range(d + 1)):
        b0 = basis[pi[0]]
        cols = [basis[pi[i + 1]] ^ b0 for i in range(d)]
        img = np.full(1 << d, b0, dtype=np.int64)
        for i in range(d):
            img ^= np.where((pts >> i) & 1, cols[i], 0)
        out.append(img)
    return np.array(out, dtype=np.int64)
SUBREPS = {}
def subset_reps(d, e):
    if (d, e) in SUBREPS:
        return SUBREPS[(d, e)]
    basis = set([0] + [1 << i for i in range(d)])
    others = [p for p in range(1 << d) if p not in basis]
    if e == 0:
        SUBREPS[(d, e)] = [()]; return [()]
    P = affine_perms(d)
    W = np.array([1 << (7 * j) for j in range(e)], dtype=np.int64)
    def key(Y):
        img = np.sort(P[:, list(Y)], axis=1)
        return int((img * W[:img.shape[1]][::-1]).sum(axis=1).min())
    reps = [((), np.arange(len(P)))]
    for lev in range(e):
        new = {}
        for X, stab in reps:
            Xs = set(X)
            rem = np.array([p for p in others if p not in Xs], dtype=np.int64)
            omin = P[stab][:, rem].min(axis=0)
            for p in sorted(set(int(v) for v in omin)):
                Y = tuple(sorted(X + (p,)))
                k = key(Y)
                if k in new:
                    continue
                img = np.sort(P[:, list(Y)], axis=1)
                st = np.nonzero(np.all(img == np.array(Y)[None, :], axis=1))[0]
                new[k] = (Y, st)
        reps = list(new.values())
    # orbit-stabilizer: the orbits found exhaust all e-subsets of the other points
    assert sum(len(P) // len(st) for Y, st in reps) == comb(len(others), e)
    SUBREPS[(d, e)] = [Y for Y, st in reps]
    return SUBREPS[(d, e)]
CHd = {d: np.array([[1 - 2 * par(x & t) for t in range(1 << d)] for x in range(1 << d)], dtype=np.int64)
       for d in range(1, 8)}
def weighted_sets(n, wl):
    """all weighted n-point sets with W(0)=max|W|, as (histogram of |Y|=4|W| over F_2^7, points, weights)"""
    assigns = np.array(sorted(set(itertools.permutations(sorted(wl)))), dtype=np.int64)
    out = []
    for d in range(1, 8):
        e = n - d - 1
        if e < 0 or e > (1 << d) - d - 1:
            continue
        for X in subset_reps(d, e):
            pts = [0] + [1 << i for i in range(d)] + list(X)
            Wm = assigns @ CHd[d][pts]
            for ai, row in enumerate(Wm):
                if np.abs(row).max() != row[0]:
                    continue
                vals, cnt = np.unique(4 * np.abs(row), return_counts=True)
                out.append((tuple((int(v), int(c) << (7 - d)) for v, c in zip(vals, cnt)), pts, tuple(int(x) for x in assigns[ai])))
    return out
CORES = {}
for name, w in CORE_W.items():
    CORES[name] = weighted_sets(len(w), w)
HISTS = {name: sorted({h for h, p, w in lst}) for name, lst in CORES.items()}
for name in CORE_W:
    assert all(max(k for k, c in h) == 4 * sum(CORE_W[name]) for h in HISTS[name])
print('H.5: core histograms:', {k: len(v) for k, v in HISTS.items()})

# ---------------------------------------------------------------------------
# H.6 z1=1: the budget is eight units, so the core is eight values 1 and nothing else.
# ---------------------------------------------------------------------------
assert len(HISTS['a']) == 12
vals = [0, 8, 16, 24, 32]
for h in HISTS['a']:
    hd = dict(h)
    lp = family_M('A1', [(0, vals, hd)], {2: 8}, 1)
    assert any(reduced_check(lp, y)[0] for y in CERTS['S']), h
print('H.6: z1=1 with a big coset: 12 histograms certified by %d certificates' % len(CERTS['S']))

# ---------------------------------------------------------------------------
# H.7 z1=0: the other off points use the remaining 12-s1 units, with an even number of
# odd values per coset. Their columns have the following histograms.
# ---------------------------------------------------------------------------
def hist_of(points, weights):
    H = collections.Counter()
    for t in range(128):
        H[4 * abs(sum(w * (1 - 2 * par(a & t)) for a, w in zip(points, weights)))] += 1
    return tuple(sorted(H.items()))
def all_hists(n, wl):
    """histograms of |Y| for all weighted n-point sets, all weight assignments"""
    out = set()
    assigns = np.array(sorted(set(itertools.permutations(sorted(wl)))), dtype=np.int64)
    for d in range(0, 8):
        e = n - d - 1
        if e < 0 or (d > 0 and e > (1 << d) - d - 1) or (d == 0 and e > 0):
            continue
        for X in (subset_reps(d, e) if d > 0 else [()]):
            pts = [0] + [1 << i for i in range(d)] + list(X)
            for wv in assigns:
                out.add(hist_of(pts, wv))
    return out
ext_hists = {'pair': all_hists(2, [1, 1]) | all_hists(2, [1, -1]),
             'four': all_hists(4, [1, 1, 1, 1]) | all_hists(4, [1, 1, 1, -1]) | all_hists(4, [1, 1, -1, -1]),
             'pt4': all_hists(1, [2])}
PAIR = ((0, 64), (8, 64)); FOURG = ((0, 48), (8, 64), (16, 16)); FOURF = ((0, 96), (16, 32)); FOURFM = ((8, 128),)
assert ext_hists['pair'] == {PAIR} and ext_hists['four'] == {FOURG, FOURF, FOURFM} and ext_hists['pt4'] == {((8, 128),)}
def pos_orbits_after(fixed):
    stab = [p for p in PERMS if all(p[i] == i for i in fixed)]
    orb = []; seen = set()
    for i in range(10):
        if i in fixed or i in seen:
            continue
        o = {p[i] for p in stab}; seen |= o; orb.append(i)
    return orb
def extras_for(s1):
    rem = 12 - s1
    out = [('none', [], {})]
    if rem >= 2:
        for p2 in pos_orbits_after([0]):
            out.append(('pair@%d' % p2, [(p2, dict(PAIR))], {2: 2}))
    if rem >= 4:
        for p2 in pos_orbits_after([0]):
            out.append(('fourG@%d' % p2, [(p2, dict(FOURG))], {2: 4}))
            out.append(('fourF@%d' % p2, [(p2, dict(FOURF))], {2: 4}))
            out.append(('fourFm@%d' % p2, [(p2, dict(FOURFM))], {2: 4}))
            out.append(('pt4@%d' % p2, [(p2, {8: 128})], {4: 1}))
            for p3 in pos_orbits_after([0, p2]):
                out.append(('pairs@%d,%d' % (p2, p3), [(p2, dict(PAIR)), (p3, dict(PAIR))], {2: 4}))
    return out
assert pos_orbits_after([0]) == [1, 3]
MCERT = {(tuple(tuple(x) for x in m['gcount']), m['extras']): m for m in CERTS['M']}
survivors = []
nM = 0
for name, w in CORE_W.items():
    s1 = sum(x * x for x in w)
    gc0 = collections.Counter(2 * abs(x) for x in w)
    for ename, cols, gce in extras_for(s1):
        gc = dict(gc0)
        for k, v in gce.items():
            gc[k] = gc.get(k, 0) + v
        m = MCERT[(tuple(sorted(gc.items())), ename)]
        vl = m['vals']
        # every value of the core column, 0, 8, .., 4 sum|h|, has its marginal row
        assert vl == list(range(0, vl[-1] + 1, 8)) and vl[-1] >= 4 * sum(abs(x) for x in w)
        lps = {}
        for h in HISTS[name]:
            hd = dict(h)
            lp = family_M('A0', [(0, vl, hd)] + [(p, sorted(hh), hh) for p, hh in cols], gc, 0)
            nM += 1
            if not any(reduced_check(lp, y)[0] for y in m['certs']):
                survivors.append((name, ename, h))
assert nM == 733
print('H.7: %d marginal programs; not certified: %d' % (nM, len(survivors)))
H1 = ((0, 48), (8, 64), (32, 16)); H2 = ((0, 32), (8, 64), (16, 16), (32, 16)); H3 = ((0, 80), (16, 32), (32, 16))
FLAT3 = ((0, 112), (32, 16))
C1 = {((0, 48), (8, 64), (16, 8), (48, 8)), ((0, 36), (8, 64), (16, 14), (32, 12), (48, 2)),
      ((0, 88), (16, 28), (32, 8), (48, 4)), ((0, 96), (16, 24), (48, 8)),
      ((0, 40), (8, 64), (16, 12), (32, 8), (48, 4)), ((0, 84), (16, 30), (32, 12), (48, 2))}
expected = set()
for e_ in ('fourG@1', 'fourF@1', 'fourG@3', 'fourF@3', 'pairs@1,2', 'pairs@1,3', 'pairs@1,4', 'pairs@1,5',
           'pairs@1,6', 'pairs@3,1', 'pairs@3,4', 'pairs@3,6'):
    expected.add(('a', e_, FLAT3))
for e_ in ('pair@1', 'pair@3'):
    expected |= {('b2', e_, H1), ('d1', e_, H1)}
for nm in ('d3', 'e', 'c3'):
    expected |= {(nm, 'none', H2), (nm, 'none', H3)}
expected |= {('c1', 'none', h) for h in C1}
assert set(survivors) == expected, set(survivors) ^ expected
print('H.7: the uncertified cases are the three-flat with four extra points, the two H1 cores with a pair,'
      ' and %d single-coset histograms' % (len(C1) + 6))

# ---------------------------------------------------------------------------
# H.8 The three-flat core S1=span(e1,e2,e3) with g=2, plus four points in one coset or
# two pairs in two cosets. One extra point is translated to rho=0 in each coset and the
# configuration is moved into span(e1,..,e6) by the stabilizer of S1. Exact joint
# histograms of |Y| over the 128 fibres. On the sixteen fibres t in S1^perp the moment
# identity gives sum R Y = 128 * (sum of x over S1).
# ---------------------------------------------------------------------------
TT = np.arange(128)
def parv(x):
    r = np.zeros_like(x)
    for i in range(7):
        r ^= (x >> i) & 1
    return r
CHR = np.array([1 - 2 * parv(TT & a) for a in range(128)])
W1 = CHR[list(range(8))].sum(0)
assert sorted(collections.Counter(np.abs(W1)).items()) == [(0, 112), (8, 16)]
def jh(*Ws):
    return tuple(sorted(collections.Counter(tuple(int(4 * abs(w[t])) for w in Ws) for t in range(128)).items()))
J4 = set()
for r2, r3, r4 in itertools.combinations(range(1, 64), 3):
    for s in itertools.product((1, -1), repeat=3):
        J4.add(jh(W1, CHR[0] + s[0] * CHR[r2] + s[1] * CHR[r3] + s[2] * CHR[r4]))
J22 = set()
for d2 in range(1, 64):
    for d3 in range(1, 64):
        for s2 in (1, -1):
            for s3 in (1, -1):
                J22.add(jh(W1, CHR[0] + s2 * CHR[d2], CHR[0] + s3 * CHR[d3]))
assert len(J4) == 14 and len(J22) == 17
# the histogram FLAT3 comes only from affine three-flats
for h, pts, w in CORES['a']:
    if h == FLAT3:
        assert len(span([p ^ pts[0] for p in pts])) == 8
assert FLAT3 in HISTS['a']
nJ = nJm = 0
for p2 in pos_orbits_after([0]):
    todo = [([0, p2], h) for h in J4] + [([0, p2, p3], h) for p3 in pos_orbits_after([0, p2]) for h in J22]
    for pos, h in todo:
        jd = dict(h)
        ok = any(reduced_check(family_J('A0', pos, jd, {2: 12}), c['y'])[0] for c in CERTS['J'] if not c['moment'])
        if not ok:
            ok = any(reduced_check(family_J('A0', pos, jd, {2: 12}, moment=True), c['y'])[0]
                     for c in CERTS['J'] if c['moment'])
            nJm += 1
        assert ok, (pos, h)
        nJ += 1
assert nJ == 164 and nJm == 20
# control: the moment certificate with the moment multiplier removed fails on those 20
cm = [c['y'] for c in CERTS['J'] if c['moment']][0]
cm0 = {k: v for k, v in cm.items() if 'mom' not in k}
D_case = {(0, 0, 0): 48, (0, 8, 8): 64, (32, 0, 0): 16}
assert not reduced_check(family_J('A0', [0, 1, 2], D_case, {2: 12}, moment=True), cm0)[0]
print('H.8: three-flat with extra points: %d joint histograms certified, %d of them need the moment identity' %
      (nJ, nJm))

# ---------------------------------------------------------------------------
# H.9 The remaining cores, explicitly. For H1 cores with a pair {0,d} (d any nonzero
# vector, either sign, positions 1 and 3) and for the single-coset cores, moment
# identities for the alignment flat (mode main) or for all constant-g flats of
# dimension 2 and 3 (mode auto).
# ---------------------------------------------------------------------------
jobs = [('b2', {H1}, True, 'main'), ('d1', {H1}, True, 'main'), ('d3', {H2, H3}, False, 'main'),
        ('e', {H2, H3}, False, 'main'), ('c1', C1, False, 'auto'), ('c3', {H2, H3}, False, 'auto')]
nX = 0; keys = {}
for name, targets, withpair, mode in jobs:
    cores = [(h, p, w) for h, p, w in CORES[name] if h in targets]
    assert {h for h, p, w in cores} == set(targets)
    for h, pts, w in cores:
        core = [(0, p, 2 * wi) for p, wi in zip(pts, w)]
        cfgs = [core] if not withpair else [core + [(p2, 0, 2), (p2, dd, 2 * s)]
                                             for p2 in pos_orbits_after([0]) for dd in range(1, 128) for s in (1, -1)]
        for cfg in cfgs:
            lp = family_X('A0', cfg, mode)
            assert any(reduced_check(lp, y)[0] for y in CERTS['X']), (name, h, pts, w, cfg[len(core):])
            nX += 1
assert nX == 7063
print('H.9: %d explicit configurations certified by %d certificates' % (nX, len(CERTS['X'])))
# control: without the moment multipliers the certificates fail on a three-flat-like core
h, pts, w = next(c for c in CORES['d3'] if c[0] == H2)
lp = family_X('A0', [(0, p, 2 * wi) for p, wi in zip(pts, w)], 'main')
assert not any(reduced_check(lp, {k: v for k, v in y.items() if 'mom' not in k})[0] for y in CERTS['X'])
print('Part H: c=96 with eps=0 is impossible; all checks passed')
note_time('done')
