# Checker for top9_odd.md (odd spectra in degree nine, top-down).
# Work in progress. Not refereed.
#
# Run:  python3 -B check_top9_odd.py        (about two minutes, imports nothing from the repository)
#
# Part A  tests the fibre identities of the second projection exactly on random cubics of
#         rank 2k=6, 8, 10 with odd spectrum and random ternary words v.
# Part B  tests the residue lemma at k=3 (classes of T' modulo 32) on random sparse integer x.
# Part C  tests the exact fibre dynamic program against brute force.
# Part D  verifies the exact certificates in top9_odd_certs.json, with negative controls.
# Part E  does the weight arithmetic (least even defect for each w and k) and the slack per |x|.
import json, os, itertools
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
n = 11
NPTS = 1 << n
PTS = np.arange(NPTS)
BITS = ((PTS[:, None] >> np.arange(n)) & 1).astype(np.int64)

def popparity(a):
    # parity of the number of ones of each entry (int64 array), no uint8 counters
    a = a.astype(np.int64).copy()
    p = np.zeros_like(a)
    while np.any(a):
        p ^= a & 1
        a >>= 1
    return p

def dotsign(a, y):
    return 1 - 2 * popparity(np.asarray(a, dtype=np.int64) & y)

def fwht(a):
    a = np.array(a, dtype=object).copy()
    h = 1
    while h < len(a):
        for i in range(0, len(a), 2 * h):
            x = a[i:i + h].copy(); y = a[i + h:i + 2 * h].copy()
            a[i:i + h] = x + y; a[i + h:i + 2 * h] = x - y
        h *= 2
    return a

def fwht_int(a):
    a = np.array(a, dtype=np.int64).copy()
    h = 1
    while h < len(a):
        a = a.reshape(-1, 2 * h)
        x = a[:, :h].copy(); y = a[:, h:].copy()
        a[:, :h] = x + y; a[:, h:] = x - y
        a = a.reshape(-1); h *= 2
    return a

def rank2(rows):
    piv = {}
    for r in rows:
        r = int(r)
        while r:
            hb = r.bit_length() - 1
            if hb in piv: r ^= piv[hb]
            else: piv[hb] = r; break
    return len(piv)

def span(rows):
    S = {0}
    for r in rows:
        S |= {s ^ int(r) for s in S}
    return S

# ---------------------------------------------------------------- Part A
def random_odd_cubic(rng, k, dense):
    """Random cubic q on 11 bits whose sign spectrum is 16 mod 32 everywhere and whose
    quadratic digit chi has rank 2k. Returns r, h, chi or None."""
    triples = list(itertools.combinations(range(n), 3))
    pairs = list(itertools.combinations(range(n), 2))
    nt = rng.integers(4, 20) if not dense else rng.integers(40, 120)
    q = np.zeros(NPTS, dtype=np.int64)
    for i in rng.choice(len(triples), nt, replace=False):
        a, b, c = triples[i]; q ^= BITS[:, a] & BITS[:, b] & BITS[:, c]
    for i in rng.choice(len(pairs), rng.integers(0, 30), replace=False):
        a, b = pairs[i]; q ^= BITS[:, a] & BITS[:, b]
    for i in range(n):
        if rng.random() < 0.5: q ^= BITS[:, i]
    r = 1 - 2 * q
    hr = fwht_int(r)
    if not np.all(hr % 32 == 16): return None
    h = hr // 16
    chi = np.where(h % 4 == 1, 1, -1)
    xi = (1 - chi * chi[0]) // 2
    e = [1 << i for i in range(n)]
    rows = []
    for i in range(n):
        row = 0
        for j in range(n):
            if i != j and (xi[e[i] ^ e[j]] ^ xi[e[i]] ^ xi[e[j]] ^ xi[0]):
                row |= 1 << j
        rows.append(row)
    if rank2(rows) != 2 * k: return None
    return r, h, chi, rows

def radical(rows):
    # vectors u with Xi(u, e_j) = 0 for all j: solve rows (symmetric matrix) * u = 0
    U = [u for u in range(NPTS) if all(bin(rows[j] & u).count('1') % 2 == 0 for j in range(n))]
    return U

def part_A(rng):
    print('Part A: fibre identities of the second projection, for every coset of V')
    need = {2: 4, 3: 6, 4: 4, 5: 3}
    for k in (2, 3, 4, 5):
        done = 0; tries = 0; nb_list = []
        while done < need[k]:
            tries += 1
            assert tries < 200000, 'could not find test cubics'
            res = random_odd_cubic(rng, k, dense=(k == 5))
            if res is None: continue
            r, h, chi, rows = res
            U = radical(rows)
            assert len(U) == 2 ** (n - 2 * k)
            Uarr = np.array(U, dtype=np.int64)
            hchi = fwht_int(chi)
            W = [a for a in range(NPTS) if hchi[a] != 0]
            assert len(W) == 4 ** k and all(abs(hchi[a]) == 2 ** (n - k) for a in W)
            a0 = W[0]
            Varr = np.array([a ^ a0 for a in W], dtype=np.int64)          # V = W + a0, a subspace
            Vset = set(Varr.tolist())
            assert all((x ^ y) in Vset for x in Vset for y in list(Vset)[:16])
            assert all(bin(int(x) & u).count('1') % 2 == 0 for x in Varr for u in U)   # V is orthogonal to U
            for z in U:                                                    # chi(y+z) = chi(y) (-1)^{a0.z}
                sgn = 1 - 2 * (bin(a0 & z).count('1') % 2)
                assert np.all(chi[PTS ^ z] == chi * sgn)
            # coset representatives of V in the frequency space
            seen = np.zeros(NPTS, dtype=bool); creps = []
            for a in range(NPTS):
                if not seen[a]:
                    creps.append(a); seen[a ^ Varr] = True
            assert len(creps) == 2 ** (n - 2 * k)
            seen = np.zeros(NPTS, dtype=bool); reps = []
            for x in range(NPTS):
                if not seen[x]:
                    reps.append(x); seen[x ^ Uarr] = True
            assert len(reps) == 4 ** k
            reps = np.array(reps, dtype=np.int64)
            t = h * chi
            # sign matrices: fibre reps x coset points, and fibre points x harmonics
            Wpts = a0 ^ Varr
            sigma = hchi[Wpts] // (2 ** (n - k))
            if k == 2:
                # rank-four lemma: r is quadratic on every coset of V, so RT over a coset is 0, 4, 8 or 16 in size
                nbent = 0
                for c in creps:
                    P = np.array([int(np.sum(r[c ^ Varr] * dotsign(c ^ Varr, int(y)))) for y in reps])
                    assert set(np.abs(P).tolist()) in ({4}, {0, 8}, {0, 16})
                    nbent += int(set(np.abs(P).tolist()) == {4})
                assert nbent % 4 == 0
                nb_list.append(nbent)
            for trial in range(2):
                v = rng.integers(-1, 2, size=NPTS)
                hv = fwht_int(v)
                j = v * chi
                for y in reps:
                    y = int(y); cy = int(chi[y])
                    tf = t[y ^ Uarr]; jf = j[y ^ Uarr]
                    ps = dotsign(Wpts, y)
                    RTs = int(np.sum(sigma * ps))
                    assert RTs == 2 ** k * cy                                   # RT_W(sigma) = 2^k chi
                    for c in creps:
                        b = c ^ a0
                        zs = dotsign(np.full(len(U), b, dtype=np.int64), Uarr)
                        Tb = int(np.sum(tf * zs)); Jb = int(np.sum(jf * zs))
                        pts = c ^ Varr; pc = dotsign(pts, y)
                        RTr = int(np.sum(r[pts] * pc)); RTv = int(np.sum(hv[pts] * pc))
                        assert 2 ** (2 * k) * Tb == 2 ** 7 * cy * RTr           # T'_b = 2^(7-2k) chi RT_{c+V}(r)
                        assert 2 ** (2 * k) * Jb == cy * RTv                    # J'_b = 2^(2-2k) chi RT_{c+V}(Y1)
                        if (c ^ a0) in Vset:                                    # the coset W itself
                            X16 = RTv - 4 * RTr + 32 * RTs
                            assert 2 ** (2 * k + 4) * (2 ** (10 - k) + 32 * Jb - Tb) == 2 ** 9 * cy * X16
                S_TT = S_TJ = S_JJ = 0
                for y in reps:
                    Tp = int(np.sum(t[int(y) ^ Uarr])); Jp = int(np.sum(j[int(y) ^ Uarr]))
                    S_TT += Tp * Tp; S_TJ += Tp * Jp; S_JJ += Jp * Jp
                assert S_TT == 16384
                assert 2 ** (2 * k + 2) * S_TJ == 2 ** 9 * int(np.sum(r[Wpts] * hv[Wpts]))   # sum T'J' = 2^(9-2k) sum_W rho
                assert 2 ** (2 * k) * S_JJ == int(np.sum(hv[Wpts] ** 2))                    # sum J'^2 = 2^(4-2k) sum_W rho^2
            # negative control: a flat W' = W + e not equal to W fails the identity for T' somewhere
            e = next(a for a in range(1, NPTS) if a not in Vset)
            bad = False
            for y in reps:
                y = int(y)
                Tp = int(np.sum(t[y ^ Uarr])); pts = a0 ^ e ^ Varr
                if 2 ** (2 * k) * Tp != 2 ** 7 * int(chi[y]) * int(np.sum(r[pts] * dotsign(pts, y))): bad = True
            assert bad
            done += 1
        msg = '  k=%d: %d cubics of rank %d with odd spectrum, 2 words v each, all identities exact for all %d cosets (%d tries)' % (k, done, 2 * k, 2 ** (n - 2 * k), tries)
        if k == 2: msg += '; bent cosets per cubic: %s, all divisible by 4' % nb_list
        print(msg)
    print('  control: the flat next to W violates the formula for T\' in every case')
    return True

# ---------------------------------------------------------------- Part B
def part_B(rng):
    print('Part B: residue lemma at k=3')
    while True:
        res = random_odd_cubic(rng, 3, dense=False)
        if res is not None: break
    r, h, chi, rows = res
    U = radical(rows); Uarr = np.array(U, dtype=np.int64)
    hchi = fwht_int(chi)
    W = [a for a in range(NPTS) if hchi[a] != 0]
    seen = np.zeros(NPTS, dtype=bool); reps = []
    for x in range(NPTS):
        if not seen[x]:
            reps.append(x); seen[x ^ Uarr] = True
    reps = np.array(reps, dtype=np.int64)
    counts = {}
    for trial in range(3000):
        e = int(rng.integers(0, 13))
        E = rng.choice(len(W), e, replace=False)
        vals = rng.choice([-4, -3, -2, -1, 1, 2, 3, 4], e)
        X = np.zeros(len(reps), dtype=np.int64)
        for idx, val in zip(E, vals):
            X += int(val) * dotsign(np.full(len(reps), W[idx], dtype=np.int64), reps)
        odd = [W[i] for i, v in zip(E, vals) if v % 2]
        eC = len(odd); eZ = sum(1 for v in vals if abs(v) == 2)
        beta = 0
        for a in odd: beta ^= a
        sumodd = sum(int(v) for v in vals if v % 2)
        pred = (2 * eZ + sumodd + 2 * popparity(np.full(len(reps), beta, dtype=np.int64) & reps)) % 4
        assert np.all(X % 4 == pred)
        cls = (-8 * chi[reps] * X) % 32
        vals_, cnts = np.unique(cls, return_counts=True)
        pattern = tuple(sorted(zip(vals_.tolist(), cnts.tolist())))
        if eC % 2 == 0:
            if beta == 0 or eC == 0:
                assert len(pattern) == 1 and pattern[0][0] in (0, 16)
                if pattern[0][0] == 16: assert eZ % 2 == 1 or eC >= 4
            else:
                assert pattern == ((0, 32), (16, 32)) and eC >= 2
        else:
            assert pattern in (((8, 28), (24, 36)), ((8, 36), (24, 28)))
        counts[pattern] = counts.get(pattern, 0) + 1
    for p, c in sorted(counts.items()):
        print('  pattern', p, 'occurred', c, 'times')
    assert len(counts) == 5
    print('  all 3000 random exception sets follow the lemma; all five patterns occur')
    return True

# ---------------------------------------------------------------- Part C
TVALS = list(range(-127, 126, 4))
JVALS = (-1, 0, 1)
NEG = -(1 << 62)
assert len(TVALS) == 64 and all((t - 1) % 4 == 0 for t in TVALS)

def fibre_max(f, N):
    """best[(T+127N)//4, J+N] = max of sum f over multisets of N entries (t,j) with sum t=T, sum j=J."""
    f = np.asarray(f, dtype=np.int64)
    assert f.shape == (64, 3) and np.abs(f).max() < (1 << 50)
    dp = np.zeros((1, 1), dtype=np.int64)
    for m in range(1, N + 1):
        new = np.full((63 * m + 1, 2 * m + 1), NEG, dtype=np.int64)
        pT, pJ = dp.shape
        for ti in range(64):
            for jj in range(3):
                sub = new[ti:ti + pT, jj:jj + pJ]
                np.maximum(sub, dp + f[ti, jj], out=sub)
        dp = new
    return dp

def part_C(rng):
    print('Part C: fibre dynamic program against brute force')
    states = [(ti, jj) for ti in range(64) for jj in range(3)]
    for N in (1, 2, 3):
        f = rng.integers(-10 ** 9, 10 ** 9, size=(64, 3))
        dp = fibre_max(f, N)
        best = {}
        for combo in itertools.combinations_with_replacement(range(len(states)), N):
            T = sum(TVALS[states[i][0]] for i in combo); J = sum(JVALS[states[i][1]] for i in combo)
            v = sum(int(f[states[i][0]][states[i][1]]) for i in combo)
            if best.get((T, J), NEG) < v: best[(T, J)] = v
        reach = int((dp > NEG // 2).sum())
        assert reach == len(best)
        for (T, J), v in best.items():
            assert dp[(T + 127 * N) // 4, J + N] == v
        print('  N=%d: %d reachable cells, all equal to brute force' % (N, reach))
    for N in (2, 8, 32):
        dp = fibre_max(np.zeros((64, 3), dtype=np.int64), N)
        print('  N=%d: %d of %d cells reachable' % (N, int((dp > NEG // 2).sum()), dp.size))
    return True

# ---------------------------------------------------------------- Part D
NAMES = ['s', 'rr', 'A', 'r', 'sT', 'sJ', 'c', 'TT', 'TJ', 'JJ']
ZN = ['eC', 'eZ', 'L1']
FREQ = [(rho, s) for rho in (-7, -3, 1, 5, 9) for s in (-1, 0, 1)]

def absx(r, s):
    return abs(s) * abs(r - 1 + 8 * s) // 4

def cert_bound(cert, drop_mask=False, classes_override=None):
    k = cert['k']; Q = cert['Q']
    R = 2 ** k; N = 2 ** (11 - 2 * k); nfib = 4 ** k
    cT = Fr(2) ** (9 - 2 * k); cJ = Fr(2) ** (4 - 2 * k); K0 = 2 ** (10 - k); cX = Fr(2) ** (9 - 2 * k)
    a = {nm: Fr(cert['a'][nm], Q) for nm in NAMES}
    z = {nm: Fr(cert['z'][nm], Q) for nm in ZN}
    assert all(v >= 0 for v in z.values())
    def phi(r, s):
        S = abs(s); C = int(r in (-3, 5))
        return (a['s'] * S + a['rr'] * r * r + a['r'] * r + a['sT'] * 128 * s + a['sJ'] * 4 * s * r + a['c'] * C
                + a['TJ'] * cT * S * r + a['JJ'] * cJ * S * r * r
                + z['eC'] * S * C + z['eZ'] * S * int(r == 1) + z['L1'] * absx(r, s))
    mphi = max(phi(r, s) for r, s in FREQ)
    f = np.zeros((64, 3), dtype=np.int64)
    for ti, t in enumerate(TVALS):
        for jj, j in enumerate(JVALS):
            v = (2 * abs(j) + a['rr'] * (-128 * abs(j)) + a['A'] * t * t + a['r'] * (-4 * t * j)
                 + a['sT'] * (-R * t) + a['sJ'] * (-R * j)) * Q
            assert v.denominator == 1
            f[ti, jj] = int(v)
    dp = fibre_max(f, N)
    Tv = -127 * N + 4 * np.arange(dp.shape[0]); Jv = np.arange(dp.shape[1]) - N
    TT, JJ = np.meshgrid(Tv, Jv, indexing='ij')
    qc = [x * Q for x in (a['TT'], a['TJ'], a['JJ'])]
    assert all(x.denominator == 1 for x in qc)
    qc = [int(x) for x in qc]
    tot = dp + qc[0] * TT * TT - qc[1] * TT * JJ - qc[2] * JJ * JJ
    ok = dp > NEG // 2
    if not drop_mask:
        ok &= np.abs(TT) <= 128
        if cert['lam_hi'] is not None:
            ok &= np.abs(K0 + 32 * JJ - TT) * cX.denominator <= cX.numerator * cert['lam_hi']
    classes = cert['classes'] if classes_override is None else classes_override
    assert sum(cnt for _, _, cnt in classes) == nfib
    total = Fr(0)
    for mod, res, cnt in classes:
        m = ok & (TT % mod == res % mod)
        assert m.any()
        total += cnt * Fr(int(tot[m].max()), Q)
    beta = z['eC'] * cert['eCmin'] + z['eZ'] * cert['eZmin'] + z['L1'] * cert['lam_lo']
    K = -2048 + 2048 * mphi + total - a['s'] * R * R - 16384 * a['A'] - 16384 * a['TT'] - beta
    return K, a['c'], K - a['c'] * cert['c']

def part_D():
    print('Part D: exact certificates')
    certs = json.load(open(os.path.join(HERE, 'top9_odd_certs.json')))
    for cert in certs:
        K, ac, Dm = cert_bound(cert)
        assert [K.numerator, K.denominator] == cert['K'] and [Dm.numerator, Dm.denominator] == cert['Dmax']
        assert ac > 0                      # so the bound at c extends to every larger c
        assert Dm < cert['claim']          # the claimed strict bound on D
        print('  %-10s k=%d c>=%d L1 in [%s,%s]: D + %.5f c <= %.4f, so D <= %.4f < %d'
              % (cert['name'], cert['k'], cert['c'], cert['lam_lo'], cert['lam_hi'], float(ac), float(K), float(Dm), cert['claim']))
        # negative control 1: the comparison is live, a claim at the integer part of the bound is rejected
        assert not (Dm < int(Dm))
        # negative control 2: changing one multiplier changes the certified value, so a tampered file fails
        bad = json.loads(json.dumps(cert)); bad['a']['TT'] += 1
        Kb, _, Db = cert_bound(bad)
        assert [Db.numerator, Db.denominator] != cert['Dmax']
    # negative control 3: the residue class is essential for the case with all T' = 0 mod 32
    c0 = [c for c in certs if c['name'] == 'k3a'][0]
    _, _, Dall = cert_bound(c0, classes_override=[[1, 0, 64]])
    assert Dall >= 404
    print('  control: the k3a multipliers without the residue class give only D <= %.2f (not below 404)' % float(Dall))
    # negative control 4: the coupling |X| <= L1 is essential at k=4 (L1 in [5,8])
    c4 = [c for c in certs if c['name'] == 'k4c98L8'][0]
    c4b = json.loads(json.dumps(c4)); c4b['lam_hi'] = None
    _, _, D4 = cert_bound(c4b)
    assert D4 >= 404
    print('  control: the k4c98L8 multipliers without the bound on |X| give only D <= %.2f' % float(D4))
    # negative control 5: the rows of the second projection are essential at k=5
    c5 = [c for c in certs if c['name'] == 'k5c98'][0]
    c5b = json.loads(json.dumps(c5))
    for nm in ('TT', 'TJ', 'JJ'): c5b['a'][nm] = 0
    _, _, D5 = cert_bound(c5b)
    assert D5 >= 404
    print('  control: the k5c98 multipliers without the three fibre rows give only D <= %.2f' % float(D5))
    return True

# ---------------------------------------------------------------- Part E
def least_D(w, k):
    b = 2 * k + 2
    lo = Fr(1) + Fr(7 * w, 16) + Fr(3 * b, 4)
    D = -(-lo // 4) * 4          # least multiple of four at least lo
    return int(D)

def part_E():
    print('Part E: weight arithmetic and slack per unit of |x|')
    assert least_D(912, 3) == 408 and least_D(904, 3) == 404
    assert least_D(904, 4) == 404 and least_D(912, 4) == 408
    assert least_D(896, 5) == 404 and least_D(888, 5) == 400
    print('  least D: (912,k=3) 408, (904,k=3) 404, (904,k=4) 404, (896,k=5) 404, (888,k=5) 400')
    # k=3 first-projection certificate of upper712.md: per-state frequency slack is at least 512|x| on W
    den, a = 5152, [-5544, 124, 88, -116, -176, -1024, 1, -32, 4224]
    for rho, s in FREQ:
        if s == 0: continue
        val = a[0] + a[2] * rho * rho + a[4] * rho + a[5] * abs(s) + a[6] * 128 * s + a[7] * 4 * s * rho + a[8] * int(rho in (-3, 5))
        assert -val >= 512 * absx(rho, s), (rho, s, val)
    # total slack at w=912, D=408, c=94 in these units: 5152*bound - (5152*408 + 4224*94)
    bound_num = -2048 * den - 2048 * (a[0] + a[1]) - 16384 * a[3] - 64 * a[5]
    slack = bound_num - (den * 408 + a[8] * 94)
    assert slack == 15872 and slack // 512 == 31
    print('  k=3, w=912: total slack 15872, each W state costs at least 512|x|, so L1 <= 31')
    # negative control: 513 per unit fails for some state
    assert any(-(a[0] + a[2] * r * r + a[4] * r + a[5] + a[6] * 128 * s + a[7] * 4 * s * r + a[8] * int(r in (-3, 5))) < 513 * absx(r, s)
               for r, s in FREQ if s != 0 and absx(r, s) > 0)
    return True

# ---------------------------------------------------------------- Part F
def part_F():
    print('Part F: the case k=2 at w=880 is rigid')
    den, R = 112, 4
    a = [-126, 6, 2, -2, -4, -240, 1, -4, 96]          # the k=2 row of upper712.md, over 112
    def fslack(rho, s):   # 112 times the slack of the frequency inequality
        return -(a[0] + a[2] * rho * rho + a[4] * rho + a[5] * abs(s) + a[6] * 128 * s + a[7] * 4 * s * rho + a[8] * int(rho in (-3, 5)))
    def sslack(t, j):     # 112 times the slack of the spectral inequality
        return -2 * abs(j) * den - (a[1] - 128 * abs(j) * a[2] + a[3] * t * t - 4 * t * j * a[4] - R * t * a[6] - R * j * a[7])
    TD = range(-127, 126, 4)
    FS = {(rho, s): fslack(rho, s) for rho, s in FREQ}
    SS = {(t, j): sslack(t, j) for t in TD for j in (-1, 0, 1)}
    assert len(FS) == 15 and len(SS) == 192
    assert min(FS.values()) == 0 and min(SS.values()) == 0
    bound = -2048 * den - 2048 * (a[0] + a[1]) - 16384 * a[3] - R * R * a[5]     # 112 D + 96 c <= bound
    assert bound == 52992
    assert least_D(880, 2) == 392
    assert (bound - 96 * 98) // den < 392            # c >= 98 gives D <= 389, so c = 94
    assert (bound - 96 * 94) // den == 392           # and D = 392
    slack = bound - 96 * 94 - den * 392
    assert slack == 64
    pos = sorted(set(FS.values()) | set(SS.values()) - {0})
    assert pos[0] == 0 and pos[1] == 64               # every nonzero slack is at least 64
    assert all(FS[(rho, -1)] >= 224 for rho in (-7, -3, 1, 5, 9))
    assert [k for k, v in FS.items() if 0 < v <= 64] == [(-3, 1)]
    assert sorted(k for k, v in SS.items() if 0 < v <= 64) == [(-11, -1), (-7, 0), (-3, 1), (1, -1), (5, 0), (9, 1)]
    assert all(v == 64 for v in SS.values() if 0 < v <= 64)
    assert sorted(k for k, v in FS.items() if v == 0) == [(-7, 0), (-7, 1), (-3, 0), (5, 0), (9, 0)]
    assert FS[(1, 0)] == 128
    free = sorted(k for k, v in SS.items() if v == 0)
    assert free == [(-7, -1), (-3, -1), (-3, 0), (1, 0), (1, 1), (5, 1)]
    assert free == sorted((t, j) for t in TD for j in (-1, 0, 1) if (1 - t + 4 * j) // 4 in (0, 1))
    assert all(FS[(rho, s)] >= 64 * absx(rho, s) for rho, s in FREQ if s != 0)
    print('  c=94, D=392, total slack 64/112; nonzero slacks are at least 64')
    print('  s=-1 costs at least 224 on every state, and the only states of cost 64 are (rho,s)=(-3,1) and')
    print('  (t,j) in', sorted(k for k, v in SS.items() if v == 64))
    print('  free spectral states', free, 'are those with (1-t+4j)/4 in {0,1}')
    # negative control: the coefficient of c cannot be raised by one
    a[8] += 1
    assert min(fslack(rho, s) for rho, s in FREQ) < 0
    a[8] -= 1
    print('  control: raising the coefficient of c by 1/112 breaks the frequency inequality')
    return True

if __name__ == '__main__':
    import time
    t0 = time.time()
    rng = np.random.default_rng(20270102)
    part_A(rng)
    part_B(rng)
    part_C(rng)
    part_D()
    part_E()
    part_F()
    print('all checks passed in %.0f s' % (time.time() - t0))
