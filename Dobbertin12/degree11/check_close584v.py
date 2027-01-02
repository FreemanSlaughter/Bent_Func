"""Classes II and III at weight 584 with balanced T: the digit H' on L=1, and the label of P.

See close584v.md. A scenario is the restriction of H'+q0 to the points of L=1. It is an affine
word plus an odd set of labels. The program lists the scenarios, checks that the coordinate
symmetries of the model permute them, and verifies an integer certificate of infeasibility for
one scenario in every orbit except the listed ones. For the listed scenarios it then fixes the
label of P as well, adds the joint rows of the sum channel, and verifies the certificates that
are stored for these cases.

Needs NumPy 2. Uses integer arithmetic only. Run with assertions enabled."""
from check_bal10 import arrays, product, verify
import check_bal23_584v as M
from pathlib import Path
import json
import numpy as np

X10 = np.arange(1024)
GEN = {2: [[(1, 2)], [(2, 3)], [(4, 5)], [(5, 6)], [(7, 8)], [(8, 9)], [(9, 10)], [(1, 4), (2, 5), (3, 6)]],
       3: [[(1, 2)], [(2, 3)], [(3, 4)], [(4, 5)], [(7, 8)], [(9, 10)], [(7, 9), (8, 10)]]}
# Orbits without a certificate in the first step, as (slope mask, pattern on the labels of L=1
# in increasing order), with their sizes.
LISTED = {2: {(1, (0, 0, 0, 1, 1, 1)): 6, (1, (1, 1, 0, 1, 1, 1)): 2},
          3: {(1, (1, 0, 1, 1, 1, 1)): 1}}
# Number of pairs (listed scenario, label of P) without a certificate after the second step.
LEFT = {2: 0, 3: 16}


def par(mask):
    return np.bitwise_count(X10 & mask).astype(np.int64) & 1


def setup(cls):
    """Scenarios, the action of the generators on scenarios and labels, and the orbits."""
    B, r, d, L, label, forms, bound = M.data(cls)
    ones = [e for e in range(16) if L[label == e][0] == 1]
    assert len(ones) == 6 and np.array_equal(L, np.isin(label, ones).astype(int))
    # The six labels sum to zero, so every affine word of the label has even weight on them.
    x = 0
    for e in ones:
        x ^= e
    assert x == 0
    span = [0]
    for f in forms:
        span += [s ^ f for s in span]
    reps = sorted(set(min(m ^ s for s in span) for m in range(1024)))
    assert len(reps) == 64 and reps[0] == 0
    support = np.flatnonzero(L)
    index = {e: k for k, e in enumerate(ones)}
    slot = np.array([index.get(int(e), 0) for e in label])

    def word(m, kappa):
        return ((par(m) ^ np.array(kappa)[slot])[support]).astype(np.uint8).tobytes()
    odd = [tuple((pat >> k) & 1 for k in range(6)) for pat in range(64) if pat.bit_count() % 2]
    scen = [(m, kap) for m in reps for kap in odd]
    table = {word(m, kap): (m, kap) for m, kap in scen}
    assert len(table) == len(scen) == 2048
    # Completeness: every affine word plus an odd set of labels of L=1 is one of the scenarios.
    for m in range(1024):
        for kap in odd:
            assert word(m, kap) in table
            assert word(m, tuple(1-k for k in kap)) in table
    # The generators fix B, the lift, and L, and permute the labels and the scenarios.
    perms = []
    for cyc in GEN[cls]:
        sigma = list(range(10))
        for a, b in cyc:
            sigma[a-1], sigma[b-1] = sigma[b-1], sigma[a-1]
        gx = np.zeros(1024, dtype=np.int64)
        for i in range(10):
            gx |= ((X10 >> i) & 1) << sigma[i]
        assert sorted(gx.tolist()) == list(range(1024))
        for w in (B, r, d, L):
            assert np.array_equal(w[gx], w)
        # The indicator of the label e composed with the generator is the indicator of back[e].
        back = {}
        for e in range(16):
            vals = set(label[gx[label == e]].tolist())
            assert len(vals) == 1
            back[vals.pop()] = e
        assert sorted(back) == list(range(16))
        assert all(np.array_equal(label[gx] == e, label == back[e]) for e in range(16))
        image = {}
        for m, kap in scen:
            full = np.zeros(1024, dtype=np.uint8)
            full[support] = np.frombuffer(word(m, kap), dtype=np.uint8)
            image[(m, kap)] = table[full[gx][support].tobytes()]
        assert sorted(image.values()) == sorted(scen)
        perms.append((image, back))
    orbit = {}
    orbits = []
    for s in scen:
        if s in orbit:
            continue
        members = [s]
        seen = {s}
        for x in members:
            for image, back in perms:
                y = image[x]
                if y not in seen:
                    seen.add(y)
                    members.append(y)
        rep = min(seen)
        for x in seen:
            orbit[x] = rep
        orbits.append((rep, len(seen)))
    assert sum(n for _, n in orbits) == 2048
    # The scenarios described in close584v.md, found from their words on L=1.
    nae = lambda a, c, e: ((M.bit(a)+M.bit(c)+M.bit(e)) % 3 != 0).astype(int)
    if cls == 2:
        described = [par(lam) ^ nae(4, 5, 6) for lam in (1, 2, 4, 7)]
        described += [par(lam) ^ nae(1, 2, 3) for lam in (8, 16, 32, 56)]
    else:
        described = [par(31) ^ (label == 0)]
    described = sorted(table[w[support].astype(np.uint8).tobytes()] for w in described)
    return ones, orbits, orbit, described, perms


def shift(cls, kappa, estar):
    """The label character k1 of the sum channel comparison for a scenario pattern and a label of P.

    Write the pattern as 1_A + k0.e + c on L=1 and phi = k2.e + c2, so M = L + phi modulo two.
    On the sixteen labels form 2 - 4M + 4L + 8 1_estar + 8 1_A with integer indicators. This is
    v + Z0 + Z1 modulo sixteen. Its integer multilinear coefficients of order at least three
    vanish modulo sixteen exactly when k0 + k2 = k1, for one value k1 that depends only on the
    pattern and the label. All 2^10 choices of (k0, c, k2, c2) are tried."""
    B, r, d, L, label, forms, bound = M.data(cls)
    value = [int(L[label == e][0]) for e in range(16)]
    ones = [e for e in range(16) if value[e]]
    kap = dict(zip(ones, kappa))

    def dot(a, e):
        return (a & e).bit_count() & 1

    def high(f):
        g = list(f)
        for i in range(4):
            for e in range(16):
                if e >> i & 1:
                    g[e] -= g[e ^ (1 << i)]
        return all(g[e] % 16 == 0 for e in range(16) if e.bit_count() >= 3)
    good = set()
    for k0 in range(16):
        for c in (0, 1):
            A = [value[e] & (kap.get(e, 0) ^ c ^ dot(k0, e)) for e in range(16)]
            assert sum(A) % 2 == 1
            for k2 in range(16):
                for c2 in (0, 1):
                    Mw = [value[e] ^ c2 ^ dot(k2, e) for e in range(16)]
                    if high([2-4*Mw[e]+4*value[e]+8*int(e == estar)+8*A[e] for e in range(16)]):
                        good.add((k0, c, k2, c2))
    sums = {k0 ^ k2 for k0, c, k2, c2 in good}
    assert len(sums) == 1
    k1 = sums.pop()
    assert len(good) == 64 and all((k0, c, k0 ^ k1, c2) in good for k0 in range(16) for c in (0, 1) for c2 in (0, 1))
    return k1


def selftest(cls):
    """The frequency bookkeeping of the character rows, tested on the transform of a random
    Boolean function of twelve bits. Every such function has the two complementary channels,
    and its sum C0+C1 has the coefficient divisibility, so the identities below must hold
    exactly. With a wrong label character the comparison of the sum channel must fail."""
    B, r, d, L, label, forms, bound = M.data(cls)
    rng = np.random.default_rng(584+cls)
    W = 1-2*rng.integers(0, 2, 4096).astype(np.int64)
    for i in range(12):
        q = W.reshape((-1, 2, 1 << i))
        x = q[:, 0, :].copy()
        q[:, 0, :] += q[:, 1, :]
        q[:, 1, :] = x-q[:, 1, :]
    # Four times Z on frequency bit 11 equal to zero and four times X on the other coset.
    Z0, Z1, X0, X1 = W[:1024], W[1024:2048], W[2048:3072], W[3072:]
    # Coefficients of order k of C0+C1 are divisible by 2^(k+1) for k<10 and by 2^10 for k=10.
    # Here all values carry the factor four. In particular order three and higher vanish
    # modulo sixteen, and no higher power of two works in general.
    g = (X0+X1+Z0+Z1).copy()
    for i in range(10):
        q = g.reshape((-1, 2, 1 << i))
        q[:, 1, :] -= q[:, 0, :]
    order = np.bitwise_count(X10).astype(int)
    assert all(np.all(g[order == k] % (4 << min(k+1, 10)) == 0) for k in range(1, 11))
    assert np.all(g[order >= 3] % 64 == 0) and np.any(g[order == 3] % 128)
    sign = lambda k: 1-2*(np.bitwise_count(label & k).astype(np.int64) & 1)
    fails = 0
    for trial in range(8):
        mask = int(rng.integers(0, 1024)) if trial else 0
        k0, k2 = int(rng.integers(0, 16)), int(rng.integers(0, 16))
        c0, c2 = int(rng.integers(0, 2)), int(rng.integers(0, 2))
        t = par(mask)
        R = r*(1-2*t)*sign(k0)*(1-2*c0)            # (-1)^q with q = q0 + mask.x + k0.e + c0
        phi = sign(k2)*(1-2*c2)
        v, u = phi*(X0+X1), phi*(-R*(X0-X1))       # the X entries of the model carry the sign of phi
        c, l = R*(Z0-Z1), R*(Z0+Z1)
        for k in range(16):
            for tt in ([0, 1] if mask else [0]):
                same = 1-2*t*tt
                other = 1-2*t*(1-tt) if mask else 1
                for f in (r*c, r*l, r*u, v):
                    assert abs(int((sign(k)*same*f).sum())) in (0, 4096)
                xs = abs(int((sign(k)*same*v).sum()))
                assert xs+abs(int((sign(k ^ k0 ^ k2)*other*r*l).sum())) == 4096
                fails += any(xs+abs(int((sign(k ^ k0 ^ k2 ^ delta)*other*r*l).sum())) != 4096
                             for delta in range(1, 16))
    assert fails > 0


def model(cls, mask, kappa, estar=None, k1=None):
    """Rows of check_bal23_584v.py with wt P=64, the Z types refined by q0 and t=mask.x,
    H' prescribed by the scenario, and the exact character rows of close584v.md.
    The local states are grouped by label on the X side and by exact type on the Z side,
    so the counts are carried by the group sizes and need no rows.

    With estar given, P is the indicator of that label, the X side is also grouped by
    (label, q0, t), and the sum channel rows compare the two sides at one frequency.
    The argument k1 replaces the label character of that comparison. It is used for a control."""
    B0, r, d, Lw, label, forms, bound = M.data(cls)
    Gw = r*d
    q0w = (r < 0).astype(int)
    tw = par(mask)
    value = {e: int(Lw[label == e][0]) for e in range(16)}
    ones = [e for e in range(16) if value[e]]
    kap = dict(zip(ones, kappa))
    joint = estar is not None
    if joint and k1 is None:
        k1 = shift(cls, kappa, estar)
    st = []
    sizes = []
    for e in range(16):
        Mv = value[e]
        xtypes = sorted(set(zip(q0w[label == e].tolist(), tw[label == e].tolist()))) if joint else [(0, 0)]
        for q0, t in xtypes:
            # Group of X states. Without estar it is the whole label.
            r0 = 1-2*q0
            for A in [0, 1]:
                for a, i in product(range(-18, 19, 4), range(-16, 17, 4)):
                    if (a-2+4*(A ^ Mv)) % 8 or (i-4*A) % 8:
                        continue
                    u, v = a-i, a+i
                    P = ((v-2+4*Mv)//8) % 2
                    if joint and P != int(e == estar):
                        continue
                    st.append(dict(g=len(sizes), e=e, M=Mv, t=t, D=A, P=P, DP=A ^ P, u=u, v=v, ru=r0*u,
                                   s=u*u, b=v*v, origin=int(i == 0)))
            sizes.append(np.count_nonzero((label == e) & (q0w == q0) & (tw == t)) if joint else 64)
        L = Mv
        types = sorted(set(zip(B0[label == e].tolist(), Gw[label == e].tolist(),
                               q0w[label == e].tolist(), tw[label == e].tolist())))
        for B, G, q0, t in types:
            # Group of the Z states of this type, with its exact number of points.
            r0 = 1-2*q0
            for a, b in product(range(-15+4*B, 18, 8), range(-15+4*(L ^ B), 18, 8)):
                c, l = a+b, a-b
                P = ((l-4*L)//8) % 2
                if P != ((q0 ^ t ^ kap[e]) if L else 0):
                    continue
                st.append(dict(g=len(sizes), Z=1, e=e, M=Mv, D=B, G=G, q0=q0, t=t, dtest=G*c, ltest=G*l,
                               rc=r0*c, rl=r0*l, P=P, DP=B ^ P, c=c, l=l, s=c*c, b=l*l, os=c*c))
            sizes.append(np.count_nonzero((label == e) & (B0 == B) & (Gw == G) & (q0w == q0) & (tw == t)))
    assert sum(sizes) == 2048
    y = arrays(st)
    assert set(y['g'].tolist()) == set(range(len(sizes)))
    Z = y['Z']
    X = 1-Z
    Mm = y['M']
    rows = []

    def add(a, b):
        rows.append((a, int(b)))

    def eq(a, b):
        add(a, b)
        add(-a, -b)

    def ab(a, b):
        add(a, b)
        add(-a, b)

    def sign(k):
        ch = 1-2*(np.bitwise_count(y['e'] & k).astype(np.int64) & 1)
        assert set(ch.tolist()) <= {1, -1}
        return ch
    eq(y['s'], 1024**2)
    eq(y['b'], 1024**2)
    for s in (-1, 1):
        add(s*y['v'], 1024)
        add(y['c']+s*y['u'], 32768)
        add(s*32*y['u']+y['os'], 1024**2)
    add(32*y['c']-y['os'], 0)
    add(-y['origin'], -1)
    for e in range(16):
        for n in [0, 1]:
            x = ((y['e'] == e) & (Z == n)).astype(int)
            for name in ['D', 'DP']:
                add(-y[name]*x, -8)
                add(y[name]*x, 56)
    for k in range(16):
        ch = sign(k)
        if not joint:
            ab(ch*y['v'], 1024)
        ab(ch*(1-2*Mm)*y['v'], 4096)
        for f in ['u', 'c', 'l']:
            ab(ch*(1-2*Mm)*y[f], 8192)
        for tt in ([0, 1] if mask else [0]):
            same = 1-2*(y['t']*tt).astype(np.int64)
            other = 1-2*(y['t']*(1-tt)).astype(np.int64) if mask else 1
            ab(ch*same*y['rc'], 1024)
            if not joint:
                ab(ch*same*y['rl'], 1024)
            else:
                ab(ch*same*y['ru'], 1024)
                # Sum channel at one frequency: v on the X side against R l on the Z side.
                for s1 in (-1, 1):
                    for s2 in (-1, 1):
                        add(s1*ch*same*y['v']+s2*sign(k ^ k1)*other*y['rl'], 1024)
    ab(y['dtest'], bound*1024)
    ab(y['ltest'], bound*1024)
    eq(y['P']*X, 64)
    return rows, y['Z']*0, y['g'], sizes


def fast(data, cert):
    """The value of verify(data, cert), computed with 64-bit integers after a range check."""
    rows, obj, grp, sz = data
    den, terms = cert
    assert isinstance(den, int) and den > 0 and not np.any(obj)
    assert all(isinstance(i, int) and isinstance(x, int) and x >= 0 for i, x in terms)
    lhs = np.zeros(len(grp), dtype=np.int64)
    size = 0
    total = 0
    for i, x in terms:
        a, b = rows[i]
        size += x*int(np.abs(a).max())
        total += x*b
        lhs -= x*a
    assert size < 2**62
    return total+sum(int(n)*int(lhs[grp == j].max()) for j, n in enumerate(sz))


def key(m, kap, estar=None):
    return '%d:%s' % (m, ''.join(map(str, kap)))+('' if estar is None else ':%d' % estar)


def load(store, name):
    den, terms = store[name]
    return [den, [tuple(t) for t in terms]]


def main():
    if not __debug__:
        raise SystemExit('run without -O: the checks are assertions')
    certs = json.loads(Path(__file__).with_name('close584v.json').read_text())
    for cls in (2, 3):
        name = 'II' if cls == 2 else 'III'
        selftest(cls)
        ones, orbits, orbit, described, perms = setup(cls)
        listed = sorted(s for s in orbit if orbit[s] in LISTED[cls])
        assert described == listed
        store = certs[str(cls)]
        assert len(store) == len(orbits)-len(LISTED[cls])
        excluded = 0
        worst = None
        first = True
        for rep, n in orbits:
            if rep in LISTED[cls]:
                assert n == LISTED[cls][rep] and key(*rep) not in store
                continue
            cert = load(store, key(*rep))
            data = model(cls, *rep)
            val = fast(data, cert)
            assert val < 0
            if first:
                # Controls: the slow routine agrees, and the comparison can fail.
                assert verify(data, cert) == val
                assert verify(data, [1, []]) == 0
                assert any(fast(data, [cert[0], cert[1][:k]+cert[1][k+1:]]) >= 0 for k in range(len(cert[1])))
                first = False
            worst = val if worst is None else max(worst, val)
            excluded += n
        # Control: the certificates of the other scenarios with the same slope mask, which use
        # the same rows, do not give a negative value on a listed scenario.
        for rep in LISTED[cls]:
            data = model(cls, *rep)
            others = [key(*s) for s, n in orbits if s[0] == rep[0] and s not in LISTED[cls]]
            assert len(others) >= 3
            for name_ in others:
                assert fast(data, load(store, name_)) >= 0
        assert excluded+len(listed) == 2048
        print('Class', name, 'labels of L=1:', ones, 'orbits', len(orbits), 'with zero slope',
              sum(1 for rep, n in orbits if rep[0] == 0))
        print('  first step: certificates', len(store), 'scenarios excluded', excluded,
              'of 2048, largest value', worst)
        for rep, n in sorted(LISTED[cls].items()):
            print('  listed: slope mask', rep[0], 'pattern', ''.join(map(str, rep[1])), 'orbit size', n,
                  'members', sorted(key(*s) for s in orbit if orbit[s] == rep))
        assert all(rep[0] for rep in LISTED[cls])
        # Second step: pairs (listed scenario, label of P), with the joint rows of the sum channel.
        store = certs['%dj' % cls]
        pairs = {(s, e) for s in listed for e in range(16)}
        done = set()
        worst = None
        controls = 0
        for name_ in sorted(store):
            m, kap, e = name_.split(':')
            s = (int(m), tuple(int(c) for c in kap))
            e = int(e)
            assert (s, e) in pairs and name_ == key(*s, e)
            cert = load(store, name_)
            data = model(cls, *s, e)
            val = fast(data, cert)
            assert val < 0
            if controls < 2:
                assert verify(data, cert) == val
                assert verify(data, [1, []]) == 0
                assert any(fast(data, [cert[0], cert[1][:k]+cert[1][k+1:]]) >= 0 for k in range(len(cert[1])))
                # Control: the same multipliers fail when the comparison uses another label character.
                k1 = shift(cls, s[1], e)
                wrong = sum(fast(model(cls, *s, e, k1 ^ delta), cert) >= 0 for delta in range(1, 16))
                assert wrong >= 1
                controls += 1
            worst = val if worst is None else max(worst, val)
            done.add((s, e))
        # Close the certified pairs under the generators.
        queue = list(done)
        for s, e in queue:
            for image, back in perms:
                y = (image[s], back[e])
                assert y in pairs
                if y not in done:
                    done.add(y)
                    queue.append(y)
        left = sorted(pairs-done)
        print('  second step: certificates', len(store), 'pairs (scenario, label of P) excluded', len(done),
              'of', len(pairs), 'largest value', worst)
        assert len(left) == LEFT[cls]
        if left:
            print('  not excluded:', ' '.join(key(*s, e) for s, e in left))
        else:
            print('  No pair is left. Class', name, 'is excluded at t=1024.')
    print('All certificates hold.')


if __name__ == '__main__':
    main()
