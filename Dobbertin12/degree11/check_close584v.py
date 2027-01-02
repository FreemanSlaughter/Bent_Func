"""Scenario reduction for classes II and III at weight 584 with balanced T.

See close584v.md. A scenario is the restriction of H'+q0 to the points of L=1. It is an affine
word plus an odd set of labels. The program lists the scenarios, checks that the coordinate
symmetries of the model permute them, and verifies an integer certificate of infeasibility for
one scenario in every orbit except the listed survivors.

Needs NumPy 2. Uses integer arithmetic only. Run with assertions enabled."""
from check_bal10 import arrays, product, verify
import check_bal23_584v as M
from pathlib import Path
import json
import sys
import numpy as np

X10 = np.arange(1024)
GEN = {2: [[(1, 2)], [(2, 3)], [(4, 5)], [(5, 6)], [(7, 8)], [(8, 9)], [(9, 10)], [(1, 4), (2, 5), (3, 6)]],
       3: [[(1, 2)], [(2, 3)], [(3, 4)], [(4, 5)], [(7, 8)], [(9, 10)], [(7, 9), (8, 10)]]}
# Orbits without a certificate, as (slope mask, pattern on the labels of L=1 in increasing order).
SURVIVORS = {2: {(1, (0, 0, 0, 1, 1, 1)): 6, (1, (1, 1, 0, 1, 1, 1)): 2},
             3: {(1, (1, 0, 1, 1, 1, 1)): 1}}


def par(mask):
    return np.bitwise_count(X10 & mask).astype(np.int64) & 1


def setup(cls):
    """Scenarios, their orbits under the coordinate symmetries, and the data of the class."""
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
        for e in range(16):
            assert len(set(label[gx[label == e]].tolist())) == 1
        image = {}
        for m, kap in scen:
            full = np.zeros(1024, dtype=np.uint8)
            full[support] = np.frombuffer(word(m, kap), dtype=np.uint8)
            image[(m, kap)] = table[full[gx][support].tobytes()]
        assert sorted(image.values()) == sorted(scen)
        perms.append(image)
    orbit = {}
    orbits = []
    for s in scen:
        if s in orbit:
            continue
        members = [s]
        seen = {s}
        for x in members:
            for image in perms:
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
    return ones, orbits, orbit, described


def model(cls, mask, kappa):
    """Rows of check_bal23_584v.py with wt P=64, the Z types refined by q0 and t=mask.x,
    H' prescribed by the scenario, and the exact character rows of close584v.md.
    The local states are grouped by label on the X side and by exact type on the Z side,
    so the counts are carried by the group sizes and need no rows."""
    B0, r, d, Lw, label, forms, bound = M.data(cls)
    Gw = r*d
    q0w = (r < 0).astype(int)
    tw = par(mask)
    value = {e: int(Lw[label == e][0]) for e in range(16)}
    ones = [e for e in range(16) if value[e]]
    kap = dict(zip(ones, kappa))
    st = []
    sizes = []
    for e in range(16):
        Mv = value[e]
        # Group of the X states of this label. It holds 64 points.
        for A in [0, 1]:
            for a, i in product(range(-18, 19, 4), range(-16, 17, 4)):
                if (a-2+4*(A ^ Mv)) % 8 or (i-4*A) % 8:
                    continue
                u, v = a-i, a+i
                P = ((v-2+4*Mv)//8) % 2
                st.append(dict(g=len(sizes), e=e, M=Mv, D=A, P=P, DP=A ^ P, u=u, v=v, s=u*u, b=v*v,
                               origin=int(i == 0)))
        sizes.append(64)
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
        ch = 1-2*(np.bitwise_count(y['e'] & k).astype(np.int64) & 1)
        assert set(ch.tolist()) <= {1, -1}
        ab(ch*y['v'], 1024)
        ab(ch*(1-2*Mm)*y['v'], 4096)
        for f in ['u', 'c', 'l']:
            ab(ch*(1-2*Mm)*y[f], 8192)
        for tt in ([0, 1] if mask else [0]):
            ch2 = ch*(1-2*(y['t']*tt).astype(np.int64))
            ab(ch2*y['rc'], 1024)
            ab(ch2*y['rl'], 1024)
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


def key(m, kap):
    return '%d:%s' % (m, ''.join(map(str, kap)))


def main():
    certs = json.loads(Path(__file__).with_name('close584v.json').read_text())
    for cls in (2, 3):
        name = 'II' if cls == 2 else 'III'
        ones, orbits, orbit, described = setup(cls)
        assert described == sorted(s for s in orbit if orbit[s] in SURVIVORS[cls])
        store = certs[str(cls)]
        assert len(store) == len(orbits)-len(SURVIVORS[cls])
        excluded = 0
        worst = None
        first = True
        for rep, n in orbits:
            if rep in SURVIVORS[cls]:
                assert n == SURVIVORS[cls][rep] and key(*rep) not in store
                continue
            cert = store[key(*rep)]
            cert = [cert[0], [tuple(t) for t in cert[1]]]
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
        # the same rows, do not give a negative value on a surviving scenario.
        for rep in SURVIVORS[cls]:
            data = model(cls, *rep)
            others = [key(*s) for s, n in orbits if s[0] == rep[0] and s not in SURVIVORS[cls]]
            assert len(others) >= 3
            for name_ in others:
                assert fast(data, [store[name_][0], [tuple(t) for t in store[name_][1]]]) >= 0
        left = sum(SURVIVORS[cls].values())
        assert excluded+left == 2048
        print('Class', name, 'labels of L=1:', ones, 'orbits', len(orbits), 'with zero slope',
              sum(1 for rep, n in orbits if rep[0] == 0))
        print('  certificates', len(store), 'scenarios excluded', excluded, 'of 2048, largest value', worst)
        for rep, n in sorted(SURVIVORS[cls].items()):
            print('  not excluded: slope mask', rep[0], 'pattern', ''.join(map(str, rep[1])), 'orbit size', n,
                  'members', sorted(key(*s) for s in orbit if orbit[s] == rep))
        assert all(rep[0] for rep in SURVIVORS[cls])
    print('All certificates hold.')


if __name__ == '__main__':
    main()
