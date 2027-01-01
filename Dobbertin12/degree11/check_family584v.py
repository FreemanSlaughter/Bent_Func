"""Balanced comparison for every eight-flat indicator L with orthogonal normals on the
weight-232 core, at all weights from 592. See family584v.md.

The rows and the order of the comparisons are those of check_balanced584v.py.
Needs NumPy 2. Uses integer arithmetic only. Run with assertions enabled."""
from check_bal10 import arrays, product, verify, definitions
from check_r10pairs import rank
from pathlib import Path
from collections import Counter
import json
import numpy as np

X10 = np.arange(1024)
B0, R0, D0, _ = definitions(464)
G0 = R0*D0
Q = [1023 ^ (1 << i) for i in range(10)]       # polar of sigma2, its own inverse


def par(n):
    return np.bitwise_count(X10 & n).astype(int) & 1


def apply(M, v):
    return sum(1 << i for i in range(10) if (M[i] & v).bit_count() & 1)


def flats():
    """All pairs of normals up to coordinate permutations, with both constants.
    Every affine eight-flat is {l1=l2=1} for such a pair."""
    for a in range(1, 11):
        for b in range(a, 11):
            for o in range(max(0, a+b-10), min(a, b)+1):
                if a == b == o:
                    continue
                n1 = (1 << a)-1
                n2 = ((1 << o)-1) | (((1 << (b-o))-1) << a)
                assert n1.bit_count() == a and n2.bit_count() == b and (n1 & n2).bit_count() == o
                for c1 in (0, 1):
                    for c2 in (0, 1):
                        yield (a, b, o, c1, c2), n1, n2, (par(n1) ^ c1) | ((par(n2) ^ c2) << 1)


def orthogonal(n1, n2):
    value = (apply(Q, n1) & n2).bit_count() % 2 == 0
    assert value == ((n1.bit_count()*n2.bit_count()-(n1 & n2).bit_count()) % 2 == 0)
    Qp = [Q[i] ^ ((n1 >> i & 1)*n2) ^ ((n2 >> i & 1)*n1) for i in range(10)]
    assert (rank(Qp) == 10) == value
    if value:
        W = [v for v in range(1024) if (v & n1).bit_count() % 2 == 0 and (v & n2).bit_count() % 2 == 0]
        basis = []
        for v in W:
            if rank(basis+[v]) > len(basis):
                basis.append(v)
        assert len(basis) == 8
        for M in (Q, Qp):
            gram = [sum(((apply(M, u) & v).bit_count() & 1) << j for j, v in enumerate(basis)) for u in basis]
            assert rank(gram) == 6
    return value


def model(lab):
    st = []
    names = []
    for e in range(4):
        M = int(e == 3)
        for A in [0, 1]:
            for a, i in product(range(-18, 19, 4), range(-16, 17, 4)):
                if (a-2+4*(A ^ M)) % 8 or (i-4*A) % 8:
                    continue
                u, v = a-i, a+i
                P = ((v-2+4*M)//8) % 2
                st.append(dict(e=e, vv=((v-2+4*M)//16) % 2, pi=((a-2+4*(A ^ M))//8) % 2, D=A, P=P, DP=A ^ P,
                               u=u, v=v, s=u*u, b=v*v, origin=int(i == 0)))
        L = int(e == 3)
        for B, G in sorted(set(zip(B0[lab == e].tolist(), G0[lab == e].tolist()))):
            names.append((e, B, G))
            for a, b in product(range(-15+4*B, 18, 8), range(-15+4*(L ^ B), 18, 8)):
                c, l = a+b, a-b
                P = ((l-4*L)//8) % 2
                st.append(dict(Z=1, e=e, ll=(l//16) % 2, D=B, G=G, dtest=G*c, P=P, DP=B ^ P, c=c, l=l,
                               s=c*c, b=l*l, os=c*c, ot=l*l))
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
        for n in [0, 1]:
            x = ((y['e'] == e) & (y['Z'] == n)).astype(int)
            eq(x, 256)
            for d_ in ['D', 'DP']:
                add(-y[d_]*x, -32)
                add(y[d_]*x, 224)
    for i in range(4):
        a, b = (i & 1), (i >> 1)
        ch = (-1)**(((y['e'] & 1)*a+(y['e'] >> 1)*b) % 2)
        for j in [-1, 1]:
            add(j*ch*y['v'], 1024)
            add(j*ch*(1-2*(y['e'] == 3))*y['v'], 2048)
    counts = []
    for e, B, G in names:
        n = int(np.count_nonzero((lab == e) & (B0 == B) & (G0 == G)))
        counts.append((int(e), int(B), int(G), n))
        eq(y['Z']*(y['e'] == e)*(y['D'] == B)*(y['G'] == G), n)
    for sg in [-1, 1]:
        add(sg*y['dtest'], 6144)
    X = 1-y['Z']
    for d_ in ['D', 'DP']:
        add(-X*y[d_], -232)
        add(X*y[d_], 792)
    return y, rows, counts


def trials(lab):
    """Yield (name, data, limit) in the order of the argument, and the signature of the case."""
    y, r, counts = model(lab)
    g = y['Z']
    flat = (lab == 3).astype(int)
    P = y['P']*(1-g)
    H = y['P']*g*(y['e'] != 3)
    N = y['vv']
    Np = y['ll']*(y['e'] != 3)
    pi = y['pi']
    a = [(P, 0), (N, 0), (H, 0), (Np, 0), (-pi, -12)]
    L = (y['e'] == 3)*1
    Hp = y['P']*g
    B1 = g*(y['D'] ^ Hp)
    C1 = g*(((1-2*L)*y['c']-2+8*B1)//16 % 2)
    G = y['G']
    a += [(-C1, -12)]
    a += [(s*(1-2*Hp)*L*y['l'], 1024) for s in [1, -1]]
    for coeff in [1, -1]:
        a.append((coeff*L*(1-2*Hp)*y['c'], 1024))
        a.append((coeff*y['l']*y['G'], 6144))
    cs = Counter()
    for j in range(2048):
        h = flat*((R0 < 0) ^ ((np.bitwise_count(X10 & j) & 1) == 1) ^ (j >> 10))
        cs[tuple(int(np.sum(h*(G0 == vv))) for vv in [1, -3, 5])] += 1

    def base(rr, o):
        return r+rr, o, g, [1024, 1024]
    out = [('P', base([], P), 128), ('N', base([(P, 0)], N), 64),
           ('E', base([(P, 0), (N, 0)], pi), 12),
           ('outside H', base([(P, 0), (N, 0), (-pi, -12)], H), 128),
           ('outside N1', base([(P, 0), (N, 0), (-pi, -12), (H, 0)], Np), 64)]
    for z in sorted(cs):
        rr = a.copy()
        for i, f in zip(z, [1, -3, 5]):
            t = Hp*(G == f)
            rr.extend([(t, i), (-t, -i)])
        out.append((str(z)+' energy', (r[:1]+r[2:]+rr, y['s'], g, [1024, 1024]), 1024**2))
    signature = json.dumps([counts, sorted(cs.items())])
    return out, signature


def check(specs, certs):
    """Verify one chain. It ends either with wt E<12 or with every triple below the energy."""
    names = [name for name, _, _ in specs]
    result = {}

    def passed(k):
        name, data, limit = specs[k]
        cert = certs.get(name)
        if cert is None:
            return False
        val = verify(data, cert)//cert[0]
        if val >= limit:
            return False
        den, terms = cert
        assert verify(data, [1, []]) >= limit
        assert any(verify(data, [den, terms[:j]+terms[j+1:]]) >= limit*den for j in range(len(terms)))
        result[name] = val
        return True
    assert passed(names.index('P')) and passed(names.index('N'))
    if passed(names.index('E')):
        return 'wt E <= %d, below the floor twelve' % result['E'], result
    assert passed(names.index('outside H')) and passed(names.index('outside N1'))
    worst = 0
    for k in range(5, len(specs)):
        assert passed(k)
        worst = max(worst, result[names[k]])
    return '%d triples, energy at most %d' % (len(specs)-5, worst), result


if __name__ == '__main__':
    certs = json.loads(Path(__file__).with_name('family584v.json').read_text())
    weights = Counter()
    seen = {}
    total = 0
    for key, n1, n2, lab in flats():
        if not orthogonal(n1, n2):
            continue
        total += 1
        flat = (lab == 3).astype(int)
        w = int(B0.sum()+(B0 ^ flat).sum())
        weights[w] += 1
        if w < 592:
            assert w in (560, 576, 584)
            continue
        specs, signature = trials(lab)
        if signature not in seen:
            outcome, result = check(specs, certs[signature])
            seen[signature] = (w, key, outcome, result)
            print('w', w, 'first case', key, ':', 'wt P <=', result['P'], ', wt N <=', result['N'], ',', outcome)
    print('Cases with orthogonal normals by weight:', sorted(weights.items()), 'total', total)
    assert set(weights) == {560, 576, 584, 592, 600, 608, 616, 624, 632, 656}
    assert len(seen) == len(certs)
    print('Every case of weight at least 592 is excluded at t=1024, with', len(seen), 'distinct row sets.')
