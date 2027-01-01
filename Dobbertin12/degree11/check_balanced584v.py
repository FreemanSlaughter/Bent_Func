"""Exact upper bounds for class I at weight 584 with balanced T. See balanced584v.md.

Adapted from check_balanced576.py. The label is e=(x1, 1+x2+x3+x4+x5) and L=e1 e2.
Needs NumPy 2. Uses integer arithmetic only. Run with assertions enabled."""
from check_bal10 import arrays, product, verify, definitions, wh
from check_r10pairs import rank
from pathlib import Path
from collections import Counter
import json
import numpy as np

X10 = np.arange(1024)
MASK = 30                      # x2+x3+x4+x5
LABEL = (X10 & 1) | ((1 ^ np.bitwise_count(X10 & MASK).astype(int)) & 1) << 1
FLAT = (LABEL == 3).astype(int)


def structure():
    """Independent checks of the model data used by the rows."""
    B, r, d, E = definitions(464)
    wt = np.bitwise_count(X10).astype(int)
    # B=1+sigma3+sigma4 from its algebraic normal form.
    s3 = wt*(wt-1)*(wt-2)//6 % 2
    s4 = wt*(wt-1)*(wt-2)*(wt-3)//24 % 2
    assert np.array_equal(B, 1 ^ s3 ^ s4)
    bit = lambda i: X10 >> (i-1) & 1
    L = bit(1)*(1 ^ bit(2) ^ bit(3) ^ bit(4) ^ bit(5))
    assert np.array_equal(L, FLAT)
    assert B.sum() == 232 and (B ^ L).sum() == 352 and B.sum()+(B ^ L).sum() == 584
    # Lift: m=ceil(wt/2)-1, r0=(-1)^m, G=r0(2m-3), G=1-4B modulo eight.
    m = (wt+1)//2-1
    assert np.array_equal(r, 1-2*(m % 2)) and np.array_equal(d, 2*m-3)
    assert np.all((r*d-(1-4*B)) % 8 == 0)
    assert np.abs(wh(2*m-3)).sum() == 6*1024
    assert np.abs(wh(L)).sum() == 1024 and np.abs(wh(1-2*L)).sum() == 2*1024
    # Polar Q of sigma2 is J-I, its own inverse. Normals n1=x1 and n2=x2+..+x5.
    Q = [1023 ^ (1 << i) for i in range(10)]
    for i in range(10):
        image = 0
        for j in range(10):
            if Q[i] >> j & 1:
                image ^= Q[j]
        assert image == 1 << i
    n1, n2 = 1, MASK
    apply = lambda M, v: sum(1 << i for i in range(10) if (M[i] & v).bit_count() & 1)
    assert (apply(Q, n1) & n2).bit_count() % 2 == 0          # orthogonal normals
    Qp = [Q[i] ^ ((n1 >> i & 1)*n2) ^ ((n2 >> i & 1)*n1) for i in range(10)]
    assert rank(Q) == 10 and rank(Qp) == 10
    # On the common direction space of the labels both polars have rank six.
    W = [v for v in range(1024) if (v & n1).bit_count() % 2 == 0 and (v & n2).bit_count() % 2 == 0]
    basis = []
    for v in W:
        if rank(basis+[v]) > len(basis):
            basis.append(v)
    assert len(basis) == 8
    for M in (Q, Qp):
        gram = [sum(((apply(M, a) & b).bit_count() & 1) << j for j, b in enumerate(basis)) for a in basis]
        assert rank(gram) == 6
    counts = Counter(zip(LABEL.tolist(), B.tolist(), (r*d).tolist()))
    print('Counts of (e,B,G):', sorted(counts.items()))
    return counts


def model():
    st = []
    B0, r, d, E = definitions(464)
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
        for B, G in sorted(set(zip(B0[LABEL == e].tolist(), (r*d)[LABEL == e].tolist()))):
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
    for e, B, G in names:
        eq(y['Z']*(y['e'] == e)*(y['D'] == B)*(y['G'] == G),
           np.count_nonzero((LABEL == e) & (B0 == B) & (r*d == G)))
    for sg in [-1, 1]:
        add(sg*y['dtest'], 6144)
    X = 1-y['Z']
    for d_ in ['D', 'DP']:
        add(-X*y[d_], -232)
        add(X*y[d_], 792)
    return y, rows, y['Z']


y, r, g = model()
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
dX = y['D']*(1-g)
G = y['G']
a += [(-C1, -12)]
a += [(s*(1-2*Hp)*L*y['l'], 1024) for s in [1, -1]]
for coeff in [1, -1]:
    a.append((coeff*L*(1-2*Hp)*y['c'], 1024))
    a.append((coeff*y['l']*y['G'], 6144))

SURVIVOR = (56, 56, 0)
# Quartic weights allowed by reconstruction through eighteen (bal560.md), both signs.
RECONSTRUCTED = {12: (232, 792), 16: (288, 348, 676, 736)}


def triples():
    B, r0, d0, E0 = definitions(464)
    cs = Counter()
    for j in range(2048):
        h = FLAT*((r0 < 0) ^ ((np.bitwise_count(X10 & j) & 1) == 1) ^ (j >> 10))
        key = tuple(int(np.sum(h*((r0*d0) == vv))) for vv in [1, -3, 5])
        cs[key] += 1
    return cs


def oncase(z):
    rr = a.copy()
    for i, f in zip(z, [1, -3, 5]):
        t = Hp*(G == f)
        rr.extend([(t, i), (-t, -i)])
    return rr


def trials(cs):
    def base(rr, o):
        return r+rr, o, g, [1024, 1024]
    yield 'P', base([], P), 128
    yield 'N', base([(P, 0)], N), 64
    yield 'outside H', base([(P, 0), (N, 0), (-pi, -12)], H), 128
    yield 'outside N1', base([(P, 0), (N, 0), (-pi, -12), (H, 0)], Np), 64
    assert len(cs) == 17 and sum(cs.values()) == 2048 and cs[SURVIVOR] == 4
    for z in sorted(cs):
        name = str(z)
        extras = oncase(z)
        if z == SURVIVOR:
            yield name+' E', base(extras, pi), 20
            yield name+' -D', base(extras, -dX), -348
            yield name+' D', base(extras, dX), 676
        else:
            yield name+' energy', (r[:1]+r[2:]+extras, y['s'], g, [1024, 1024]), 1024**2


if __name__ == '__main__':
    structure()
    cs = triples()
    print('Triples of H0 counts at G=1,-3,5 with multiplicities:', sorted(cs.items()))
    specs = list(trials(cs))
    certs = json.loads(Path(__file__).with_name('balanced584v.json').read_text())
    assert len(specs) == len(certs)
    found = {}
    for (label, data, limit), cert in zip(specs, certs):
        val = verify(data, cert)//cert[0]
        print(label, '<=', val, 'required below', limit)
        assert val < limit
        found[label] = val
        # Controls. Without multipliers the local maximum rule does not reach the limit,
        # and some single multiplier cannot be dropped.
        assert verify(data, [1, []]) >= limit
        den, terms = cert
        assert any(verify(data, [den, terms[:k]+terms[k+1:]]) >= limit*den for k in range(len(terms)))
    # Final case. E is even, at most 18, and D avoids every reconstructed weight.
    name = str(SURVIVOR)
    hi_E, lo_D, hi_D = found[name+' E'], -found[name+' -D'], found[name+' D']
    assert hi_E <= 19
    for n, weights in RECONSTRUCTED.items():
        assert all(not lo_D <= w <= hi_D for w in weights)
    print('Survivor', SURVIVOR, ': wt E <=', hi_E, 'and', lo_D, '<= wt D <=', hi_D,
          'avoid the reconstructed weights', RECONSTRUCTED)
    print('All comparisons hold. Class I is excluded at t=1024.')
