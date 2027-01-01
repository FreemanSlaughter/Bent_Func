"""Certified necessary conditions for classes II and III at weight 584 with balanced T.

See balanced584v.md. The rows follow check_bal544.py, imposed on each of the sixteen labels.
Needs NumPy 2. Uses integer arithmetic only. Run with assertions enabled."""
from check_bal10 import arrays, product, verify, definitions, wh
from check_r10pairs import rank
from pathlib import Path
import json
import numpy as np

X10 = np.arange(1024)
bit = lambda i: X10 >> (i-1) & 1


def polar(word):
    """Rows of the polar of a ten-bit word of degree at most two."""
    word = np.asarray(word)
    rows = []
    for i in range(10):
        row = 0
        for j in range(10):
            if (int(word[(1 << i) ^ (1 << j)]) ^ int(word[1 << i]) ^ int(word[1 << j]) ^ int(word[0])) & 1 and i != j:
                row |= 1 << j
        rows.append(row)
    # A word has degree at most two exactly when all second differences are constant.
    for i in range(10):
        for j in range(i):
            diff = word ^ word[X10 ^ (1 << i)] ^ word[X10 ^ (1 << j)] ^ word[X10 ^ (1 << i) ^ (1 << j)]
            assert len(set(diff.tolist())) == 1
    return rows


def apply(M, v):
    return sum(1 << i for i in range(10) if (M[i] & v).bit_count() & 1)


def kernel(M):
    return [v for v in range(1024) if apply(M, v) == 0]


def span_basis(vectors):
    basis = []
    for v in vectors:
        if v and rank(basis+[v]) > len(basis):
            basis.append(v)
    return basis


def data(cls):
    """Core B, lift (r,d), radical difference L, and label on the sixteen cosets of rad pol L."""
    if cls == 2:
        B, r, d, E = definitions(464)
        nae = lambda a, c, e: ((a+c+e) % 3 != 0).astype(int)
        L = nae(bit(1), bit(2), bit(3)) ^ nae(bit(4), bit(5), bit(6))
        forms = [3, 5, 24, 40]                     # x1+x2, x1+x3, x4+x5, x4+x6
        bound = 6
    else:
        B, r, d, E = definitions(520)
        s = sum(bit(i) for i in range(1, 6))
        L = 1 ^ (s*(s-1)//2 % 2)
        forms = [17, 18, 20, 24]                   # x_i+x5 for i=1..4
        bound = 7
    label = sum((np.bitwise_count(X10 & f).astype(int) & 1) << k for k, f in enumerate(forms))
    return B, r, d, L, label, forms, bound


def structure(cls):
    B, r, d, L, label, forms, bound = data(cls)
    G = r*d
    assert B.sum()+(B ^ L).sum() == 584 and L.sum() == 384
    assert np.all((G-(1-4*B)) % 8 == 0)
    assert np.abs(wh(d)).sum() == bound*1024
    q0 = (r < 0).astype(int)
    Q = polar(q0)
    PL = polar(L)
    QP = [a ^ b for a, b in zip(Q, PL)]
    assert rank(Q) == 10 and rank(PL) == 4 and rank(QP) == 6
    U, K = kernel(PL), kernel(QP)
    assert len(U) == 64 and len(K) == 16 and set(U) & set(K) == {0}
    assert all((apply(Q, u) & k).bit_count() % 2 == 0 for u in span_basis(U) for k in span_basis(K))
    # The labels are the cosets of U, and L is a function of the label with six ones.
    assert all(label[u] == 0 for u in U) and len(set(label.tolist())) == 16
    assert all(np.array_equal(label[X10 ^ u], label) for u in span_basis(U))
    value = {}
    for e in range(16):
        vals = set(L[label == e].tolist())
        assert len(vals) == 1 and np.count_nonzero(label == e) == 64
        value[e] = vals.pop()
    assert sum(value.values()) == 6
    # A nonconstant affine bit on the labels has at least four ones on L=0.
    zero = [e for e in range(16) if value[e] == 0]
    for mask in range(1, 16):
        for c in range(2):
            assert sum(((mask & e).bit_count() % 2) ^ c for e in zero) >= 4
    # Q restricted to U is nonsingular, so every label section has fourth part of rank six.
    bu = span_basis(U)
    assert len(bu) == 6
    gram = [sum(((apply(Q, a) & b).bit_count() & 1) << j for j, b in enumerate(bu)) for a in bu]
    assert rank(gram) == 6
    sections = sorted((value[e], int(B[label == e].sum())) for e in range(16))
    print('Class', 'II' if cls == 2 else 'III', 'label sections (L, wt B):', sections)
    return B, G, L, label, value, bound


def model(cls):
    B0, Gw, Lw, label, value, bound = structure(cls)
    st = []
    names = []
    for e in range(16):
        M = value[e]
        for A in [0, 1]:
            for a, i in product(range(-18, 19, 4), range(-16, 17, 4)):
                if (a-2+4*(A ^ M)) % 8 or (i-4*A) % 8:
                    continue
                u, v = a-i, a+i
                P = ((v-2+4*M)//8) % 2
                st.append(dict(e=e, M=M, pi=((a-2+4*(A ^ M))//8) % 2, D=A, P=P, DP=A ^ P, u=u, v=v,
                               s=u*u, b=v*v, origin=int(i == 0)))
        L = M
        for B, G in sorted(set(zip(B0[label == e].tolist(), Gw[label == e].tolist()))):
            names.append((e, B, G))
            for a, b in product(range(-15+4*B, 18, 8), range(-15+4*(L ^ B), 18, 8)):
                c, l = a+b, a-b
                P = ((l-4*L)//8) % 2
                st.append(dict(Z=1, e=e, M=M, D=B, G=G, dtest=G*c, P=P, DP=B ^ P, c=c, l=l,
                               s=c*c, b=l*l, os=c*c))
    y = arrays(st)
    Z = y['Z']
    X = 1-Z
    M = y['M']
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
            eq(x, 64)
            for name in ['D', 'DP']:
                add(-y[name]*x, -8)
                add(y[name]*x, 56)
    for k in range(16):
        ch = 1-2*(np.bitwise_count(y['e'] & k).astype(np.int64) & 1)
        assert set(ch.tolist()) <= {1, -1}
        ab(ch*y['v'], 1024)
        ab(ch*(1-2*M)*y['v'], 4096)
        for f in ['u', 'c', 'l']:
            ab(ch*(1-2*M)*y[f], 8192)
    for e, B, G in names:
        eq(Z*(y['e'] == e)*(y['D'] == B)*(y['G'] == G), np.count_nonzero((label == e) & (B0 == B) & (Gw == G)))
    ab(y['dtest'], bound*1024)
    add(-y['P']*X, -64)
    return rows, y, value


LIMITS = {2: {'wt P': 130, 'h': 74, 'wt pi': 57, 'h if wt P>=128': 32, 'h if wt P=64 and overlap<=28': 64},
          3: {'wt P': 130, 'h': 80, 'wt pi': 57, 'h if wt P>=128': 32, 'h if wt P=64 and overlap<=10': 64}}


def trials():
    for cls in (2, 3):
        rows, y, value = model(cls)
        Z = y['Z']
        P = y['P']*(1-Z)
        h = y['P']*Z*(1-y['M'])
        # No four distinct labels with L=1 sum to zero, so no affine plane lies in L=1.
        ones = [e for e in range(16) if value[e]]
        assert all(a ^ b ^ c ^ d for a in ones for b in ones for c in ones for d in ones if a < b < c < d)
        cap = 28 if cls == 2 else 10
        cases = [('wt P', P, []), ('h', h, []), ('wt pi', y['pi'], []),
                 ('h if wt P>=128', h, [(-P, -128)]),
                 ('h if wt P=64 and overlap<=%d' % cap, h, [(P, 64), (h*y['D'], cap)])]
        for name, obj, extra in cases:
            yield cls, name, (rows+extra, obj, Z, [1024, 1024]), LIMITS[cls][name]


if __name__ == '__main__':
    certs = json.loads(Path(__file__).with_name('bal23_584v.json').read_text())
    specs = list(trials())
    assert len(specs) == len(certs)
    for (cls, name, data_, limit), cert in zip(specs, certs):
        val = verify(data_, cert)//cert[0]
        print('Class', 'II' if cls == 2 else 'III', name, '<=', val, 'required below', limit)
        assert val < limit
        den, terms = cert
        assert verify(data_, [1, []]) >= limit
        assert any(verify(data_, [den, terms[:k]+terms[k+1:]]) >= limit*den for k in range(len(terms)))
    print('All comparisons hold.')
