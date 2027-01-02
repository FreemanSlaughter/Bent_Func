"""Full-dimensional inputs, defect floors, and sharpness tests at 704."""
from pathlib import Path
import sys
import numpy as np
from census704 import models
from check_high640 import rank, wh
from top_b688 import kernel

X = np.arange(2048)
PAR = np.array([x.bit_count() & 1 for x in range(4096)])


def remaining():
    for tag, (d, masks) in models():
        if d == 11 and tag[0] in 'bh':
            yield tag, masks


def setup(masks):
    z = sum(((X & u) == u).astype(int) for u in masks)
    t = z & 1
    assert sum(t) == 704
    return t, (z >> 1) & 1


def gram(t, second):
    # A particular solution to the moment constraints on (1+T)B.
    columns = [1 | (int(x) << 1) for x in X[(1-t)*second > 0]]
    m = [sum(1 << i for i,x in enumerate(columns) if (x >> j) & 1)
         for j in range(12)]
    products = [x & y for x in m for y in m]
    def pair(y, words):
        return sum(1 << i for i,v in enumerate(words) if (y & v).bit_count() & 1)
    r = rank([pair(y,m) for y in m])
    a = [pair(y,products) for y in m]
    h = rank(a)
    beta = 2*h-r if r else (2*h+2 if h else 0)
    return r, h, beta, kernel(a)


def anchors(t):
    # All nine-flats of weight 64. Use the canonical ordered basis of normals.
    w = wh(t)
    for a in range(1,2048):
        if abs(w[a]) < 64:
            continue  # 448 - 2*192
        b = X[(X > a) & (X < (X ^ a))]
        for i in range(2):
            for j in range(2):
                v = w[0] + (-1)**i*w[a] + (-1)**j*w[b] + (-1)**(i+j)*w[b^a]
                for k in b[v == 256]:
                    mask = (PAR[X & a] == i) & (PAR[X & k] == j)
                    assert mask.sum() == 512 and t[mask].sum() == 64
                    yield mask


def inactive_flats(t, l):
    active = X[l & (t == 1)]
    planes = set()
    for h in X:
        if not PAR[(active ^ active[0]) & h].any():
            p = tuple(int(x) for x in X[l & (PAR[(X ^ active[0]) & h] == 1)])
            if p:
                assert len(p)==256
                planes.add(p)
    assert len(planes)==7
    return sorted(planes)


def equality(tag, t, second, r, h, deps, cuts):
    # At equality the support left after deleting a cut is contained
    # in an affine flat determined by the radical equations.
    if tag == 'b190':
        assert (r,h) == (2,7)
        locus = np.ones(2048,bool)
        for form in deps:
            locus &= PAR[(2*X+1) & form] == 0
        assert locus.sum()==64
        choices = [locus]
    else:
        assert tag=='b280' and (r,h)==(0,9)
        assert set(deps)=={1,2,2048}
        assert all(not plane[1024:].any() for plane in cuts)
        assert not np.logical_and.reduce(cuts).any()
        choices = [(X<1024)&((X&1)==i) for i in range(2)]
    p = X[t==0]
    mon = np.array([int(m) for m in X if int(m).bit_count()<=4])
    a = (p[:,None]&mon)==mon
    packed = np.packbits(np.hstack([second[p,None],a]),axis=1,bitorder='little')
    rows = [int.from_bytes(row.tobytes(),'little') for row in packed]

    def contradiction(allowed):
        piv = {}
        for x,y in zip(p,rows):
            if int(x) in allowed:
                continue
            while y and y.bit_length() in piv:
                y ^= piv[y.bit_length()]
            if y==1:
                return True
            if y:
                piv[y.bit_length()] = y
        return False
    for planes in inactive_flats(t,cuts[0]):
        for choice in choices:
            assert contradiction(set(planes) | set(X[choice]))


def main():
    items = list(remaining())
    expected = Path(__file__).with_name('full704_models.txt').read_text().splitlines()[1:]
    assert len(items)==29 and [t for t,_ in items]==[a.split()[0] for a in expected]
    # b323 and b190 share a cubic part after a coordinate permutation.
    a, b = (dict(items)[tag] for tag in ('b190','b323'))
    perm = [1024,32,64,2,4,8,16,256,128,1,512]
    assert sorted(perm)==[1<<i for i in range(11)]
    def top(masks):
        return {u for u in masks if u.bit_count()==3}
    def move(m):
        return sum(perm[i] for i in range(11) if m>>i&1)
    assert {move(m) for m in top(a)} == top(b)
    for tag,masks in items:
        t,y = setup(masks)
        r,h,beta,deps = gram(t,y)
        assert abs(wh(t)[1:]).max()<=192
        cuts = list(anchors(t))
        assert bool(cuts) == tag.startswith('b')
        floor = beta + (16 if cuts else 0)
        if tag in ['b190','b280']:
            equality(tag,t,y,r,h,deps,cuts)
            floor += 2
        d = 2*((1236 + 3*floor + 7)//8)
        print(tag,r,h,beta,len(cuts),floor,d)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    if sys.argv[1:] == ['models']:
        for _,m in remaining():
            print(11,*m)
    else:
        main()
