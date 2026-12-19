"""Check the 72 and 96 cases of the diagonal Walsh restriction in fourteen variables.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Compile extreme.cpp and seventy.cpp, then run this file from the same directory with
assertions enabled. Python 3.10+ and the standard library suffice.
"""
from itertools import combinations
from pathlib import Path
from subprocess import check_output
from io import StringIO
import sys


def bits(k):
    while k:
        yield (k&-k).bit_length()-1
        k &= k-1


def rot(i):
    return ((i>>1)|(i<<6))&127


def orbit(a, b=0):
    u = set()
    for i in range(7):
        u.add(a<<7|b)
        u.add(b<<7|a)
        a,b = rot(a),rot(b)
    return sorted(u)


Z = [z for z in range(1,128) if z==orbit(z)[0]]
labels = [z for d in (2,3,4) for z in Z if z.bit_count()==d]


def degree(k):
    return (k>>7).bit_count(), (k&127).bit_count()


def projection(m):
    r = 0
    for k in bits(m):
        z = (k>>7)|(k&127)
        r ^= 1 << labels.index(orbit(z)[0])
    return r


def truth(p):
    for i in range(14):
        j = 1 << i
        p ^= (p & (((1<<16384)-1)//((1<<j)+1))) << j
    return p


def basis():
    seeds = [i for i in range(16384)
             if i.bit_count()==4 and i==orbit(i>>7,i&127)[0]]
    piv = {}
    for i in sorted(seeds,key=lambda x:len(orbit(x>>7,x&127))):
        # x=(t+z,t). Work in (t,z) coordinates.
        p,m = 0,1<<i
        for k in orbit(i>>7,i&127):
            a,b = k>>7,k&127
            c = a
            while True:
                p ^= 1 << ((((a^c)|b)<<7)|c)
                if not c:
                    break
                c = (c-1)&a
        while p:
            j = max(bits(p),key=lambda x:(degree(x),x))
            if j not in piv:
                piv[j] = p,m
                break
            q,u = piv[j]
            p ^= q
            m ^= u
    assert len(piv)==73
    return [v for j,v in sorted(piv.items(),key=lambda t:degree(t[0]),reverse=True)]


def equations(tables):
    supports = [i for i in range(16384)
                if i.bit_count()>=10 and i==orbit(i>>7,i&127)[0]]
    masks = [sum(1<<x for x in range(16384) if x&~s==0) for s in supports]
    # Back to the original coordinates for the weight congruences.
    a = [sum(1<<((j>>7)<<7|((j>>7)^(j&127))) for j in bits(p)) for p in tables]
    eq = {}
    for d in (1,2,3):
        for ks in combinations(range(73),d):
            x = (1<<16384)-1
            for k in ks:
                x &= a[k]
            ct = [(x&m).bit_count() for m in masks]
            assert all(v%(1<<(3-d))==0 for v in ct)
            w = sum((v>>(3-d)&1)<<i for i,v in enumerate(ct))
            if w:
                eq[sum(1<<i for i in ks)] = w
    return eq


def expansion(x):
    y = 0
    for k in bits(x):
        y ^= tables[k]
    return y


def free_column(i):
    return (1<<i) ^ ((1<<sig.index(sig[i])) if sig[i] else 0)


def restrict(fixed):
    # Express each old coefficient as an affine function of the 60 new ones.
    s = [([0] if fixed>>i&1 else []) +
         [1<<j for j,k in enumerate(free) if free_column(k)>>i&1]
         for i in range(73)]
    e = {}
    for k,v in eq.items():
        terms = [0]
        for i in bits(k):
            terms = [m|q for q in terms for m in s[i]]
        for q in terms:
            e[q] = e.get(q,0)^v
    return {k:v for k,v in e.items() if v}


class Echelon:
    def __init__(self):
        self.d = {}

    def __call__(self,x):
        r = 0
        while x:
            i = x.bit_length()-1
            if i in self.d:
                x ^= self.d[i]
            else:
                x ^= 1<<i
                r |= 1<<i
        return r

    def insert(self,v):
        v = self(v)
        if v:
            self.d[v.bit_length()-1] = v


def reduced(fixed):
    g = restrict(fixed)
    d = Echelon()
    for k,v in g.items():
        if k.bit_count()>=3 and (k>>25).bit_count()>=2:
            d.insert(v)
    e = {k:d(v) for k,v in g.items() if d(v)}
    r = Echelon()
    for k,v in e.items():
        if (k>>25).bit_count()>=2:
            assert k.bit_count()==2 and k>>55==0
            r.insert(v)
    assert (len(d.d),len(r.d))==(40,49)
    positions = sorted(r.d)
    return {k:sum((v>>j&1)<<i for i,j in enumerate(positions)) for k,v in e.items()}


def diagonal():
    # Enumerate all cyclic functions of degree at most three, with h(0)=0.
    rows = []
    for z in Z:
        if z.bit_count()<=3:
            rows.append(sum((sum((x&y)==y for y in orbit(z) if y<128)%2)<<x
                            for x in range(128)))
    lin = [sum(((z&x).bit_count()%2)<<x for x in range(128)) for z in Z]
    good,other = [],[]
    values = set()
    for i in range(1<<len(rows)):
        h = 0
        for j in bits(i):
            h ^= rows[j]
        if h.bit_count()!=64:
            continue
        w = [128-2*(h^m).bit_count() for m in lin]
        values.add(abs(w[-1]))
        if abs(w[-1])==72:
            other.append(i)
            assert w==[72 if z==127 else -24 if z in (11,13) else 8*(z.bit_count()%2)
                       for z in Z]
        if abs(w[-1])==96:
            good.append([(z,s) for z,s in zip(Z,w) if s])
    assert values=={16,40,72,96,128}
    assert other==[97]  # Cubic terms from orbits 11 and 13.
    assert sorted(good)==[[(11,32),(127,-96)],[(13,32),(127,-96)]]


def cubic(q,d):
    # Degree-three coefficients of the diagonal of the dual.
    edges = [x for j in bits(q) for x in orbit(labels[j]) if x<128]
    out = []
    for z in labels[3:8]:
        v = 127^z
        i = labels[8:].index(orbit(v)[0])
        if ((d>>i)+sum((a|b)==v for a,b in combinations(edges,2)))%2:
            out.append(z)
    return out


def run(h, i):
    q,c,d = h
    sig0 = q|(c<<3)|(d<<8)
    fixed = sum(1<<j for j in chosen if sig0&sig[j])
    p0 = expansion(fixed)
    block = (1<<64)-1
    buf = StringIO()
    print(*h,file=buf)
    for j,p in enumerate([p0]+cols):
        for z in Z:
            x = sum((p>>((v<<7)|z)&1)<<v for v in range(128))
            if j>=26:
                assert z!=1 or x==0
                assert z!=127 or x.bit_count() in (0,128)
                assert j<56 or x.bit_count() in (0,128)
            print(x&block,x>>64,file=buf)
    e = reduced(fixed)
    print(len(e),file=buf)
    for k,v in e.items():
        print(k,v,file=buf)
    if len(sys.argv)>1:
        # Replay the recorded outputs after rechecking their exact inputs.
        path = Path(sys.argv[1])/str(i)
        assert path.with_suffix('.inp').read_text()==buf.getvalue()
        out = path.with_suffix('.out').read_text()
    else:
        exe = './seventy' if alt else './extreme'
        out = check_output([exe],input=buf.getvalue(),text=True)
    lines = out.splitlines()
    assert lines[-1].startswith('H %d %d %d gp 4194304 '%tuple(h))
    count = 0
    for line in lines[:-1]:
        tag,a,b,r = line.split()
        assert tag=='survivor'
        x = int(a)|(int(b)<<25)|(int(r)<<55)
        v = 0
        for k,w in e.items():
            if k&~x==0:
                v ^= w
        assert v&0xffffffff==0
        p = p0
        for j in bits(x):
            p ^= cols[j]
        mask = ((1<<16384)-1)//((1<<128)-1)
        w = [128-2*((p>>z)&mask).bit_count() for z in Z]
        if alt:
            assert abs(w[-1])==72 and abs(w[0])==8
            want = [w[0]*(9 if z==127 else -3 if z in (11,13) else z.bit_count()%2)
                    for z in Z]
            assert all((a-b)%32==0 for a,b in zip(w,want))
            if w!=want:
                continue
        else:
            assert abs(w[-1])==96 and w[0]==0 and all(y%32==0 for y in w)
            if [z for z,y in zip(Z,w) if y] not in ([11,127],[13,127]):
                continue
        count += 1
        assert any(abs(16384-2*(p^lin).bit_count())!=128 for lin in freqs)
    print(lines[-1].split(' time')[0],'survivors',len(lines)-1,'support',count,'passing',0,flush=True)


if __name__=='__main__':
    alt = '--72' in sys.argv
    if alt:
        sys.argv.remove('--72')
    diagonal()
    b = basis()
    sig = [projection(m) for p,m in b]
    assert all(s.bit_count()<=1 for s in sig)
    chosen = [sig.index(1<<j) for j in range(13)]
    free = [i for i in range(73) if i not in chosen]
    tables = [truth(p) for p,m in b]
    cols = [expansion(free_column(i)) for i in free]
    assert len(cols)==60
    assert all(max(degree(k)[0] for k in bits(truth(x)))<=1 for x in cols[25:])
    freqs = [sum(((j&k).bit_count()%2)<<j for j in range(16384))
             for k in (0,128,129,130,131,256,385,387,513,771,16383)]
    eq = equations(tables)
    cases = [list(map(int,s.split()[:3])) for s in open('cases.txt') if s[0].isdigit()]
    mask = ((1<<16384)-1)//((1<<128)-1)
    shifts = {0}
    for col in cols:
        shifts |= {v^((col>>127)&mask) for v in shifts}
    assert len(shifts)==16
    targets = []
    even = [sum(((u&x).bit_count()%2)<<(128*x) for x in range(128))
            for u in range(128) if u.bit_count()%2==0]
    for h in cases:
        q,c,d = h
        sig0 = q|(c<<3)|(d<<8)
        fixed = sum(1<<j for j in chosen if sig0&sig[j])
        row = (expansion(fixed)>>127)&mask
        values = {abs(128-2*(row^v).bit_count()) for v in shifts}
        assert (96 in values)==(d in (2,3,7))
        if 96 in values:
            assert values=={16,96}
            for v in shifts:
                if abs(128-2*(row^v).bit_count())==16:
                    assert all(abs(128-2*(row^v^m).bit_count())==16 for m in even)
            targets.append(h)
    assert len(targets)==24
    if alt:
        targets = [h for h in cases if cubic(h[0],h[2])==[11,13]]
        assert targets==[[1,18,15],[1,26,15],[7,2,21],[7,27,21]]
    for i,h in enumerate(targets):
        run(h,i+24*alt)
    print('All',len(targets),'cases excluded for absolute sum','72.' if alt else '96.')
