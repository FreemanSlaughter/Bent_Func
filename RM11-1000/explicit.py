"""Reconstruct the 44-orbit word and check each Walsh coefficient directly."""
from collections import Counter
from pathlib import Path

MASK = '01100101010001100010100100101101011100011100'
HERE = Path(__file__).resolve().parent

def alpha(x):
    return (x<<1)^11 if x&4 else x<<1

def square(x):
    return (x&1)^((x&2)<<1)^(6 if x&4 else 0)

def images(x):
    u,v,w,s = x&7,(x>>3)&7,(x>>6)&7,x>>9
    yield alpha(u)+8*alpha(v)+64*alpha(w)+512*s
    yield v+8*(u^v)+64*w+512*[0,2,3,1][s]
    yield square(u)+8*square(v)+64*square(w)+512*s

def build():
    f = {}
    reps = []
    for x in range(2048):
        if x in f:
            continue
        b = int(MASK[len(reps)])
        reps.append(x)
        f[x] = b
        queue = [x]
        for i in queue:
            for j in images(i):
                if j in f:
                    assert f[j]==b
                else:
                    queue.append(j)
                    f[j]=b
    assert len(reps)==len(MASK)==44 and len(f)==2048
    print('Orbit representatives', reps)
    word = sum(f[x]<<x for x in range(2048))
    assert format(word,'0512x') == (HERE/'word1000.hex').read_text().strip()
    return [f[x] for x in range(2048)]

def main():
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    f = build()
    W = [sum(1-2*(f[x]^((x&u).bit_count()%2)) for x in range(2048))
         for u in range(2048)]
    assert Counter(W) == {-48:882, -16:106, 16:150, 48:910}
    assert W[0] == -16 and sum(f) == 1032
    assert sum(c*c for c in W) == 2048**2
    print('Walsh histogram', sorted(Counter(W).items()))
    dist = [(2048-s*w)//2 for w in W for s in (1,-1)]
    print('Distances to affine functions', sorted(Counter(dist).items()))
    assert min(dist)==1000
    g = f[:]
    for j in range(11):
        for x in range(2048):
            if x & (1<<j):
                g[x] ^= g[x^(1<<j)]
    assert max(x.bit_count() for x in range(2048) if g[x]) == 7
    print('Weight', sum(f), 'degree 7 nonlinearity', min(dist))

if __name__=='__main__':
    main()
