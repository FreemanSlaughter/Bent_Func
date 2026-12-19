"""Check every positive-origin catalog result by a full eleven-bit transform."""
from collections import Counter
from pathlib import Path
from geometry import TABLE, unit, rot, frob, rotate_sign

def reps():
    second = []
    for key,*_ in TABLE:
        p = tuple(map(int,key))
        for i in range(3):
            if not any(p in orb for orb in second):
                second.append({p,frob(p),frob(frob(p))})
            p = rot(p)
    return second

def truth(a,b):
    s = {p:1-2*((b>>i)&1) for i,orb in enumerate(reps()) for p in orb}
    B = {}
    for i,(key,*_) in enumerate(TABLE):
        p = tuple(map(int,key))
        for _ in range(3):
            for _ in range(3):
                B[p] = (1-2*((a>>i)&1),s[p],s[rot(rot(p))],s[rot(p)])
                p = rot(p)
            p = frob(p)
    B[(0,0,0)] = (1,-1,-1,-1)
    F = []
    for x in range(2048):
        p = x&7,(x>>3)&7,(x>>6)&7
        F.append(B[unit(p) if any(p) else p][x>>9])
    return F

def run():
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    words = set()
    path = Path(__file__).resolve().parent
    for line in (path/'catalog.txt').read_text().splitlines():
        if not line.startswith('sign '):
            continue
        _,t,_,a,b = line.split()
        assert t=='-1'
        w = truth(int(a),int(b))
        words.add(sum((x==-1)<<i for i,x in enumerate(w)))
        for i in range(11):
            for x in range(2048):
                y = x^(1<<i)
                if x<y:
                    w[x],w[y] = w[x]+w[y],w[x]-w[y]
        assert Counter(map(abs,w))=={16:256,48:1792}
    assert len(words)==12 and int((path/'word1000.hex').read_text(),16) in words
    print('All 12 masks give distinct truth tables with the same absolute histogram, including word1000.hex.')

if __name__=='__main__':
    run()
