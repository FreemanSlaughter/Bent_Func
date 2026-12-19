"""Verify recorded signs and recompute Walsh peaks for every search mode."""
from pathlib import Path
import sys

def multiply(a,b,degree):
    r = 0
    for k in range(degree):
        if b >> k & 1:
            r ^= a << k
    for k in range(2*degree-2,degree-1,-1):
        if r >> k & 1:
            r ^= ((1<<degree)+3) << (k-degree)
    return r

def times(x,k,d):
    for _ in range(k):
        x = multiply(x,2,d)
    return x

def images(g,x):
    if g<12:
        a,b,c = x&15,(x>>4)&15,x>>8
        yield times(a,3,4)+16*times(b,3,4)+256*c
        if g<6:
            for _ in range(1+(g>=3)):
                a,b = multiply(a,a,4),multiply(b,b,4)
        elif g<9:
            a ^= b
        else:
            yield times(a,5,4)+16*b+256*(times(c&3,1,2)+(c&4))
            for _ in range(g-9):
                a,b = multiply(a,a,4),multiply(b,b,4)
                c = multiply(c&3,c&3,2)+(c&4)
            yield a+16*b+256*c
            return
        c ^= (c&[0,1,3][g%3])<<1
        yield a+16*b+256*c
    elif g<20:
        a,b,c,e = x&7,(x>>3)&7,(x>>6)&7,x>>9
        yield times(a,1,3)+8*times(b,1,3)+64*times(c,1 if g%2==0 else 6,3)+512*e
        yield b+8*(a^b)+64*c+512*times(e,(g>>1)&1,2)
        if g>=16:
            yield multiply(a,a,3)+8*multiply(b,b,3)+64*multiply(c,c,3)+512*e
    else:
        assert g==20
        yield (x*2)%2048+(x>>10)
        yield int(format(x,'011b')[::-1],2)

def record(g,mask):
    seen = {}
    j = 0
    for x in range(2048):
        if x in seen:
            continue
        queue = [x]
        v = int(mask[j])
        j += 1
        seen[x] = v
        for u in queue:
            for y in images(g,u):
                if y in seen:
                    assert seen[y]==v
                else:
                    seen[y]=v
                    queue.append(y)
    assert j==len(mask) and len(seen)==2048
    return [seen[x] for x in range(2048)]

def check():
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    path = Path(__file__).resolve().parent
    if len(sys.argv)>2:
        raise SystemExit("usage: audit_search.py [search log]")
    log = Path(sys.argv[1]) if len(sys.argv)==2 else path/'search.txt'
    rows = log.read_text().splitlines()
    assert len(rows)==21
    for g,line in enumerate(rows):
        mode,count,trials,peak,score,mask = line.split()
        assert int(mode)==g and int(count)==len(mask) and int(trials)==60_000_000
        f = record(g,mask)
        if g==18:
            word = sum(b<<x for x,b in enumerate(f))
            assert word==int((path/'word1000.hex').read_text(),16)
        w = [1-2*b for b in f]
        for h in range(11):
            st = 1<<h
            for x in range(2048):
                if not x&st:
                    w[x],w[x+st] = w[x]+w[x+st],w[x]-w[x+st]
        assert max(map(abs,w))==int(peak)
        # For linear generators, each coordinate of the dual image is
        # obtained by testing the generator on the corresponding unit.
        cols = list(zip(*(images(g,1<<i) for i in range(11))))
        visited = set()
        metric = 0
        orbits = 0
        for u in range(2048):
            if u in visited:
                continue
            metric += max(0,abs(w[u])-52)**2
            orbits += 1
            queue = [u]
            visited.add(u)
            for a in queue:
                for col in cols:
                    b = sum(((x&a).bit_count()%2)<<i for i,x in enumerate(col))
                    assert w[b]==w[u]
                    if b not in visited:
                        queue.append(b)
                        visited.add(b)
        assert orbits==int(count) and metric==int(score)
        assert sum(v*v for v in w)==2048**2
        print(g,count,trials,peak,1024-int(peak)//2)

if __name__=='__main__':
    check()
