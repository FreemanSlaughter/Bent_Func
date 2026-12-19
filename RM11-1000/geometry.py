"""Independent calculation on PG(2,8) from a table of 13 representatives."""
from collections import Counter
from pathlib import Path
from itertools import product

# The columns are the representative, orbit size, input signs, and incidence sums.
TABLE = [
    ('001',1,'+---',(-3, 3, 3, 3)),
    ('010',3,'-+++',(-1, 1, 1, 1)),
    ('011',3,'-+++',(-3, 3, 3, 3)),
    ('021',9,'+-++',(-3,-3, 3,-3)),
    ('031',9,'-+--',( 3, 3,-3, 3)),
    ('121',9,'--++',( 3, 3,-3, 3)),
    ('131',9,'++--',(-3,-3, 3,-3)),
    ('210',3,'----',( 1,-1,-1,-1)),
    ('241',3,'+---',( 3,-3,-3,-3)),
    ('251',9,'-+-+',( 3,-3,-3,-3)),
    ('261',3,'++++',(-5, 1, 1, 1)),
    ('271',9,'+---',(-1, 5, 1, 1)),
    ('310',3,'++++',( 3,-3,-3,-3)),
]

def mul(x,y):
    result = 0
    while y:
        if y&1:
            result ^= x
        x = (x<<1)^((x>>2)*11)
        y >>= 1
    return result

def unit(p):
    a,b,c = p
    t = next(x for x in range(1,8) if mul(x,c or b or a)==1)
    return tuple(mul(x,t) for x in p)

def rot(p):
    a,b,c = p
    return unit((b,a^b,c))

def frob(p):
    return tuple(mul(x,x) for x in p)

def incident(p,y):
    a,b,c = p
    u,v,w = y
    return (mul(a,v)^mul(b,u)^mul(c,w))==0

def rotate_sign(s):
    return s[0],s[3],s[1],s[2]

def walsh(s):
    a,b,c,d = s
    return a+b+c+d,a-b+c-d,a+b-c-d,a-b-c+d

def check():
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    B = {}
    for key,size,signs,expected in TABLE:
        p = tuple(map(int,key))
        s = tuple(1 if c=='+' else -1 for c in signs)
        assert p==unit(p) and p not in B
        orbit = [p]
        B[p] = s
        for u in orbit:
            for v,t in [(rot(u),rotate_sign(B[u])),(frob(u),B[u])]:
                if v in B:
                    assert v in orbit and B[v]==t
                else:
                    orbit.append(v)
                    B[v] = t
        assert len(orbit)==size
    assert len(B)==73
    A = (1,-1,-1,-1)
    assert tuple(map(sum,zip(*B.values())))==A
    C = {}
    counts = Counter(8*w for w in walsh(A))
    for p in B:
        line = [t for v,t in B.items() if incident(p,v)]
        assert len(line)==9
        C[p] = tuple(map(sum,zip(*line)))
        for w in walsh(C[p]):
            counts[8*w] += 7
    for key,size,signs,expected in TABLE:
        p = tuple(map(int,key))
        assert C[p]==expected
        print(key, size, signs, C[p], walsh(C[p]))
    assert counts=={-48:882,-16:106,16:150,48:910}
    print('Projective Walsh histogram',sorted(counts.items()))
    f = 0
    for a,b,c in product(range(8),repeat=3):
        signs = B[unit((a,b,c))] if (a or b or c) else A
        for i,s in enumerate(signs):
            if s==-1:
                f |= 1<<(a+8*b+64*c+512*i)
    assert format(f,'0512x')==Path(__file__).with_name('word1000.hex').read_text().strip()
    print('Truth table agrees with word1000.hex')

if __name__=='__main__':
    check()
