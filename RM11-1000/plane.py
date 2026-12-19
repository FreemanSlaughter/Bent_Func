"""Independent PG(2,8) certificate and exact reconstruction of word1000.hex."""
from collections import Counter
from itertools import product
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions.")
grid = ("e12d2d2d", "113c3c3c", "8645e50e", "79ab39ee",
        "860e45e5", "79eeab39", "86e50e45", "7939eeab")
digits = "".join(grid) + "110f0f0f" + "1"
K = range(8)
P = ([(x,y,1) for x,y in product(K,repeat=2)]
     + [(1,y,0) for y in K] + [(0,1,0)])
digit = dict(zip(P,digits))
assert len(P) == len(digits) == 73

# Little-endian coefficients modulo X^3+X+1. Addition is XOR.
def mul(x,y):
    r = 0
    for i in range(3):
        if y & 1:
            r ^= x
        y >>= 1
        x = (x<<1) ^ (11 if x & 4 else 0)
    return r

def scale(t,p):
    return tuple(mul(t,x) for x in p)

def normal(p):
    x,y,z = p
    pivot = z or x or y
    return scale(next(t for t in K if mul(t,pivot)==1), p)

def rot(p):
    x,y,z = p
    return normal((y,x^y,z))

def square(p):
    return tuple(mul(x,x) for x in p)

def row(d):
    # -1 on coordinate zero undoes the common origin sign there.
    q = int(d,16)
    return tuple((-1 if a==0 else 1) * sum(
        (-1)**(((q>>j)&1) + (a&j).bit_count()) for j in range(4))//2
                 for a in range(4))

def totals(indices):
    return tuple(sum(row(digit[p])[a] for p in indices) for a in range(4))

assert totals(P) == row("e") == (1,1,1,1)
for p in P:
    assert digit[p] == digit[square(p)]
    r = int(digit[p],16)
    assert int(digit[rot(p)],16) == sum(((r>>j)&1)<<s for j,s in enumerate((0,2,3,1)))

line = {}
sums = {}
for l in P:
    a,b,c = l
    L = [p for p in P if mul(a,p[0]) ^ mul(b,p[1]) ^ mul(c,p[2]) == 0]
    assert len(L)==9
    line[l] = "".join(digit[p] for p in L)
    sums[l] = totals(L)

print("normal size digits     adjusted line sums")
seen = set()
for l in P:
    if l in seen:
        continue
    orbit = {l}
    for _ in range(4):
        orbit |= {square(p) for p in orbit} | {rot(p) for p in orbit}
    assert all(square(p) in orbit and rot(p) in orbit for p in orbit)
    assert not (seen & orbit)
    assert all(sums[p][0] == sums[l][0] and
               sorted(sums[p][1:]) == sorted(sums[l][1:]) for p in orbit)
    seen.update(orbit)
    print("".join(map(str,l)), len(orbit), line[l], *sums[l])
assert seen == set(P)
for a in range(4):
    hist = Counter(s[a] for s in sums.values())
    assert hist == {-3:31, -1:3, 1:6, 3:33}
    print("column", a, sorted(hist.items()))

data = {(0,0,0):'e'}
for p in P:
    for t in range(1,8):
        x = scale(t,p)
        assert x not in data
        data[x] = digit[p]
assert len(data) == 512
n = sum(((int(d,16) >> j)&1) << (x+8*y+64*z+512*j)
        for (x,y,z),d in data.items() for j in range(4))
assert f"{n:0512x}" == Path(__file__).with_name("word1000.hex").read_text().strip()
print("Truth table matches word1000.hex.")
