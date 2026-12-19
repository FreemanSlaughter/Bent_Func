"""Build a Walsh matrix directly from binary group orbits, or check its results."""
import sys
from pathlib import Path

# Multiplication by alpha and squaring in GF(8) with alpha^3=alpha+1.
MULT = (0,2,4,6,3,1,7,5)
SQUARE = (0,1,4,5,6,7,2,3)


def actions(x):
    u,v,w,s = x&7,(x>>3)&7,(x>>6)&7,x>>9
    for p in (MULT,SQUARE):
        yield p[u]+8*p[v]+64*p[w]+512*s
    yield v+8*(u^v)+64*w+512*(0,2,3,1)[s]


def orbits():
    unseen = set(range(2048))
    result = []
    while unseen:
        orbit = [min(unseen)]
        unseen.remove(orbit[0])
        for x in orbit:
            for y in actions(x):
                if y in unseen:
                    orbit.append(y)
                    unseen.remove(y)
        result.append(orbit)
    assert len(result)==44 and result[0]==[0]
    assert {x for o in result[:14] for x in o}==set(range(512))
    return result


def matrix(groups):
    rows = {}
    for a in range(2048):
        key = tuple(sum(1-2*((x&a).bit_count()%2) for x in g) for g in groups)
        rows[key] = None
    assert len(rows)==44
    for row in rows:
        print(*row)


def compare(groups, path):
    # The enumeration is independent of the projective model. Use the
    # projective catalog only here to compare the actual sets of words.
    from verify_catalog import truth
    root = Path(__file__).resolve().parent
    expected = set()
    for record in (root/'catalog.txt').read_text().splitlines():
        if record.startswith('sign '):
            a,b = map(int,record.split()[-2:])
            expected.add(tuple(truth(a,b)))
    assert len(expected)==12
    lines = path.read_text().splitlines()
    assert len(lines)==12
    for bits in lines:
        assert len(bits)==44 and bits[0]=='0' and set(bits)=={'0','1'}
        f = [0]*2048
        for g,bit in zip(groups,bits):
            for x in g:
                f[x] = 1-2*int(bit)
        expected.remove(tuple(f))
    assert not expected
    print("Binary enumeration and projective catalog agree on all 12 normalized words.")


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    if len(sys.argv)==1:
        matrix(orbits())
    elif len(sys.argv)==2:
        compare(orbits(), Path(sys.argv[1]))
    else:
        raise SystemExit("usage: binary_matrix.py [mask file]")
