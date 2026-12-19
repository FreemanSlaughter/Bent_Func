"""Bound the rank of the all-ones contraction of a cyclic quartic on 14 bits.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Run with assertions enabled, Python 3.10+ and g++ with 128-bit integers.
Uses invariant14.py, cases.py and basis.py in the same directory.
"""

from itertools import combinations
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from invariant14 import S, B, bits, orbit, project, admissible
from cases import permute, units
from basis import transform


def xor(vectors):
    result = 0
    for v in vectors:
        result ^= v
    return result


class Subspace:
    """Binary echelon form, using the highest set bit as leading term."""

    def __init__(self, vectors):
        self.rows = {}
        for v in vectors:
            while v:
                i = v.bit_length() - 1
                if i not in self.rows:
                    self.rows[i] = v
                    break
                v ^= self.rows[i]

    def kernel(self, dimension):
        for i in range(dimension):
            if i not in self.rows:
                k = 1 << i
                for j in sorted(self.rows):
                    k ^= ((k & self.rows[j]).bit_count() % 2) << j
                yield k

    def project(self, v):
        for i in sorted(self.rows, reverse=True):
            if v >> i & 1:
                v ^= self.rows[i]
        return v


def contraction(a):
    # Evaluate D_e D_a D_i D_j at zero, linearly in the 73 orbit bits.
    e = 16383
    for i,j in combinations(range(14),2):
        s = (1 << i) | (1 << j)
        yield xor(B[b ^ t] for b in (0,a,e,a ^ e)
                  for t in (0,1 << i,1 << j,s))


def antipodal(mask):
    # Replace the first seven coordinates by t, the others by t+z.
    # Each set bit of the return value is indexed by (t-support, z-support).
    p = 0
    for i in bits(mask):
        for j in orbit(S[i]):
            u, v = j >> 7, j & 127
            c = u
            while True:
                p ^= 1 << (((u ^ c) | v) << 7 | c)
                if not c:
                    break
                c = (c - 1) & u
    return p


def basis(a):
    system = Subspace(contraction(a))
    assert len(system.rows) == (15 if a == 129 else 16)
    pivot = {}
    def key(i):
        return (i >> 7).bit_count(), (i & 127).bit_count(), i
    for x in system.kernel(len(S)):
        p = antipodal(x)
        while p:
            i = max(bits(p), key=key)
            if i not in pivot:
                pivot[i] = p, x
                break
            p ^= pivot[i][0]
            x ^= pivot[i][1]
    rows = sorted([(key(i)[:2], x) for i, (_, x) in pivot.items()], reverse=True)
    assert len(rows) == (58 if a == 129 else 57)
    outer = sum(a >= 2 for (a,b),x in rows)
    assert outer == (23 if a == 129 else 26) and not any(project(x) for _,x in rows[outer:])
    return [x for _,x in rows], outer


def truth(mask):
    # Binary subset transform on the truth table packed in a single integer.
    p = sum(1 << j for i in bits(mask) for j in orbit(S[i]))
    for i in range(14):
        d = 1 << i
        p ^= (p & (((1 << 16384)-1) // ((1 << d)+1))) << d
    return p


def cubics(tables, cubes):
    # Weights modulo 8, divided by 4 and reduced modulo 2.
    D = {}
    for d in range(1,4):
        for I in combinations(range(len(tables)),d):
            p = (1 << 16384) - 1
            for j in I:
                p &= tables[j]
            counts = [(p & sub).bit_count() for sub in cubes]
            assert all((c << (d-1)) % 4 == 0 for c in counts)
            v = sum(((c >> (3-d)) & 1) << i for i,c in enumerate(counts))
            if v:
                D[sum(1 << k for k in I)] = v
    return D


def check(a):
    directions = Subspace(orbit(a))
    stabilizer = [u for u in units if not directions.project(transform(a,u,0))]
    print('Direction, dimension and stabilizer',a,len(directions.rows),stabilizer)
    K, outer = basis(a)
    Z = [project(x) for x in K]
    good = [z for z in range(8192) if admissible(z) and z == min(permute(z,u) for u in stabilizer)]
    tables = [truth(x) for x in K]
    reps = [s for s in range(16384) if s.bit_count() >= 10 and s == orbit(s)[0]]
    cubes = [sum(1 << x for x in range(16384) if not (x & ~s)) for s in reps]
    assert len(cubes) == 108
    D = cubics(tables,cubes)
    G = Subspace(w for k,w in D.items() if (k >> outer).bit_count() == 3)
    A = Subspace(w for k,w in D.items() if (k >> outer).bit_count() >= 2)
    free = [j for j in range(108) if j not in A.rows]

    assert (len(G.rows),len(A.rows)) == (5,89)
    print('Linear constraint rank',len(S)-len(K))
    print('Dimensions',len(K),outer,len(K)-outer)
    print('Equation count and projection ranks',len(reps),len(G.rows),len(A.rows))
    rng = Random(140053)
    for _ in range(24):
        k = rng.getrandbits(len(K))
        table = xor(tables[i] for i in bits(k))
        word = xor(K[i] for i in bits(k))
        assert all((mask & word).bit_count() % 2 == 0 for mask in contraction(a))
        assert all((table & m).bit_count() % 4 == 0 for m in cubes)
        assert xor(w for u,w in D.items() if (k & u)==u) == sum(
            (((table & sub).bit_count() >> 2) & 1) << j for j,sub in enumerate(cubes))
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/'radical.in'
        binary = Path(tmp)/'radical'
        with open(path,'w') as out:
            print(len(K),outer,len(D),len(good), file=out)
            print(*Z, file=out)
            print(*good, file=out)
            for k,w in D.items():
                v = G.project(w)
                u = A.project(w)
                t = sum(((u >> j) & 1) << i for i,j in enumerate(free))
                print(k,w % (1 << 64),w >> 64,v % (1 << 64),v >> 64,t,file=out)
        run(['g++','-std=c++17','-march=native','-O3',
             Path(__file__).with_suffix('.cpp'),'-o',binary],check=True)
        with open(path) as data:
            result = run([binary],stdin=data,check=True,capture_output=True,text=True)
    lines = result.stdout.splitlines()
    solutions = list(map(int,lines[:-1]))
    assert len(set(solutions)) == len(solutions)
    print('Outer cases, consistent outer cases, quadratic survivors',lines[-1])
    print('Cubic survivors',len(solutions))

    passed = []
    for k in solutions:
        word = xor(K[i] for i in bits(k))
        assert project(word) in good
        # Independent direct evaluations in the original coordinates.
        table = sum(((word & coeff).bit_count() % 2) << x for x,coeff in enumerate(B))
        assert all((table & m).bit_count() % 8 == 0 for m in cubes)
        w0 = 16384 - 2*table.bit_count()
        if abs(w0) == 128:
            w1 = 4*(table & (((1 << 16384)-1)//3*2)).bit_count() - 2*table.bit_count()
            passed.append((word,w0,w1))
            assert abs(w1) != 128
    print('Passing frequency zero (73-bit orbit mask, W(0), W(e_0))')
    for t in sorted(passed):
        print(*t)

    print('No bent candidate satisfies this constraint.')


if __name__ == '__main__':
    check(129)
    check(277)
