"""Necessary exceptional sets for D=404 or (D,b)=(408,8), w=912 at rank zero."""
from collections import Counter
from functools import reduce
from operator import xor
from check_upper712 import fwht, small_sets


def options(J, Z, d, S=()):
    size = 1 << d
    a = [3*int(i in S) + 2*int(i in J) + 4*int(i in Z) for i in range(size)]
    h = [(x//4)%4 for x in fwht(a)]
    assert h[0] == 1
    lam = reduce(xor, J, 0)
    assert all((x+(i & lam).bit_count())%2 == 1 for i,x in enumerate(h))
    psi = [(0,1,0,-1)[x] for x in h]
    Q = fwht(psi)
    cap = sum(Q[i] for i in J)
    cap += sum(max(0, Q[i]) for i in range(size) if i not in S+J+Z)
    E = (128*cap)//size
    n_odd = (h.count(1)+h.count(3))*2048//size
    n_two = h.count(2)*2048//size
    lower = 3360 + 3*n_odd - 2*E
    if not lam:
        assert lower > 7296
        return []
    possible = [(n_two,n) for n in (384,448,480,496,512,528,544,576,640)
            if n >= n_two and 7296-4*n >= lower]

    if possible:
        assert d == 7 and Q[0] == 8 and all(abs(q)==8 for q in Q)
        f = [int(q>0) for q in Q]
        assert sum(f)==72
        for j in range(d):
            for i in range(size):
                if (i >> j) & 1:
                    f[i] ^= f[i^(1<<j)]
        assert all(not x or i.bit_count()<=2 for i,x in enumerate(f))
        assert 3360+3072-2*8*(72-16)>7296-4*448
    return possible


def main():
    print("D=404, b=0")
    counts = Counter()
    for z in range(1,6):
        local = Counter()
        total = 0
        for J,Z,d in small_sets(10-2*z,z-1,Z=(0,),d=0,S=()):
            total += 1
            local.update(options(J,Z,d))
        print('z',z,'ordered lists',total,'pairs',sorted(local.items()))
        counts.update(local)
    assert set(counts) == {(448,448),(448,480)}
    print('total',sorted(counts.items()))
    print('D=408, b=8')
    S = tuple(range(8))
    for z in range(1,4):
        total = 0
        for J,Z,d in small_sets(6-2*z,z,d=3,S=S):
            total += 1
            assert not options(J,Z,d,S)
        print('z',z,'ordered lists',total,'no admissible pairs')


if __name__ == '__main__':
    assert __debug__
    main()
