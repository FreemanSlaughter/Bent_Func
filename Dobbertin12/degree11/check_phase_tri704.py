"""Restore the budget intervals after the first pass on 49 primary cuts."""
import ctypes as ct
import sys
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
import check_high656hi as H

from check_triples704 import model, profile

cost = ct.CDLL('./direct.so')
cost.setup()
moments = ct.CDLL('./moment.so')
moments.moment_floor.argtypes = [ct.c_uint64]

QF = np.zeros((59049,768),dtype=np.int32)
for ix in combinations_with_replacement(range(5),8):
    code = sum(9**i for i in ix)
    QF[code,144:] = H.E.J(code)[:624]


def ptr(a):
    assert a.dtype == np.int32 and a.flags.c_contiguous
    return ct.c_void_p(a.ctypes.data)


def verify(n):
    _,r,*a = map(int,Path('gen'+n+'.in').read_text().split())
    X = np.arange(2048)
    T = sum(((X&m)==m).astype(int) for m in a[:r]) % 2
    H.W = int(T.sum())
    d,A,get,top = H.prepare(n)
    normals = H.masks(n,d)
    inc = int(A.sum(0).max())
    assert len(A) == 49 and inc == 16
    moments.init_moments((ct.c_int*r)(*a[:r]), r)
    K = np.array([(X>>i)&(X>>j)&1 for i in range(11) for j in range(i)],dtype=np.int16)
    shift = d*(d-1)//2
    start = 312 if profile(*model(int(n)))[0] else 310
    D = np.arange(start,1002,2)

    @cache
    def slopes(high):
        return np.array(H.slopes(d,high<<shift,top,normals),dtype=np.int32)

    tally = Counter()
    for line in Path('left'+n).read_text().splitlines():
        g,hi,lo = map(int,line.split())
        lo = max(lo,3*moments.moment_floor(g))
        if lo > hi:
            tally['moments'] += 1
            continue
        q = (T + ((g>>np.arange(55))&1).astype(np.int16) @ K) % 2
        w = abs(H.wh(1-2*q))
        caps = np.cumsum(np.sort(w)[::-1])[1023+D//2]//32-128-4*D
        assert caps[-1] < 144 and np.all(np.diff(caps) < 0)
        keep = (caps>=lo) & (caps<=hi)
        e = caps[keep].astype(np.int32)
        b = (4*(D[keep]-309)//3).astype(np.int32)
        assert len(e) and 144 <= e.min() <= e.max() < 768
        p = np.ascontiguousarray(get(g),np.int32)
        mu = slopes(g>>shift)
        Y = np.empty((len(e),len(A)),dtype=np.int32)
        ids = np.empty(len(e),dtype=np.int32)
        m = cost.refine(ptr(p),ptr(mu),len(A),ptr(b),ptr(e),len(b),inc,ptr(QF),ptr(Y),ptr(ids))
        if m > 0:
            cap = int(e[ids[0]])
            assert cap < 552 and any(cost.two_vol(ptr(u),cap) for u in p), (n,g,cap)
            tally['volumes'] += 1
        else:
            tally['incidence' if m == 0 else 'derivative'] += 1
    print('Retest',n,*[tally[k] for k in ('moments','incidence','derivative','volumes')],flush=True)


if __name__ == '__main__':
    for n in sys.argv[1:]:
        verify(n)
