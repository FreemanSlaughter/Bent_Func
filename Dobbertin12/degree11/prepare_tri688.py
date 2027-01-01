"""Build the phase files on 49 cuts in u=0. See phase_tri688.md."""
import sys
from pathlib import Path
import numpy as np
import check_high656hi as H
from check_680 import check_rank
from check_triples688 import model


def make(n):
    t = model(int(n))
    X = np.arange(2048)
    # Change coordinates so the two coupling forms in 7 and 8 become x1,x2.
    if n == '7':
        t = t[X ^ ((X >> 2) & 2)]
    if n == '8':
        t = t[X ^ ((X >> 3) & 3)]
    H.W = 688
    H.write_model(n, t)
    file = Path('gen' + n + '.in')
    d,r,*a = map(int,file.read_text().split())
    T = np.tile(t, 2048 // len(t))
    assert np.array_equal(T, sum(((X & m) == m).astype(int) for m in a[:r]) % 2)
    # Work with a subgroup fixing u, to cover other lower terms too.
    moves = np.array(a[r+1:-1]).reshape(-1,d)
    moves = moves[moves[:,6] == 64]
    with file.open('w') as f:
        print(d, r, *a[:r], len(moves), *moves.ravel(), 0, file=f)
    # An affine lift cannot interchange the two unequal sections.
    assert t[(np.arange(len(t)) & 64) == 0].sum() * 2048 == 224 * len(t)
    cuts = []
    for i in range(1,8):
        for j in range(8,64,8):
            x = i ^ ((i & 2) << 2 if n == '7' else (i & 3) << 3 if n == '8' else 0)
            (l,b), (m,c), _ = sorted([(x,1), (j,1), (x^j,0)])
            cuts.append((l,m,64,b+2*c))
    assert len(set(cuts)) == 49
    with open('c'+n,'w') as f:
        for row in sorted(cuts):
            print(*row,file=f)
    d,A,get,top = H.prepare(n)
    assert len(A) == 49 and A.sum(0).max() == 16
    low = n in ('9','10','11')
    check_rank(T, 0 if low else 2)
    p = get(0)
    M = np.stack([(get(1<<j)^p)[:,0] for j in range(56)],axis=1)
    for j in range(55):
        assert np.all((get(1<<j)^p) == M[:,j,None])
    with open('h'+n,'w') as f:
        print(d,16,302 if low else 306,144 if low else 240,49,len(H.sj.weights),file=f)
        print(*H.sj.weights,file=f)
        print(*H.E.Y.ravel(),file=f)
        for u,v in zip(p,M):
            print(*u,*v,file=f)
        print(*T,file=f)


if __name__ == '__main__':
    for n in sys.argv[1:]:
        make(n)
