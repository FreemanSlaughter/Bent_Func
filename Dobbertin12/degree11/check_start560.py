"""At 560, classify rank two, and test b=232,264 in ranks four and six."""
import numpy as np
from itertools import product
from check_vary552 import model, wh, projection
from check_signs552 import check


def core(b, idx):
    if b < 272:
        return model(b)
    # The three models in form272.md
    x = np.arange(1024)
    p = lambda z: (np.bitwise_count(z).astype(int)+1)//2
    if idx == 1:
        m = p(x&63)-p(x&192)+p(x&768)
    elif idx == 2:
        m = p(x)-1
    else:
        m = p(x&15)-p(x&48)-p(x&192)+p(x&768)+1
    B = np.isin(m%4, [0, 3]).astype(int)
    if idx == 2:
        B ^= np.bitwise_count(x&63).astype(int) & (x>>7) & (1^(x>>6)^(x>>8)) & 1
    return B


def planes(b, idx, hits, keep):
    B = core(b, idx)
    assert B.sum() == b
    h = wh(1-2*B)
    n = accepted = retained = 0
    slopes = np.arange(1024)
    for i in range(1, 1024):
        J = np.arange(i+1, 1024)
        J = J[(i^J)>J]
        for a,c in product([1,-1], repeat=2):
            n += len(J)
            order = 4*(560-2*b)
            ok = J[h[0]+a*h[i]+c*h[J]+a*c*h[i^J]==order]
            for j in ok:
                accepted += 1
                d = h+a*h[slopes^i]+c*h[slopes^j]+a*c*h[slopes^i^j]
                if abs(d).max() <= order:
                    retained += 1
    assert (n,accepted,retained)==(697004,hits,keep)
    print('Rank two, core', b, 'model', idx, 'weight matches', accepted,
          'minimal sections', retained)


if __name__ == '__main__':
    for row in [(232,1,1485,1485),(260,1,9,0),(264,1,0,0),(268,1,0,0),
                (272,1,0,0),(272,2,3,0),(272,3,0,0)]:
        planes(*row)
    x = np.arange(1024)
    L = x & (1^(x>>1)^(x>>2)) & 1
    B = model(232)
    assert L.sum()==256 and B.sum()==232 and (B^L).sum()==328
    assert max(abs(wh(L*(1-2*B)))) == 96
    print('Model at 560, section weights 232 and 328')
    projection(264, 4, 4, [680, 600, 584, 520, 680], 560)
    projection(264, 4, 6, [1640, 1432, 1384, 1432, 1640], 560)
    for d in (4,6):
        check(d, (560,), (232,264))
