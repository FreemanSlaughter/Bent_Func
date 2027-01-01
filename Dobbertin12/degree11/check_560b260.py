"""Projection and cost checks at weight 560, b=260. See vary552.md."""
import numpy as np
from check_vary552 import model, wh, spaces

h = wh(model(260)).reshape(16,64)
assert h[0,0]==260
for i in range(1,64):
    for j in range(16):
        axial = (0<j<4 or (j>0 and j%4==0))
        line = (0 if not j else 1 if axial else 2)
        if i.bit_count() in (1,6):
            assert h[j,i]==[28,36,-20][line]
        elif i.bit_count() in (2,5):
            assert h[j,i]==[44,-12,-4][line]
        else:
            assert h[j,i]==[-12,-4,4][line]
assert sum(abs(h[0,1:])) == 1540
for j in range(1,16):
    assert h[j,0] == (76 if j<4 or j%4==0 else 20)

for d,cut in [(4,596),(6,1444)]:
    for a in range(d-4,d+1):
        Xs=np.array(list(spaces(6,a)))
        counts=0
        best=0
        for Y in spaces(4,d-a):
            reps=[i for i in range(16) if all(i^j>i for j in Y[1:])]
            sums=abs(h[np.array(reps)[:,None]^np.array(Y)]).sum(axis=1)
            vals=sums.max(axis=0)
            vals[0]=sums[0,0]-260
            t=vals[Xs].sum(axis=1)
            best=max(best,int(t.max()))
            for i in np.flatnonzero(t>=cut):
                counts+=1
                X=Xs[i]
                if (d,a)==(4,1):
                    assert t[i]==596 and all(h[y,0]>0 for y in Y)
                if (d,a)==(6,2):
                    assert t[i]==1636
                    assert sum(int(x).bit_count() in (1,6) for x in X)==2
        print('d',d,'a',a,'cap',best,'qualifying pairs',counts)
        assert counts=={(4,0):1,(4,1):42,(6,2):21,(6,6):1}.get((d,a),0)
