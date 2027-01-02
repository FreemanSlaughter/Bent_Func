"""Seven masks of b24 on cut 15, excluding the separate e=672 steps."""
import ctypes as ct
from pathlib import Path

import numpy as np
import check_high656hi as H


def ptr(a):
    return ct.c_void_p(a.ctypes.data)


H.W=672
d,A,get,top=H.prepare('b24')
assert d==10
mk=H.masks('b24',d)
lib=ct.CDLL('./edge672.so')
assert lib.setup()==200787
lib.edge672.restype=None
lines=Path(__file__).with_name('b24_masks672.txt').read_text().splitlines()
indices=[14,15,23,24,44,49,50]
seen={}
count=0
for idx in indices:
    mask,*steps=lines[idx].split()
    g=int(mask)
    caps=[int(s.split(':')[1]) for s in steps]
    use=[e for e in caps if e!=672]
    assert use and max(use)<=644
    count+=len(use)
    assert H.slopes(d,g,top,mk)[15]==128
    p=np.ascontiguousarray(get(g)[15],np.int32)
    assert p.shape==(8,)
    key=tuple(map(int,p))
    if key not in seen:
        out=np.empty(4,np.int32)
        lib.edge672(ptr(p),ptr(out))
        assert np.all(out>644)
        seen[key]=out.tolist()
    print(idx,len(use),key[0],seen[key],flush=True)
assert len(seen)==3
print(len(indices),'masks,',count,'steps excluded')
