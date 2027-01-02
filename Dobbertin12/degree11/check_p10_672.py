"""Seventeen weighted eight-flats close P10. Run with verify_p10_672.sh."""
from pathlib import Path
import ctypes as ct
import subprocess
import numpy as np
from check_medium672 import E, MODELS
import check_high656hi as H
H.W=672
d,M=MODELS[10]
assert d==10 and __debug__
Path('genP10.in').write_text(' '.join(map(str,[d,len(M)]+M))+'\n')
with open('genP10.in') as f,open('cP10','w') as dst:
    subprocess.run(['./cuts'],stdin=f,stdout=dst,check=True,stderr=subprocess.PIPE)
d,A,get,top=H.prepare('P10')
I=np.array([19,126,127,512,513,518,519,525,531,538,545,548,550,557,561,563,566])
p=np.array([2,7,7,3,1,3,1,2,2,2,2,4,4,2,2,2,2])
assert len(A)==570 and max(p@A[I])==16
lib=ct.CDLL('./pair.so')
lib.setup()
D=np.arange(320,350,2)
B=4*(D-295)//3
caps=1920-4*D
for a,l in [(830736384,16),(4320397312,17)]:
    g=a^(l<<45)
    x=np.ascontiguousarray(get(g)[I],np.int32)
    r=H.sj.ranks(x)
    assert (r==3).all()
    assert lib.evalcut(ct.c_void_p(x[3].ctypes.data))==528
    y=H.floors(x,r,caps,[0]*len(I))
    print('mask',a,'slope',l,'weighted margins',(p@y-16*B).tolist())
    assert (p@y>16*B).all()
