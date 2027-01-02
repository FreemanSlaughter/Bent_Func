"""Prepare the ten-coordinate models in high688_models.txt."""
from itertools import combinations
from pathlib import Path
import subprocess
import sys

import numpy as np
import check_high656hi as H

H.W=688
MODELS=Path(__file__).with_name('high688_models.txt').read_text().splitlines()

def prepare(i):
    d,*a=map(int,MODELS[i].split())
    assert d==10
    x=np.arange(1024)
    t=sum(((x&m)==m).astype(int) for m in a)%2
    if i!=12:
        axes=[5,17,384,640,1,128,2,8,32,64]
        y=sum(H.par(x&a)<<j for j,a in enumerate(axes))
        assert len(set(y))==1024
        t=t[np.argsort(y)]
    name='n'+str(i)
    H.write_model(name,t)
    m=H.anf(t)
    triples=[v for v in m if v.bit_count()==3]
    c=0
    for u,v,w in combinations(triples,3):
        if (u|v|w).bit_count()==9:c^=1023^u^v^w
    assert c
    T=t[np.arange(2048)%1024]
    with open(f'gen{name}.in') as src,open('c'+name,'w') as dst:
        subprocess.run(['./cuts','688'],stdin=src,stdout=dst,check=True)
    if i==12:
        assert not Path('c'+name).read_text()
        # No cuts. A single all-zero comparison adds no constraint.
        with open('h'+name,'w') as f:
            print(10,1,306,240,1,1,*([0]*(6+64)),*T,file=f)
        return
    d,A,get,_=H.prepare(name)
    p=get(0)
    M=np.vstack([(get(1<<j)^p)[:,0] for j in range(56)]).T
    assert len(A)==3 and A.sum(0).max()==2
    with open('h'+name,'w') as f:
        print(d,A.sum(0).max(),306,240,len(A),len(H.sj.weights),file=f)
        print(*H.sj.weights,file=f)
        print(*H.E.Y.ravel(),file=f)
        for u,v in zip(p,M):print(*u,*v,file=f)
        print(*T,file=f)
    with open(f'gen{name}.in') as src,open('fl'+str(i),'w') as dst:
        subprocess.run(['./flats'],stdin=src,stdout=dst,check=True)

for i in map(int,sys.argv[1:]):prepare(i)
