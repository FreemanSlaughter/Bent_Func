"""Construct the phase covers and cut data for the nine-variable models."""
import sys
from pathlib import Path
import subprocess
import numpy as np
import check_high656hi as H
import prepare_b688

def prepare(tag):
    if tag.startswith('b'):
        prepare_b688.prepare(int(tag[1:]))
        return
    line=Path(__file__).with_name('high688_models.txt').read_text().splitlines()[int(tag[1:])]
    d,*mon=map(int,line.split())
    assert d==9
    X=np.arange(2048)
    T=sum(((X&m)==m).astype(int) for m in mon)%2
    H.W=688
    H.write_model(tag,T[:512])
    with open('gen'+tag+'.in') as src,open('c'+tag,'w') as dst:
        subprocess.run(['./cuts','688'],stdin=src,stdout=dst,check=True)
    d,A,get,top=H.prepare(tag)
    p=get(0)
    M=np.vstack([(get(1<<j)^p)[:,0] for j in range(56)]).T
    with open('h'+tag,'w') as f:
        print(d,A.sum(0).max(),306,240,len(A),len(H.sj.weights),file=f)
        print(*H.sj.weights,file=f)
        print(*H.E.Y.ravel(),file=f)
        for u,v in zip(p,M):
            print(*u,*v,file=f)
        print(*T,file=f)

if __name__=='__main__':
    assert __debug__
    for tag in sys.argv[1:]:
        prepare(tag)
