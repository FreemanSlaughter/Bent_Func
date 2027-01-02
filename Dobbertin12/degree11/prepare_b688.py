"""Input for gen_t672.cpp and the weight-688 boundary phase screens."""
from pathlib import Path
import subprocess
import sys

import numpy as np
import check_high656hi as H
from gram_b672 import gram

H.W=688

def prepare(j):
    n='b'+str(j)
    d,*a=map(int,Path(__file__).with_name('boundary688_models.txt').read_text().splitlines()[j].split())
    X=np.arange(2048)
    T=sum(((X&m)==m).astype(int) for m in a)%2
    if j in (24,25):
        assert d==11 and all((m<8 or not m&7)for m in a)
        assert (T[:8]==(np.arange(8)==0)).all()
    H.write_model(n,T[:1<<d])
    if j in (11,27,28,29):
        # Keep a subgroup preserving the chosen coordinate space.
        flag=7 if j==11 else 769
        path=Path('gen'+n+'.in')
        dt,u,*v=map(int,path.read_text().split())
        assert dt==d and v[-1]==0 and len(v)==u+2+d*v[u]
        G=list(zip(*[iter(v[u+1:-1])]*d))
        ok=[g for g in G if all(not x&~flag for i,x in enumerate(g) if flag>>i&1)]
        with path.open('w') as f:
            print(d,u,*v[:u],len(ok),*sum(map(list,ok),[]),0,file=f)
    with open('gen'+n+'.in')as src,open('c'+n,'w')as dst:
        subprocess.run(['./cuts','688'],stdin=src,stdout=dst,check=True)
    D,A,get,top=H.prepare(n)
    assert D==d
    r,h=gram(n)
    Path("outside"+str(j)).write_text(str(2*h-r if r else 2*(h+1) if h else 0))
    mE=240 if r else 144
    mD=2*((1208+3*(r+2 if r else 0)+7)//8)
    p=get(0)
    M=np.vstack([(get(1<<j)^p)[:,0] for j in range(56)]).T
    print(n,d,len(A),A.sum(0).max(),r,h,mD,mE,flush=True)
    with open('h'+n,'w')as f:
        print(d,A.sum(0).max(),mD,mE,len(A),len(H.sj.weights),file=f)
        print(*H.sj.weights,file=f)
        print(*H.E.Y.ravel(),file=f)
        for u,v in zip(p,M):
            print(*u,*v,file=f)
        print(*T,file=f)

if __name__=='__main__':
    assert __debug__
    for j in map(int,sys.argv[1:]):
        assert 0<=j<36
        prepare(j)
