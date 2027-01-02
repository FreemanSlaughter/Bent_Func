import check_high656hi as H
import numpy as np
import sys
from pathlib import Path
import subprocess
H.W=672
from check_triples672 import model
for n in sys.argv[1:]:
    if n.startswith('b'):
        lines=Path(__file__).with_name('class672_checks.txt').read_text().splitlines()
        line,=[s for s in lines if s.startswith('boundary '+n[1:].rstrip('u')+' 10 ')]
        X=np.arange(1024)
        t=sum(((X&m)==m).astype(int) for m in map(int,line.split()[3:]))%2
    else:
        t=model(int(n))
    H.write_model(n,t)
    with open('gen'+n+'.in')as src,open('c'+n,'w')as dst:
        subprocess.run(['./cuts'],stdin=src,stdout=dst,check=True)
    d,A,get,top=H.prepare(n)
    d,r,*a=map(int,Path('gen'+n+'.in').read_text().split())
    X=np.arange(2048)
    T=sum(((X&m)==m).astype(int) for m in a[:r])%2
    mE=240 if n in ('4','9','10','16','b23u') else 144
    mD=298 if mE==240 else 296
    p=get(0)
    M=np.vstack([(get(1<<j)^p)[:,0] for j in range(56)]).T
    print(n,d,len(A),A.sum(0).max(),H.sj.weights[-1],H.E.Y.max(),flush=True)
    with open('h'+n,'w')as f:
        print(d,A.sum(0).max(),mD,mE,len(A),len(H.sj.weights),file=f)
        print(*H.sj.weights,file=f)
        print(*H.E.Y.ravel(),file=f)
        for u,v in zip(p,M):print(*u,*v,file=f)
        print(*T,file=f)
