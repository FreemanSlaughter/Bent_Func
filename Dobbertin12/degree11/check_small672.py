"""The five m=128 cubic classes at weight 672. See pencil672.md."""
from pathlib import Path
import ctypes as ct
import sys
import check_small656lo as S
import numpy as np
from check_r10pairs import rank

MODELS={
    'A13': (9,[13,50,67,134,266,2]),
    'A20': (8,[13,50,194,2,7,11,14]),
    'A21': (9,[13,50,194,259,2,14]),
    'A22': (10,[13,50,194,259,518,2]),
    'A31': (11,[13,50,194,770,1027,2])
}

def control(i,d,M,args):
    """Verify the actual derivative, the two pure y ranks and the rank pattern."""
    f,t,k,g,v=args
    assert f==((4,1024),) and k==0 and 2 in v
    assert t==((3,3,3,3),)*7
    x=np.arange(2048)
    q=S.full(d,M)
    for a in range(d):
        for b in range(a):
            if g&1:q^=(x>>a)&(x>>b)&1
            g>>=1
    for j,w in enumerate(v):
        q^=(np.bitwise_count(x&w).astype(int)&1)&(x>>(d+j))
    h=1<<(d+v.index(2))
    assert np.array_equal(q^q[x^h],(x>>1)&1)
    for z in [0,2]:
        pairs=[1<<j for j in range(4,11)]
        assert rank([sum((int(q[z]^q[z^a]^q[z^b]^q[z^a^b]))<<j for j,b in enumerate(pairs)) for a in pairs])==2

if __name__=='__main__':
    gen,path,out=sys.argv[1:]
    S.lib=ct.CDLL(path)
    folder=Path(out)
    seen=set()
    S.models=MODELS
    print('m=128 model / phase cover / preliminary / after seven cuts')
    for name,(d,M) in MODELS.items():
        f=S.full(d,M)
        assert f.sum()==672
        assert min(S.sections(f))==128
        seen.add(S.invariants(f))
        d,M,Z,G,r=S.Tv(name)
        filename=folder/(name+'.out')
        total,kept=S.generate(gen,filename,296,d,M,G,[],Z)
        Y=S.cuts(d,Z,r)
        n=surv=0
        for args in S.data(filename):
            n+=1
            cost=S.test(d,Y,args,295)
            if cost is None or cost>0:continue
            control(name,d,M,args)
            surv+=1
        assert n==kept
        print(name,total,kept,surv,flush=True)
    assert len(seen)==5
