"""Final volume tests on full-support pencil models at weight 672."""
from pathlib import Path
import sys
import numpy as np
from check_p672ten import first_volume
from check_medium672 import E,rank,testgeom,lower,volume_set
from check_planes448 import wh
from check_small656lo import full
from pencil672 import MODELS

def check(path):
    i=int(path.stem[1:])
    d,m=MODELS[i]
    assert d==11
    T=full(d,m)
    Z=E.pol9(T)
    x=np.arange(2048)
    ax=[(a,b) for a in range(11) for b in range(a)]
    key=sum(1<<j for j,(u,v) in enumerate(ax) if v>=2)
    K=[x>>a & x>>b & 1 for a,b in ax]
    seen=set()
    small=large=0
    for ln in path.read_text().splitlines():
        a,b,c=ln.split(':')
        f,g=map(int,a.split())
        h,A,B,F=c.split()
        assert f==0 and 0<=g<1<<55
        q=T.copy()
        for j,t in enumerate(K):
            if g>>j&1:q^=t
        mags,counts=np.unique(abs(wh(1-2*q)),return_counts=True)
        hist=' '.join(f'{h//16}.{t}' for h,t in reversed(list(zip(mags,counts))) if h)
        assert not (mags%16).any() and hist==b.strip() and hist in ('4.1024','8.16 4.960')
        if int(B)<48:small+=1
        else:large+=1
        signature=g&key,int(B)<48
        assert h=='3333'
        if signature in seen:continue
        seen.add(signature)
        P=E.pol9(q)
        assert len({frozenset(p) for p in P})==4 and all(rank(E.rows9(p))==6 for p in P)
        if int(B)<48:
            first_volume(P,Z,246)
        else:
            assert testgeom(P,246,Z)=='ok'
    print(f'P{i:02} masks {small+large} A32-only {small} full volume {large} distinct tests {len(seen)} left 0',flush=True)
    lower.cache_clear()
    volume_set.cache_clear()

def run(binary,work,full=False):
    import json,subprocess
    data=json.loads(Path(__file__).with_name("pencil11_672.json").read_text())
    ids=[i for i,(d,T) in MODELS.items() if d==11]
    assert ids==[2,4,5,6,8,24,25,29,30]
    for i in ids:
        gen,parts=data[str(i)]
        assert gen and all(len(g)==9 and min(g)>0 and max(g)<512 for g in gen)
        assert sorted(sum(parts,[]))==[x for x in range(512) if x.bit_count()==2]
        d,T=MODELS[i]
        assert len(T)<100 and all(0<m<2048 for m in T)
        vals=[i,len(T),*T,len(gen),*sum(gen,[]),len(parts)]
        for q in parts:
            vals.extend([len(q),*q])
        p=work/f'p{i}.left'
        cmd=[binary]+(['--full'] if full else [])
        with p.open('w') as f:
            result=subprocess.run(cmd,input=' '.join(map(str,vals))+'\n',text=True,check=True,
                                  stdout=f,stderr=subprocess.PIPE)
        j,projs,masks,exact,kept=map(int,result.stderr.split())
        assert i==j and 0<=kept<=exact<=masks and 0<projs<=masks
        assert kept==len(p.read_text().splitlines())
        print(f'P{i:02} projections {projs} masks {masks} exact spectra {exact} section {kept}',flush=True)
        check(p)

if __name__=="__main__":
    assert len(sys.argv)==3 or (len(sys.argv)==4 and sys.argv[3]=='--full')
    run(sys.argv[1],Path(sys.argv[2]),len(sys.argv)==4)
