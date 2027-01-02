"""Cross-weight tests for additional cubic parts. See full704.md."""
from collections import Counter
from pathlib import Path
import numpy as np
from check_full704 import gram, inactive_flats, wh, PAR, X

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

pairs=[i for i in range(2048) if i.bit_count()==2]


def find_cut(t):
    spec=wh(t)
    needed=spec[0]-256
    # One of the three terms has magnitude at least needed/3.
    for a in range(1,len(spec)):
        if 3*abs(spec[a])<needed:
            continue
        b=X[(X!=0)&(X!=a)]
        for i in [1,-1]:
            for j in [1,-1]:
                u=b[needed+i*spec[a]+j*(spec[b]+i*spec[a^b])==0]
                for v in u:
                    m=(1-2*PAR[X&a]==i)&(1-2*PAR[X&v]==j)
                    assert m.sum()==512 and t[m].sum()==64
                    return m
    return None


def exclude_equality(t,y,cut):
    r,h,beta,deps=gram(t,y)
    assert (r,h,beta)==(0,5,12) and deps[0]==1 and len(deps)==7
    labels=sum(PAR[(2*X+1)&p]<<i for i,p in enumerate(deps[1:]))
    assert len(set(labels))==64
    p=X[t==0]
    mon=np.array([int(m) for m in X if int(m).bit_count()<=4])
    mat=(p[:,None]&mon)==mon
    packed=np.packbits(np.hstack([y[p,None],mat]),axis=1,bitorder='little')
    rows=[int.from_bytes(row.tobytes(),'little')for row in packed]

    def contradiction(plane,label):
        piv={}
        for x,z in zip(p,rows):
            if x in plane or labels[x]==label:
                continue
            while z and z.bit_length() in piv:
                z^=piv[z.bit_length()]
            if z==1:
                return True
            if z:
                piv[z.bit_length()]=z
        return False

    for f in inactive_flats(t,cut):
        plane=set(f)
        for label in range(64):
            assert contradiction(plane,label)


def main():
    tops={}
    for i,ln in enumerate(Path('boundary704_models.txt').read_text().splitlines()):
        d,*m=map(int,ln.split())
        tops['b'+str(i)]=[v for v in m if v.bit_count()==3]
    exceptions=set()
    summary=Counter()
    cases=Path('more704_completions.txt').read_text().splitlines()
    for ln in Path('more704_limits.txt').read_text().splitlines():
        tag,stop,target=ln.split()
        stop,target=int(stop),int(target)
        for line in cases:
            name,*data=line.split()
            if name!=tag:
                continue
            g,a,h,w=map(int,data)
            assert 704<w<stop and not w%8
            terms=tops[tag]+[p for i,p in enumerate(pairs) if (g>>i)&1]
            terms+=[1<<i for i in range(11) if (a>>i)&1]+[0]*h
            z=sum(((X&u)==u).astype(int)for u in terms)
            t=z&1
            assert t.sum()==w
            r,s,beta,_=gram(t,z>>1&1)
            d=2*((16+7*w+12*beta+31)//32)
            cut=find_cut(t) if d<target else None
            if cut is not None:
                d+=12
            if d<target and tag=='b102':
                assert w==736 and d==344 and cut is not None
                exclude_equality(t,z>>1&1,cut)
                d+=2
            if d<target:
                assert tag=='b177'
                exceptions.add((g,a,h,w))
            summary[tag,w,r,s,int(cut is not None),d]+=1
    assert sum(summary.values())==len(cases)==303
    assert exceptions=={(137438953488,2,0,768),(2106370,0,0,768),
                        (13194141640704,0,0,736),(2097152,0,0,736)}
    print('model weight r h cut D_before_b177 count')
    for row,n in sorted(summary.items()):
        print(*row,n)


if __name__=='__main__':
    main()
