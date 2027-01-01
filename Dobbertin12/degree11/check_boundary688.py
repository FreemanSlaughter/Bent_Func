"""Boundary cubic models at 688. See boundary688.md."""
from check_high672 import verify_pairs, choices, columns, restricted, multisets
from check_high640 import rank, wh, anf
import check_nine648 as cuts
from itertools import product
from collections import Counter
from pathlib import Path
import numpy as np
import subprocess

def polars():
    A=(128,128,32)
    B=(96,128,64)
    C=(96,96,96)
    ab,ac,cd,ef,ae,bd,be=[(0,1)],[(0,2)],[(2,3)],[(4,5)],[(0,4)],[(1,3)],[(1,4)]
    yield 'A1',ab,[],A
    yield 'A2',ab,ac,A
    yield 'A3',ab,cd,A
    yield 'B0',ab+cd,[],B
    yield 'B1',ab+cd,ab,B
    yield 'B2',ab+cd,ac,B
    yield 'B3',ab+cd,ae,B
    yield 'C1',ab+cd,ab+ef,C
    yield 'C2',ac+bd,ae+[(1,5)],C
    yield 'C3',ab+cd,ac+be,C
    yield 'C4',ab+cd,ac+bd+cd,C

def rows(p,t):
    a=[0]*t
    for i,j in p:
        a[i]^=1<<j
        a[j]^=1<<i
    return a

def clear(P,Q,t):
    r=[]
    v=[]
    for i,row in enumerate(P+Q):
        if rank(r+[row])>len(r):r.append(row)
        else:v.append(i)
    assert len(v)==t
    return v

def couples(p,q,signs):
    t=1+max(max(l)for l in p+q)
    P,Q=rows(p,t),rows(q,t)
    R=[x^y for x,y in zip(P,Q)]
    piv=clear(P,Q,t)
    sels=[{l for k,l,_ in cuts.D9[s]if 2*k==rank(r)}for s,r in zip(signs,[P,Q,R])]
    for v,w in multisets(t) if t<5 else [([],[]),([1],[0]),([0],[1]),([1],[1]),([1],[2])]:
        if t+len(v)>6:continue
        if rank(v)>max(sels[0]) or rank(w)>max(sels[1]) or rank([x^y for x,y in zip(v,w)])>max(sels[2]):continue
        for h in restricted(v,w,t):
            m=[0]*(2*t)
            for i,j in zip(piv,h):m[i]=j
            a=m[:t]+v;b=m[t:]+w
            for s,r,z in zip(sels,[P,Q,R],[a,b,[x^y for x,y in zip(a,b)]]):
                if rank([x+(u<<t)for x,u in zip(r+[0]*len(v),z)])-rank(r) not in s:break
            else:yield a,b

def models():
    for name,p,q,signs in polars():
        num=0;tested=0;used=0
        for a,b in couples(p,q,signs):
            num+=1
            r=columns(a,p);s=columns(b,q);N=len(r)
            z=(np.arange(N)%8==0).astype(int)
            W=wh(1-2*z)[1:]
            V=[list(choices(z^f,target))for f,target in zip([r,s,r^s],signs)]
            for (u,A),(v,B),(w,C) in product(*V):
                tested+=1
                if (abs(A+B)+abs(W+C)).max()>352*N//512 or (abs(A-B)+abs(W-C)).max()>352*N//512:continue
                used+=1
                t=np.concatenate([z,u,v,w])
                assert 2048*t.sum()==688*len(t)
                W0=wh(1-2*t)
                peak=abs(W0[1:]).max()*2048//len(t)
                assert rank(map(int,np.flatnonzero(W0)))==len(t).bit_length()-1
                assert 288<=peak<=352
                yield t
        print(name,num,tested,used,flush=True)

def generate():
    seen=set()
    with open('bound.in','w') as f:
        for t in models():
            s=t.tobytes()
            if s not in seen:
                print(len(t).bit_length()-1,*anf(t),file=f)
                seen.add(s)
    with open('bound.in') as src,open('bound.models','w')as dst:
        subprocess.run(['./equiv'],stdin=src,stdout=dst,check=True)

    assert len(seen)==2130
    out=Path('bound.models').read_text()
    assert out==Path(__file__).with_name('boundary688_models.txt').read_text()
    stats=Counter()
    for i,line in enumerate(out.splitlines()):
        d,*a=map(int,line.split())
        X=np.arange(2048)
        t=sum(((X&m)==m).astype(int) for m in a)%2
        assert t.sum()==688 and max(m.bit_count()for m in a)==3
        peak=abs(wh(1-2*t)[1:]).max()
        m=(1376-peak)//4
        assert m==(256 if i<24 else 272)
        stats[m,d]+=1
    assert stats=={(256,9):10,(256,10):12,(256,11):2,(272,9):6,(272,10):4,(272,11):2}
    print('Boundary census',sorted(stats.items()))

if __name__=='__main__':
    assert __debug__
    verify_pairs()
    assert [s for s in cuts.survivors(688)[0] if s[0]=='boundary']==[
          ('boundary',256,64,[(192,192,240),(192,208,224),(208,208,208)]),
          ('boundary',264,64,[(208,208,208)]),('boundary',272,64,[(208,208,208)])]
    generate()
