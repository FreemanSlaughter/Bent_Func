"""Twelve-variable balanced case. Degree nine, weight 672, ten-dimensional pencil models."""
from pathlib import Path
from functools import reduce
from itertools import combinations
from operator import xor
import json,sys,subprocess
import numpy as np
from pencil672 import MODELS
import check_medium656lo as E
import check_medium672 as M9
from check_planes448 import wh
from check_r10pairs import rank

E.models=MODELS
EXTRA=json.loads(Path(__file__).with_name('p672tenextra.json').read_text())
IDS=[3,7,15,27,28,31,32]

def projection(i,a,b):
    if b<2:return False
    if i in (3,7,15,31):
        t={3:3,7:2,15:4,31:5}[i]
        return a!=t and b!=t
    if i==32:return not (4<=b and a<=7)
    return a>5

def generate(i,gen,folder):
    d,M,G,r=E.Tv(i)
    assert d==10
    blk=E.block(d,lambda a,b:projection(i,a,b))
    extra=(M9.EXTRA if i==26 else EXTRA)[str(i)]
    assert all(all(reduce(xor,[m[j] for j in range(d)if m[i]>>j&1])==1<<i for i in range(d)) for m in extra)
    vals=[296,blk,8,128,d,len(M),*M,len(G),*sum(map(list,G),[]),len(extra),*sum(extra,[]),1,1,2,0,0]
    entry=folder/f'p{i}.in'
    with entry.open('w') as f:print(*vals,file=f)
    with (folder/f'p{i}.left').open('w') as f:
        with entry.open() as source:
            p=subprocess.run([gen],stdin=source,stdout=f,check=True,stderr=subprocess.PIPE,text=True)
            total,kept,left=map(int,p.stderr.splitlines()[-1].split()[-3:])
    return total,kept,left


def first_volume(P,Z,cap):
    """Only A=32 is needed when the upper bound on b is below 48."""
    W=[E.image(p) for p in P]
    G=[E.sq(p) for p in P]
    for tr in combinations(range(4),3):
        I=set.intersection(*[W[j] for j in tr])
        L=[0]
        for b in M9.basis(I):L+=[x^b for x in L]
        assert set(L)==I
        for coords in M9.spaces(len(I).bit_length()-1,4):
            K=E.wedge([L[t] for t in coords])
            cost=32+M9.inactive(K,Z)
            cost+=sum(max(48,M9.lower(frozenset(K^p))) for p in G)
            assert cost>cap

def check(i,folder):
    d,m,gens,T=E.Tv(i)
    assert d==10 and 2*T.sum()==672
    assert M9.common(i)[0]==56
    n,w=E.residue(i)
    threshold=min(min(E.stationary(j,n,w)) for j in (1,2,3))
    assert threshold>740
    x=np.arange(2048)
    Z=E.pol9(T[x%len(T)])
    coupled=short=volume=0
    least=10
    for line in (folder/f'p{i}.left').read_text().splitlines():
        a,b,c=line.split(':')
        k,g,v=map(int,a.split())
        assert k==0 and v
        hr,A,B,F=c.split()
        q=E.phase(i,0,g,[v])
        P=E.pol9(q)
        assert len({frozenset(p) for p in P})==4
        assert hr=='3333' and all(rank(E.rows9(p))==6 for p in P)
        mags,counts=np.unique(abs(wh(1-2*q)),return_counts=True)
        hist=' '.join(f'{h//16}.{t}' for h,t in reversed(list(zip(mags,counts))) if h)
        assert not (mags%16).any() and hist==b.strip() and hist in ('4.1024','8.16 4.960')
        if v in (1,2,3):
            assert hist=='4.1024'
            assert np.array_equal(q^q[x^1024],np.bitwise_count(x&v)%2)
            G=[E.sq(p) for p in P]
            r=min(E.rk(G[s]^G[t],1) for s,t in E.PAIRS)
            least=min(least,r)
            assert r>=7
            coupled+=1
        elif int(B)<48:
            assert hist=='8.16 4.960'
            first_volume(P,Z,246)
            short+=1
        else:
            assert hist=='4.1024' and M9.testgeom(P,246,Z)=='ok'
            volume+=1
    M9.lower.cache_clear()
    M9.volume_set.cache_clear()
    return threshold,least,coupled,short,volume

if __name__=='__main__':
    gen,work=sys.argv[1:3]
    folder=Path(work)
    print('Model cover preliminary section stationary min-rank coupled A32-only volume left')
    for i in (list(map(int,sys.argv[3:])) or [26]+IDS):
        count=generate(i,gen,folder)
        if i==26:assert count==(341686,335166,107)
        out=check(i,folder)
        assert count[2]==sum(out[-3:])
        print(f'P{i:02}',*count,*out,0,flush=True)
