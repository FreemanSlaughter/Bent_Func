"""Pencil cubics of weight 688 with a period. See pencil688.md."""
from itertools import product
from pathlib import Path
import ctypes as ct
import json
import subprocess
import sys

import numpy as np
import check_small656lo as S
import check_medium656lo as E
from pencil688 import A30, MODELS
from check_planes448 import wh
from check_r10pairs import rank

EXTRA=json.loads(Path(__file__).with_name('p688tenextra.json').read_text())
IDS=[i for i,(d,_) in MODELS.items() if d==10]
E.models=MODELS
S.models={'A30':A30}
CAP3=1920-4*302
assert CAP3==712


def small(gen,lib,folder):
    """Seven zero nine-flats intersect with maximum incidence four."""
    S.lib=ct.CDLL(lib)
    d,M,Z,G,r=S.Tv('A30')
    x=np.arange(2048)
    incidence=sum(((x&2)==0)&((np.bitwise_count(x&a)%2)==v) for a,_,v,_ in Z)
    assert max(incidence)==4 and len(Z)==7
    assert (incidence>0).sum()==896
    filename=folder/'A30.out'
    total,kept=S.generate(gen,filename,302,d,M,G,[],Z)
    Y=S.cuts(d,Z,r)
    n=0
    for args in S.data(filename):
        n+=1
        cost=S.test(d,Y,args,302)
        assert cost is None or cost>0
    assert n==kept
    print('A30 cover, preliminary, seven cuts',total,kept,0,flush=True)


def source(i):
    d,M,G,r=E.Tv(i)
    assert d==10 and 2*r.sum()==688 and not r[::4].any()
    # Preserve the pencil, including its zero label.
    assert all(t&3==0 or a<4 for t,a in G)
    extra=EXTRA[str(i)]
    assert all(max(m[:2])<4 and (m[d]&3)==0 for m in extra)
    blk=E.block(d,lambda a,b:b>=2 and a>5)
    # Reuse the weaker preliminary and section tests at 672.
    vals=[296,blk,8,128,d,len(M),*M,len(G),*sum(map(list,G),[]),
          len(extra),*sum(extra,[]),1,1,2,0,0]
    return ' '.join(map(str,vals))+'\n'


def generate(i,gen,folder):
    with (folder/f'p{i}.left').open('w') as out:
        p=subprocess.run([gen],input=source(i),text=True,check=True,
                         stdout=out,stderr=subprocess.PIPE)
    return tuple(map(int,p.stderr.splitlines()[-1].split()[-3:]))


def uniform(i):
    """Use the smallest inactive set compatible with each nonzero polar rank."""
    _,w=E.residue(i)
    assert min(w.values())>=2 and max(w.values())==4
    n={j:128-(128>>w[j]) for j in w}
    threshold=min(min(E.stationary(j,n,w)) for j in (1,2,3))
    assert threshold>CAP3
    labels=[[256+y*(256>>r) for y in ((-1,1) if r==4 else (-1,0,1))]
            for r in w.values()]
    weights=sorted({sum(p) for p in product(*labels) if sum(p)>=688})
    assert weights==list(range(688,max(weights)+1,32))
    return threshold,max(weights)


def check(i,folder):
    threshold,top=uniform(i)
    x=np.arange(2048)
    cells=(folder/f'p{i}.left').read_text().splitlines()
    ranks={}
    least=10
    coupled=0
    for line in cells:
        a,b,c=line.split(':')
        k,g,v=map(int,a.split())
        assert k==0 and v in (1,2,3)
        hr,A,B,F=c.split()
        q=E.phase(i,k,g,[v])
        mags,counts=np.unique(abs(wh(1-2*q)),return_counts=True)
        hist=' '.join(f'{h//16}.{t}' for h,t in reversed(list(zip(mags,counts))) if h)
        assert not (mags%16).any() and hist==b.strip()
        assert hist=='4.1024'
        P=E.pol9(q)
        key=tuple(map(frozenset,P))
        if key not in ranks:
            assert len(set(key))==4 and all(rank(E.rows9(p))==6 for p in P)
            G=[E.sq(p) for p in P]
            ranks[key]=min(E.rk(G[s]^G[t],1) for s,t in E.PAIRS)
        assert hr=='3333'
        assert np.array_equal(q^q[x^1024],np.bitwise_count(x&v)%2)
        least=min(least,ranks[key])
        assert least>=6
        coupled+=1
    if not coupled:least="-"
    return threshold,top,least,coupled


if __name__=='__main__':
    gen,lib,ten,path=sys.argv[1:]
    folder=Path(path)
    small(gen,lib,folder)
    print('Model cover preliminary section stationary max-weight min-rank coupled left')
    for i in IDS:
        count=generate(i,ten,folder)
        out=check(i,folder)
        assert count[2]==out[-1]
        print(f'P{i:02}',*count,*out,0,flush=True)
