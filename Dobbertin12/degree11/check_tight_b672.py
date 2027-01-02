"""Second comparison of the 96 masks in b23_mixed672.txt. See mixed_b672.md."""
from pathlib import Path
from functools import cache
import ctypes as ct
import json
import numpy as np

import check_high656hi as H
from gram_b672 import gram

H.W=672
ROOT=Path(__file__).resolve().parent
lib=ct.CDLL('./small.so')
lib.setup()
lib.improve.restype=None

def ptr(a):
    return ct.c_void_p(a.ctypes.data)

@cache
def tighten(q):
    p=np.asarray(q,dtype=np.int32)
    return divmod(lib.tighten(ptr(p)),1000)

def floors(g,steps):
    x=get(g)
    r=H.sj.ranks(x)
    mu=H.slopes(d,g,top,mk)
    caps=np.array([e for b,e in steps])
    Y=H.floors(x,r,caps,mu)
    p=np.ascontiguousarray(x,np.int32)
    u=np.ascontiguousarray(mu,np.int32)
    C=np.zeros((len(A),3),np.int32)
    lib.improve(len(A),ptr(p),ptr(u),ptr(C))
    for i,(b,e) in enumerate(steps):
        assert e<624
        z=Y[:,i].copy()
        for j,(base,goal) in enumerate([(16,24),(24,28),(28,32)]):
            idx=(z>=base)&(e<C[:,j])
            z[idx]=np.maximum(z[idx],goal)
        for j in np.flatnonzero((r==3).all(1)):
            a,h=tighten(tuple(sorted(map(int,p[j]))))
            if z[j]==24 and e<a:z[j]=28
            if z[j]==28 and e<h:z[j]=32
        yield b,e,z

if __name__=='__main__':
    d,A,get,top=H.prepare('b23')
    mk=H.masks('b23',d)
    assert gram('b23')==(2,7)
    cert=H.Pool(A,json.loads((ROOT/'weights_tight672.json').read_text()))
    inc=A.sum(0).max()
    rows=[]
    for line in (ROOT/'b23_mixed672.txt').read_text().splitlines():
        mask,*pairs=line.split()
        g=int(mask)
        steps=[tuple(map(int,s.split(':'))) for s in pairs]
        live=[[b,e] for b,e,z in floors(g,steps)
              if z.max()+12<=b and z.sum()<=inc*b and not cert.certified(b,z)]
        if live:rows.append([g,live])
    print('b23 at rank six:',len(rows),'masks',sum(len(s)for g,s in rows),'allowances',flush=True)
    assert rows==json.loads((ROOT/'b23_tight672.json').read_text())

    # Cut numbers in the order of b23_tight672.json (zero based).
    cuts=[21, 21, 21, 21, 21, 21, 21, 13, 13, 14, 14, 14, 14, 13, 13, 21, 21, 21, 2, 21, 21, 0, 21, 1, 2, 2, 21, 21, 21, 2, 21, 21, 0, 21, 2, 0]
    assert len(rows)==len(cuts)==36
    out=np.empty((10,10),np.int32)
    for (g,steps),j in zip(rows,cuts):
        cap=max(e for b,e in steps)
        p=np.ascontiguousarray(get(g)[j],np.int32)
        assert cap<=588
        assert lib.joint(ptr(p),cap,ptr(out),len(out))==0,(g,j,cap)
    print("b23 after the joint comparison: 0 masks",flush=True)
