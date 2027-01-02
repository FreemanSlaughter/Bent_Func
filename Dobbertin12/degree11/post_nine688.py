"""Moment and two-period tests. See moment688.md."""
import ctypes as ct
from pathlib import Path
import sys
from collections import Counter

import numpy as np
from check_high640 import wh, par, rank, anf

here=Path(__file__).resolve().parent
lib=ct.CDLL('./punct.so')
lib.init_moments.argtypes=[ct.POINTER(ct.c_int),ct.c_int]
lib.init_moments.restype=None
lib.moment_floor.argtypes=[ct.c_uint64]
lib.punctured.argtypes=[ct.c_uint64]
X=np.arange(2048)
R=[X>>i&X>>k&1 for i in range(11)for k in range(i)]

def kernel(T):
    eig=[x for x in range(512)if x.bit_count()<=3]
    k=rank([sum(int((x&m)==m)<<i for i,m in enumerate(eig))for x in range(512)if not T[x]])
    return len(eig)-k

def derivative(q,x,y):
    z=par(X&x)+2*par(X&y)
    core=[0]
    for r in np.flatnonzero(z[:512]==0):
        if r not in core:core+=[v^int(r) for v in core]
    assert len(core)==128
    F=[q[core^np.flatnonzero(z==r)[0]]for r in range(4)]
    return min((128-max(abs(wh(1-2*f))))//2 for f in F)

def post(t,path):
    boundary=t[0]=='b'
    j=int(t[1:])
    source='boundary688_models.txt' if boundary else 'high688_models.txt'
    d,*a=map(int,(here/source).read_text().splitlines()[j].split())
    T=sum(((X&m)==m).astype(int)for m in a)%2
    assert d==9 and T.sum()==688 and a==anf(T)
    # Every codimension-two flat has at least 60 inactive points.
    w=wh(1-2*T[:512])
    u=np.arange(1,512)
    for s in (-1,1):
        for z in (-1,1):
            S=s*w[u,None]+z*w[u]+s*z*w[u[:,None]^u]
            assert np.all((u[:,None]==u)|(680+S>=480))
    size=kernel(T)
    A=[m for m in a if m.bit_count()==3]
    assert sum((i|j|k)==511 for i in A for j in A for k in A if i<j<k)%2
    lib.init_moments((ct.c_int*len(a))(*a),len(a))
    c=Counter()
    remaining=[]
    for line in path.read_text().splitlines():
        g,h,l=map(int,line.split())
        c['input']+=1
        if h<3*(m:=lib.moment_floor(g)):continue
        c['mom']+=1
        floor=max(3*m,l)
        q=None
        if floor<=574:
            q=T.copy()
            for i,r in enumerate(R):
                if g>>i&1:q^=r
            sp=np.sort(abs(wh(1-2*q)))
            if floor<=sp[-1198:].sum()//32-128-4*348:
                remaining.append((g,h,l,m,'large-b'))
                continue
        x=g>>36&511
        y=g>>45&511
        if g>>54 or not x or not y or x==y:
            remaining.append((g,h,l,m,'couplings'))
            continue
        cap=min(h,705)
        p=lib.punctured(g)
        if 3*p>cap:continue
        c['puncture']+=1
        if q is None:
            q=T.copy()
            for i,r in enumerate(R):
                if g>>i&1:q^=r
        if max(3*p,floor)<=677 or size!=1:
            remaining.append((g,h,l,m,'puncture',p,size))
            continue
        delta=derivative(q,x,y)
        c['derivative']+=1
        if 3*(128+3*delta)<=cap:
            remaining.append((g,h,l,m,'affine',p,delta))
    print(t,c['input'],c['mom'],c['puncture'],c['derivative'],len(remaining),flush=True)
    for row in remaining:print(t,*row)
    return remaining

if __name__=='__main__':
    assert __debug__
    for tag in sys.argv[1:]:
        assert not post(tag,Path('left'+tag))
