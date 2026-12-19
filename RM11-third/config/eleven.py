"""Projection to four bits, followed by three mixed-moment tests in model 11."""
from functools import reduce
from operator import xor
from itertools import combinations_with_replacement, product
import numpy as np
from mixed_check import E,T,q,cost,mixed_survivors
from base import configs

# Use 64-bit signed integers throughout. Every non-bitset sum here has absolute
# value < 100000. The large arrays are indexed by rows of at most 16 cells.
assert list(E) == list(configs())[11][2]
B = np.arange(16)
K = np.array([[1-2*q(i^j) for j in B] for i in B], dtype=np.int64)
H = K*K[0,:]*K[:,0,None]
affine = np.vstack([H,-H]) < 0
tests = np.array([[1]*16]+[list((B>>i)&1) for i in range(4)])
p = np.bincount([x>>6 for x in T], minlength=16)
negref = np.bincount([x>>6 for x in T if q(x&63)], minlength=16)
for b in B:
    assert reduce(xor, ((x&63)^63 for x in T if x>>6==b),0)==0

for b in B:
    seen = {}
    ref = {(u&63)^63 for u in T if u>>6==b}
    assert ref in (set(),{0},{1,2,3},{4,8,12},{16,32,48})
    for a in range(64):
        y = a^63
        support = tuple(bool(y&j) for j in (3,12,48))
        assert (sum(support)%2)==1-q(a)
        assert seen.setdefault(support, cost[64*b+a]) == cost[64*b+a]

def signed_profiles():
    z = np.zeros(16,dtype=np.int64)
    for x in E:
        if x%64==0:
            z[x>>6] = 14
    unknown = np.where(z==0)[0]
    assert len(unknown)==9
    z = np.tile(z,(4**len(unknown),1))
    z[:,unknown] = np.array(list(product([-18,-10,-2,6],repeat=9)))
    h = z@K
    h = h[(abs(h).sum(1)<=32*16)&(h%16==0).all(1)]//16
    return h[((h-p)%2).sum(1)%16==0]

def cost_table():
    # For each b and sign count pair, tabulate minima for all shifted XORs.
    loss = np.full((16,18,18,64),100,dtype=np.int64)
    for b, a in enumerate(loss):
        a[0,0,0] = 0
        for x in range(64):
            j = q(x)
            target = a[1-j:,j:]
            source = a[:17+j,:18-j,np.arange(64)^x^63]
            np.minimum(target,source+cost[64*b+x],out=target)
    return loss

def counts(hs,loss):
    basic = loss.min(axis=3)
    totals = [0,0,0]
    for w in np.unique(abs(hs).sum(1)):
        m = (32-int(w))//2
        extra = np.array([np.bincount(v,minlength=16)
                          for v in combinations_with_replacement(range(16),m)])
        for h in hs[abs(hs).sum(1)==w]:
            neg = extra+np.maximum(-h,0)
            ok = ((neg-negref)@tests.T%2==0).all(1)
            fs = neg[ok]*2+h
            totals[0] += len(fs)
            fs = fs[(abs(fs@H[1:].T)<=16).all(1)]
            totals[1] += len(fs)
            assert (fs<=17).all()
            low = basic[B,(fs+h)//2,(fs-h)//2].sum(1)
            totals[2] += np.count_nonzero(low<=12)
            for f in fs[low<=12]:
                yield f,h
    print("Model 11 after moments, cuts, cost", *totals)
    assert totals==[34103,4061,1931]

def check():
    hs = signed_profiles()
    print("Model 11 signed profiles",len(hs))
    assert len(hs)==1679
    loss = cost_table()
    coarse = 0
    survivors = 0
    for f,h in counts(hs,loss):
        forms = affine[~affine[:,f==0].any(1)]
        if not forms[:,f==2].any(0).all():
            continue
        coarse += 1
        # Nonzero positions of each two-bit projection of the shifted XOR.
        masks = np.unique((forms[:,None,:]|forms[None,:,:]).reshape(-1,16),axis=0)
        masks = masks.astype(np.int64)
        # Keep genuine affine representatives for simultaneous tests.
        maps = {}
        for a,b in product(forms,repeat=2):
            maps.setdefault(tuple(a|b),a.astype(np.int64)+2*b)
        reps = np.array([maps[tuple(row)] for row in masks])
        singles = f==1
        bits = 1<<np.arange(singles.sum())
        maskbits = masks[:,singles]@bits
        target = (h[singles]>0)@bits
        needed = maskbits[:,None]^maskbits[None,:]^target
        i,j,k = np.where(needed[:,:,None]==maskbits)
        value = np.zeros(len(i),dtype=np.int64)
        for b in B:
            x = masks[i,b]+4*masks[j,b]+16*masks[k,b]
            value += loss[b,(f[b]+h[b])//2,(f[b]-h[b])//2,x]
        for s in np.flatnonzero(value<=12):
            assert all(masks[t].sum()<16 for t in (i[s],j[s],k[s]))
            x = reps[i[s]]+4*reps[j[s]]+16*reps[k[s]]
            survivors += 1
            assert mixed_survivors(f,h,x,value[s],loss)==0
    print("Model 11 affine test, XOR costs, mixed moments",coarse,survivors,0)
    assert (coarse,survivors)==(215,91)

if __name__=='__main__':
    check()
