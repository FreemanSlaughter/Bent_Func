"""Six-label pure cubic analysis at u=448. See six448.md."""
from itertools import permutations, combinations
import numpy as np
from check_switch544 import walsh, bits, E, Y, Q, L, A, monomials

# Nonzero elements of the affine circuit of seven coordinate forms.
R = np.array([[sum((x>>j&1)<<i for i,j in enumerate(p[:6]))^((x>>p[6]&1)*63)
               for x in range(64)] for p in permutations(range(7))])
T = Y.T@Y%2
F = A ^ ((bits(15).T@monomials(Y))%2)
u = (36-abs(walsh((1-2*F)*(1-Q))).max(1))//2
e = np.vstack([E,np.ones(16,int)])
labels = bits(15).T.reshape(-1,3,5)@e%2
labels = labels[:,0]+2*labels[:,1]+4*labels[:,2]
change = (np.ptp(labels,axis=1)>0)

def directions():
    seen = set()
    for a,b,c in combinations(range(1,64),3):
        span = sorted([0,a,b,a^b,c,c^a,c^b,a^b^c])
        if len(set(span))<8 or tuple(span) in seen:
            continue
        seen.update(map(tuple,np.sort(R[:,span],axis=1)))
        yield [a,b,c]
    assert len(seen)==1395

tests={}
def check(normals):
    flats = np.all(T[normals]==bits(3).T[:,:,None],axis=1).astype(int)
    # On the six L labels the six constants of the sign on the graph,
    # after adding delta, have odd parity. Minimize the six counts.
    x = ((T^A^Q)@flats.T)[:,labels[:,L==1]]
    sx = np.minimum(x,8-x)
    odd = (1+(x>4).sum(axis=-1))%2
    inside = (sx.sum(axis=-1)+odd*(8-2*sx.max(axis=-1))).min(axis=0)
    w = inside+((flats@(1-A))[labels[:,L==0]]).sum(axis=-1)
    P = np.array([(36-abs(walsh((1-2*(F^d))*(1-Q))).max(1))//2 for d in flats])
    idx = np.where(6*w.min()+336+70*P.min(axis=0)+6*u<=916)[0]
    best = 999999
    survivors=set()
    for g in idx:
        f=(F[g]^T)
        k=np.vstack([f,f^1])*(1-Q)
        low=(7*k.sum(axis=1)[:,None]-6*(k@flats.T)).min(0)
        low=np.minimum(low,96+u[g])
        for shift in range(8):
            j=labels^shift
            bound=6*w+336+7*P[j[:,L==0],g].sum(axis=1)+low[j[:,L==1]].sum(axis=1)
            best=min(best,bound[change].min())
            for t in np.where(bound<=916)[0]:
                assert not change[t]
                assert P[j[t,0],g]==1
                a=j[t,0]
                assert low[a]>=1 and w[t]>=48
                slopes=(F[g]^flats[a]^T)@(1-Q)
                assert sorted(np.minimum(slopes,36-slopes))[:2]==[1,15]
                # Legal masks for g, quotient by adding Q.
                h=min(g,32767^g)
                if h==0:
                    assert low[a]==1
                else:
                    assert low[a]>=11
                tests[int(h)]=min(tests.get(int(h),1000),int(low[a]))
                survivors.add((int(g),int(labels[t,0]),int(j[t,0])))
    print('Normals',normals,'min W',int(w.min()),'polars',len(idx),
          'changing labels',int(best) if len(idx) else 'precluded',
          'constant records',len(survivors),flush=True)
    return len(survivors)

counts=[check(f) for f in directions()]
print('Counts',counts)
assert counts==[24,0,0,0,0,24,0,0,0]
import subprocess, sys
x=L[:,None]*Q*(1-2*A)
changes=bits(6).T@np.eye(16,dtype=int)[L==1]
delta=64*168-4*np.maximum(0,abs(walsh(((1-2*changes[:,:,None])*x).reshape(-1,1024)))-16).sum(1)
assert delta.min()==2816
data=''.join(' '.join(map(str,[g,*np.where(Q,2,F[g])]))+'\n' for g in tests)
out=subprocess.run([sys.argv[1]],input=data,text=True,check=True,capture_output=True)
pen=dict(map(int,r.split()) for r in out.stdout.splitlines())
assert set(pen)==set(tests)
for g in sorted(tests):
    charge=192*96+2240+32*6*tests[g]+pen[g]+(2816 if g==0 else 1536)
    assert charge>29312
    print('Polar, local bound, odd penalty, total',g,tests[g],pen[g],charge)
