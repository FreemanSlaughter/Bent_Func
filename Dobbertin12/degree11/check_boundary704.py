"""Polar and slope configurations for boundary704.md. See verify_boundary704.sh."""
from check_high672 import verify_pairs, restricted, greedy
from check_high640 import rank, gl, spaces
from check_boundary688 import clear, rows
from itertools import permutations
from functools import cache
import check_nine648 as cuts

def polars():
    ab,ac,cd,ef,ae,bd,be=[(0,1)],[(0,2)],[(2,3)],[(4,5)],[(0,4)],[(1,3)],[(1,4)]
    yield [],[]
    yield [],ab
    yield [],ab+cd
    yield ab,ac
    yield ab,cd
    yield ac,ab+cd
    yield ae,ab+cd
    yield ab+cd,ab+ef
    yield ac+bd,ae+[(1,5)]
    yield ab+cd,ac+be
    yield ab+cd,ac+bd+cd

@cache
def images(l):
    seen=set()
    ans=[]
    for R in spaces(6,l):
        if R in seen:continue
        for g in gl:
            seen.add(tuple(greedy([int(g[r&7]+8*g[r>>3]) for r in R])))
        ans.append(([r&7 for r in R],[r>>3 for r in R]))
    return ans

def masks(t,S):
    for l in range(min(6-t,sum(sorted(map(max,S))[:2]))+1):
        for v,w in images(l):
            a,b,c=rank(v),rank(w),rank([x^y for x,y in zip(v,w)])
            if a<=max(S[0]) and b<=max(S[1]) and c<=max(S[2]):yield v,w

def couples(p,q,signs):
    t=1+max((max(l)for l in p+q),default=-1)
    P,Q=rows(p,t),rows(q,t)
    R=[x^y for x,y in zip(P,Q)]
    piv=clear(P,Q,t)
    S=[{l for k,l,_ in cuts.D9[s]if 2*k==rank(r)} if s else set(range(4))for s,r in zip(signs,[P,Q,R])]
    if not all(S):return
    for v,w in masks(t,S):
        for h in restricted(v,w,t):
            m=[0]*(2*t)
            for i,j in zip(piv,h):m[i]=j
            a=m[:t]+v;b=m[t:]+w
            for s,r,z in zip(S,[P,Q,R],[a,b,[x^y for x,y in zip(a,b)]]):
                if rank([x+(u<<t)for x,u in zip(r+[0]*len(v),z)])-rank(r) not in s:break
            else:yield a,b

def types():
    for name,M in zip('ABCD',[(128,128,0),(128,96,32),(128,64,64),(96,96,64)]):
        for i,(p,q) in enumerate(polars()):
            t=1+max((max(l)for l in p+q),default=-1)
            r=[rank(rows(e,t))for e in [p,q,p+q]]
            seen=set()
            for signs in sorted(set(permutations(M)),reverse=True):
                if any(s and h not in {2*k for k,l,_ in cuts.D9[s]}for h,s in zip(r,signs)):continue
                key=tuple(sorted(zip(r,signs)))
                if key in seen:continue
                seen.add(key)
                yield name+str(i),p,q,signs

def encode(p):
    return sum(1<<(i*(i-1)//2+j) for j,i in p)

if __name__=='__main__':
    assert __debug__
    verify_pairs()
    assert [a for a in cuts.survivors(704)[0] if a[0]=="boundary"]==[
      ("boundary",256,64,[(192,192,256),(192,208,240),(192,224,224),(208,208,224)]),
      ("boundary",264,64,[(208,208,224)]),("boundary",272,64,[(208,208,224)])]
    for name,p,q,signs in types():
        tag=name+'_'+','.join(map(str,signs))
        for a,b in couples(p,q,signs):
            print(tag,len(a),encode(p),encode(q),*a,*b,*signs)
