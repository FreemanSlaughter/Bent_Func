"""Remaining wt(T)=256 exclusion. Exact binary elimination and integer checks."""
from itertools import combinations
from collections import Counter

def split():
    # Represent an even class of subsets modulo complement by (x,parity(x),0).
    # The outside consists of the four-subsets of a ten-set.
    pts={i if i.bit_count()==4 else i^1023:i&255
         for i in range(512) if i.bit_count() in (4,6)}
    assert len(pts)==210
    outside=sum(1<<i for i in pts.values())
    B=outside^((1<<256)-1)
    piv={}
    for x in range(256):
        if x.bit_count()>4: continue
        v=sum(1<<i for i in range(256) if i&x==x)
        while v&outside:
            i=(v&outside).bit_length()-1
            if i not in piv:
                piv[i]=v
                break
            v^=piv[i]
        else:
            assert v==B
    assert len(piv)==162
    def lift(i):
        v=1<<i
        for j in sorted(piv,reverse=True):
            if v>>j&1: v^=piv[j]
        return v^(1<<i)
    L={i:lift(j) for i,j in pts.items()}
    S={i:(L[i]&outside)^(1<<j) for i,j in pts.items()}
    assert all(S.values())  # no singleton
    weights=set()
    # Fix two four-sets by their intersection size using S_10. Split the
    # remaining <=5 positions as <=2 and <=3. Two-set syndromes are unique.
    for k in range(4):
        a,b=15,15<<(4-k)
        rest=[i for i in pts if i!=a and i!=b]
        D={0:()}
        for i in rest: D[S[i]]=(i,)
        for i,j in combinations(rest,2): D[S[i]^S[j]]=(i,j)
        assert len(D)==1+208+208*207//2
        target=S[a]^S[b]
        def record(t,extra):
            inds=(a,b)+t+extra
            if len(inds)!=len(set(inds)): return
            v=0
            for i in inds: v^=L[i]
            assert v&outside==sum(1<<pts[i] for i in inds)
            weights.add(tuple(sorted((v.bit_count(),(B^v).bit_count()))))
        for s,t in D.items():
            if target^s in D: record(t,D[target^s])
        for i,j,h in combinations(rest,3):
            val=target^S[i]^S[j]^S[h]
            if val in D: record((i,j,h),D[val])
    assert weights=={(16,40),(16,44),(28,32)}
    print("Nonempty overlaps of size at most seven",sorted(weights))

def possible(a):
    return a in (0,64) or a>=96

def allowed(a,d):
    a,d=sorted((a,d))
    if not a: return d in (184,216) or d>=224
    return a+d>=248 or (a,d) in ((64,160),(64,176),(112,128))

def light(a,d):
    return a+d < (248 if a*d else 224)

def profiles():
    counts=Counter()
    for c in range(96,12888//27+1,4):
        upper=(12888-27*c)//30
        U={}
        for a in range(0,upper+1,4):
            if not possible(a): continue
            vals=[u for u in range(0,c//2+1,4)
                  if possible(u) and possible(c-u)
                  and allowed(a,u) and allowed(a,c-u)]
            if vals: U[a]=vals
        def generate(A,total):
            if len(A)==7:
                if total%4==0 and 4*A[-1]<=total: yield A,total//4
                return
            for a in U:
                if A and a<A[-1]: continue
                if total+(7-len(A))*a>4*upper: break
                yield from generate(A+(a,),total+a)
        for A,b in generate((),0):
            cost=12888-30*b-27*c
            F=[a for a in A if all(light(a,u) for u in U[a])]
            EZ=(c<128 or any(all(light(a,c-u) for u in U[a]) for a in A)
                or (len(F)>=4 and sum(min(U[a]) for a in A)>4*(c-128)))
            if not b:
                assert cost<12*128+40*31+(c if EZ else 0)
                continue
            counts[c]+=1
            assert EZ
            assert (b<128 or len(F)>=4 or (F and b-max(F)<128)
                    or (len(F)>=2 and 2*b-sum(A[:3])<256))
            assert cost<c+9*128
    print("Nonzero b",sorted(counts.items()),"total",sum(counts.values()))

if __name__=="__main__":
    split()
    profiles()
