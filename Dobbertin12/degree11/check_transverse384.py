"""Exact finite tests for transverse384.md. No optimization solver required."""
from collections import Counter
from itertools import combinations, permutations
from check_cosets import check, cross
from check_r10pairs import rank, sq

def masks(n,d):
    return [sum(1<<i for i in c) for c in combinations(range(n),d)]

def bound(F,n=8):
    r=[rank([sum(1<<(x|a) for x in F if not x&a)
             for a in masks(n,j)]) for j in range(n//2-1)]
    return 2*sum(r[:-1])+r[-1]

def gram():
    Q={3,12,48,192}
    G=sq(Q)
    assert bound(G)==46
    for pair in (5,3):
        rem=[v for v in masks(8,2) if not v&pair]
        assert len(rem)==15
        freq=Counter()
        for m in range(1<<15):
            H={v for i,v in enumerate(rem) if m>>i&1}
            t=bound(G^{v|pair for v in H})
            freq[t]+=1
            if pair==5:
                assert t>=40
            elif t<38:
                assert t==32 and H==Q-{3}
        print("Pair",pair,"Gram bounds",sorted(freq.items()))
    G6=sq({3,12,48})
    assert min(bound(G6^{x},6) for x in masks(6,4))==6

def R(x):
    return int((x&3==3)^(x&12==12))
def B(x,y):
    return R(x)^R(y)^R(x^y)
U=range(1,16)
Z=[x for x in range(16) if not R(x)]

def planes():
    lines=[(i,j,i^j) for i,j in combinations(U,2) if (i^j)>j and B(i,j)==0]
    incidence=Counter()
    for line in lines:
        H=[x for x in Z if all(R(x^v)==0 for v in line)]
        assert len(H)==4
        incidence.update(H)
    assert len(lines)==15 and set(incidence.values())=={6}
    for k in U:
        assert sum(k not in H for H in lines)==12
        assert sum(any(B(k,x) for x in H) for H in lines)==12
    print('Isotropic planes',len(lines),'incidence 6, good directions 12')

def selectors():
    W={}
    for p in Z:
        W[p]=next((i,j) for i,j in combinations(U,2)
                  if all(R(p^v) for v in (i,j,i^j)))
    stats=Counter()
    for k,l in permutations(U,2):
        for y in U:
            if y in (k,l) or B(y,k) or B(y,l):continue
            for p in [None]+Z:
                both=[]
                for x in [k,l]:
                    V=[v for v in U if B(v,x) and (p is None or R(p^v))]
                    assert V
                    both.append(V)
                n=sum(any(not B(y,v) for v in V) for V in both)
                stats[n]+=1
                if p is None:assert n==2
                if n==0:
                    assert {max(B(i,v) for i in W[p]) for V in both for v in V}=={0,1}
    for k in U:
        for p in Z:
            assert any(B(v,k) and R(p^v) for v in U)
    print('Rank-four quotient checks by number of isotropic choices',sorted(stats.items()))

def coverage():
    counts=Counter()
    for w,meet,s,a,d,e,z in check():
        if s!=1 or w!=384 or a<=64:continue
        assert not meet
        eta=2*(311-z)-3*(a+d+e)//2
        slack=56*eta-1536+3*(d+e)+4*z-cross(a,d,e)-cross(a,e,d)
        if slack<0:continue
        b=slack//84
        assert b<=36 and d<160
        if b>=16:
            assert d<128 or e<152
        if b>=32:
            if d in (0,64):
                assert 12*24>6*b
            else:
                assert d==e==120 and a<136 and z==0
                assert slack-108*8<32*84
        counts[min(2,b//16)]+=1
    assert sum(counts.values())==234
    print('Rows by ceiling on inactive weight (<16,16-31,32-36)',sorted(counts.items()))

if __name__=='__main__':
    planes()
    selectors()
    coverage()
    gram()
