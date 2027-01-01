"""Verify the varying radical classification at weight 576. See vary576.md."""
import check_vary568
from check_vary568 import wh, word, restrictions
from check_r10pairs import Q, forms, gram, hr, mul, sq
from itertools import product
import numpy as np
from check_gap564 import SIGNS
from collections import Counter
import pathlib,re
def W(b,j):
    if b!=280:return word(b,j)
    x=np.arange(1024)
    v=np.bitwise_count(x&(x>>1)&341).astype(int)>>1&1
    keys=re.findall(r'add\(\{(.*?)\}',pathlib.Path(check_vary568.__file__).with_name('model280.hpp').read_text())
    for i in map(int,keys[j-1].split(',')):v^=(x&i)==i
    return v
def rank_two(B):
    h = wh(1-2*B)
    n = count = 0
    k = np.arange(1024)
    target = 576-2*B.sum()
    cnt=Counter()

    for i in range(1, 1024):
        j = np.arange(i+1, 1024)
        j = j[(i ^ j) > j]
        for a, c in product([1, -1], repeat=2):
            n += len(j)
            matches = j[h[0]+a*h[i]+c*h[j]+a*c*h[i ^ j] == 4*target]
            count += len(matches)
            for v in matches:
                D = h[k]+a*h[k ^ i]+c*h[k ^ v]+a*c*h[k ^ v ^ i]
                m=int(abs(D).max()//4)
                cnt[m]+=1

    assert n == 697004
    assert cnt == Counter({112:count})
    return count
def signs(vals, target):
    def extend(k, signs, budget):
        if len(signs) == len(vals):
            if budget==0:
                yield signs
            return
        new = vals[len(signs):2*len(signs)]
        choices = SIGNS[k]*signs
        losses = abs(new).sum()+choices@new
        for i in np.flatnonzero(losses <= budget):
            yield from extend(k+1, np.r_[signs, choices[i]], budget-losses[i])
    assert vals[0] == 0
    yield from extend(0, np.ones(1, dtype=int), abs(vals).sum()-target)


def rank_eight():
    cases=list(forms())
    assert len(cases)==512
    pairs={hr(set(p)^set(Q)) for p in cases if hr(p)==4 and
           gram(tuple(sorted(mul(sq(Q),p))))<=48}
    assert pairs=={1}
    c=Counter()
    for a in range(1,256):
     for b in range(a+1,256):
      d=a^b^255
      if d<=b or min(s.bit_count() for s in[a,b,d])<2:continue
      w=(np.array([a,b,d])[:,None]>>np.arange(8)&1)
      G=np.eye(8,dtype=int)^((w.T@w)%2)
      x=G.copy()
      q=np.eye(8,dtype=int)
      for i in range(8):
        k=np.where(x[i:,i])[0]
        if not len(k):break
        j=i+k[0]
        x[[i,j]]=x[[j,i]];q[[i,j]]=q[[j,i]]
        k=np.flatnonzero(x[:,i]);k=k[k!=i]
        x[k]^=x[i];q[k]^=q[i]
      else:
        assert np.array_equal(q@G%2,np.eye(8))
        if not ((w@np.tril(q,-1)*w).sum(1)%2).any():
          vals=(np.arange(256)[:,None]>>np.arange(8)&1)
          t=((vals@np.tril(q,-1)*vals).sum(1)%2).sum()
          c[(int(t),tuple(sorted([s.bit_count() for s in [a,b,d]])))] +=1

    assert c=={(136,(4,5,5)):840,(136,(4,4,4)):420}
    print('Rank eight, candidates by weight of L and three vector weights',sorted(c.items()))

def main():
    rank_eight()
    x=np.arange(1024)
    B=W(232,1)
    L=(x&1)*(1^(np.bitwise_count(x&126).astype(int)%2))
    assert (int(B.sum()),int((B^L).sum()),int(L.sum()))==(232,344,256)
    for b,j,f,r4,r6 in [(232,1,13860,2,3),(260,1,42,127,302),(264,1,30,47,262),
            (268,1,0,75,232),(272,1,0,43,56),(272,2,0,63,51),(272,3,0,11,47),
            (276,1,4,1,68),(276,2,0,0,49),(280,1,1,0,0),(280,2,2,0,0),(280,3,0,0,0)]:
        B=W(b,j)
        assert B.sum()==b and rank_two(B)==f
        F=wh(B)
        F[0]=0
        for d,expected in [(4,r4),(6,r6)]:
            m=512-(512>>(d//2))
            if (576-2*b)**2<m:
                assert not expected
                continue
            target=b+(1<<(d//2))*(b+m-576)
            if b==232:
                def clique(k):
                    z=((1<<k)-1)<<(d-1)
                    return F[np.arange(1<<d)%(1<<(d-1)) ^ ((np.arange(1<<d)>>(d-1))*z)]
                vals=(clique(k) for k in range(1,expected+1))
            else:
                vals=restrictions(F,d,target)
            count=matches=0
            for v in vals:
                count+=1
                for s in signs(v,target):
                    matches+=1
                    assert s.sum()==0
            assert count==expected and matches==int(b==232 and d==4)
        print('Weight',b,'model',j,'rank two before peak and spaces checked at ranks four and six',f,r4,r6)

if __name__=='__main__':
    main()
