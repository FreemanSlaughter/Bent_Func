"""Final counts for degree nine, disjoint triples. See last448.md."""
from check_planes448 import filter1,table,possible,Avals,form,polar,rks,product
import numpy as np

def verify():
    sh=(0,5,1,0,0,0)
    q=form(sh)
    for n,m in product(range(1,8),repeat=2):
        u=polar(q,n,m)
        assert rks(u)==((4,)*4 if n&1 else (3,)*4)
        assert len({frozenset(f) for f in u})==4
    c,z,b,g=filter1(sh)
    high=table((4,)*4)[c//2,z]
    low=table((3,)*4)[c//2,z]
    assert set(map(int,c))=={32,128,320,368,*range(256,278,2)}
    for t in (128,320):
        j=c==t
        bound=(4*(283-z[j])-3*t)//3
        a=80 if t==128 else 32
        f=88 if t==128 else 48
        assert np.all(high[j]>=a)
        assert np.all(28*f+21*low[j]>16*bound)
        assert not any(possible(4,u,d) for u in Avals() if a<u<f
                       for d in Avals() if 4*d<=t)
        assert min(d for d in Avals() if possible(4,a,d))==t//4
        print("c",t,"b at most",max(bound),"forced high section",a,"odd weights",t//4)
    j=(c>=256)&(c<=276)
    assert np.all(high[j]>=56)
    assert 28*56+21*32>16*121
    print("Intermediate c: smallest high section at least",high[j].min(),
          "largest individual odd section on a zero low plane at most",c[j].max()-3*64)
    assert 196+3*368//4+72>480
    print("Last disjoint-triple comparisons passed")

if __name__=="__main__":
    verify()
