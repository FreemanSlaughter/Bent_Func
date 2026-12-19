"""Prepare exhaustive 14-bit normalizer tests for the C++17 checker."""
from basis import columns, bitset
from itertools import combinations
from subprocess import run
from tempfile import TemporaryDirectory
from pathlib import Path
from random import Random

def truth(p):
    for i in range(14):
        j=1<<i
        p ^= (p & (((1<<16384)-1)//((1<<j)+1))) << j
    return p

def prepare(a, path):
    B,orb=columns(a)
    n=len(B)
    l=sum(t>=2 for t,y,m,p in B)
    masks=[sum(1<<k for i in bitset(m) for k in orb(i)) for _,_,m,p in B]
    tables=[truth(x) for x in masks]
    R=[i for i in range(16384) if i.bit_count()>=10 and i==orb(i)[0]]
    cube=[sum(1<<x for x in range(16384) if not (x & ~s)) for s in R]
    # Columns of the cubic equations, stored as packed binary vectors.
    parity=1<<len(R)
    D={0:parity}
    for d in range(1,4):
        for I in combinations(range(n),d):
            x=(1<<16384)-1
            for i in I:
                x &= tables[i]
            c=[(x&m).bit_count() for m in cube]
            assert all((t<<(d-1))%4==0 for t in c)
            v=sum(((t>>(3-d))&1)<<i for i,t in enumerate(c))
            if d==1 and x>>(16383):v|=parity
            if v:D[sum(1<<k for k in I)]=v
    # Reduce modulo the span of every column nonlinear in the last n-l bits.
    pivot={}
    def reduce(v):
        for i in sorted(pivot,reverse=True):
            if v>>i&1:v ^= pivot[i]
        return v
    for k,v in D.items():
        if (k>>l).bit_count()>=2:
            w=reduce(v)
            if w:pivot[w.bit_length()-1]=w
    free=[i for i in range(len(R)+1) if i not in pivot]
    assert len(free)<=64
    def pack(v):
        v=reduce(v)
        return sum(((v>>i)&1)<<j for j,i in enumerate(free))
    print('Multiplier',a,'orbit bits',n,'outer bits',l,'equations including parity',len(R)+1,
          'projected equations',len(free),flush=True)
    # Cross-check the expansion against actual subcube weights.
    rng=Random(1400+a)
    for _ in range(24):
        choice=rng.randrange(1<<n)
        t=u=0
        for i in bitset(choice):
            t ^= tables[i]
        for k,v in D.items():
            if k & choice == k:
                u ^= v
        assert all((t&m).bit_count()%4==0 for m in cube)
        check=sum((((t&m).bit_count()//4)&1)<<i for i,m in enumerate(cube))
        if not t>>16383:
            check |= parity
        assert check==u
    with open(path,'w') as f:
        print(n,l,len(D),file=f)
        for k,v in D.items():
            print(k,pack(v),v%2**64,v>>64,file=f)
        for t in tables:
            print(*[(t>>(64*j))%(1<<64) for j in range(256)],file=f)

if __name__=='__main__':
    root=Path(__file__).resolve().parent
    with TemporaryDirectory() as tmp:
        checker=Path(tmp)/'checker'
        data=Path(tmp)/'test.in'
        run(['g++','-std=c++17','-O3','-march=native',root/'check.cpp','-o',checker],check=True)
        for a in (9,13):
            prepare(a,data)
            with open(data) as f:
                run([checker],stdin=f,check=True)
