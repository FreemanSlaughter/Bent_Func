"""Dobbertin's iteration starting with a three-bit function, in integer arithmetic."""
from collections import Counter
def parity(x): return x.bit_count() & 1
def g3(x): return ((x&1) & (x>>1)) ^ (x>>2)
def doubled(g,k):
    def f(z):
        x,y=z%(1<<k),z>>k
        return parity(x&y) if y else g(x)
    return f
g6=doubled(g3,3)
g12=doubled(g6,6)
for bits,fn,peak in [(3,g3,4),(6,g6,12),(12,g12,76)]:
    n=1<<bits
    W=[1-2*fn(i) for i in range(n)]
    assert set(W)=={-1,1} and sum(W)==0
    for k in range(bits):
        d=1<<k
        for a in range(n):
            if not a&d:
                W[a],W[a+d]=W[a]+W[a+d], W[a]-W[a+d]
    assert W[0]==0 and max(map(abs,W))==peak and sum(w*w for w in W)==n*n
    print(bits,'bits, NL',(n-peak)//2, 'Walsh magnitude distribution',sorted(Counter(map(abs,W)).items()))
