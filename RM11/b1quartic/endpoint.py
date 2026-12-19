from collections import Counter

def walsh(v):
    out=list(v)
    h=1
    while h<len(v):
        for i in range(len(v)):
            if not i&h:
                out[i],out[i+h]=out[i]+out[i+h],out[i]-out[i+h]
        h*=2
    return out

def pair(x,y): return (x&y).bit_count()&1
def sign(x):return 1-2*(x&1)
def Q(a):return ((a & (a >> 1)) & 5).bit_count() % 2
def pi(y):
    return ((y&1)*((y>>1)&1)) + 2*((y>>2)&1)*((y>>3)&1)+4*(y&1)*((y>>2)&1)+8*((y>>1)&1)*((y>>3)&1)
def shift(y): return (y&1)*((y>>3)&1)

def check():
    Z=[]
    for i in range(512):
        a=i&15
        y=(i>>4)&15
        t=a^pi(y)
        Z.append(4*sign(Q(t)^shift(y))*(3-4*(t==0)))
    H=walsh(Z)
    print(Counter(H))
    print(Counter(map(abs,Z)))
    assert set(H) == {-512,0,512}
    assert sum(z!=0 for z in H)==136
    print([sum(v!=0 for v in H[b::16]) for b in range(16)])
if __name__=='__main__':check()
