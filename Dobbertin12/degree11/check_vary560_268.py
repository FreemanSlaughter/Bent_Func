"""Projection and spectrum bounds for the transverse weight 268 at w=560."""
from check_vary544 import spaces, wh
import numpy as np

def check():
    def p(a):
        return (a.bit_count()+1)//2
    B=np.array([int((p(i&15)+p(i>>4&15)+p(i>>8)-2)%4 in (0,3)) for i in range(1024)])
    assert B.sum()==268
    F=wh(B).reshape(64,16)
    Z={0,16,32,48}
    U={1,2,4,8,15}
    for x in range(16):
        axis=[F[y,x] for y in sorted(Z)]
        assert axis==([268,84,84,84] if x==0 else [28,36,36,36] if x in U else [36,-20,-20,-20])
        assert all(F[x+y,0]==F[y,x] for y in Z)
        if x:
            for j in range(1,16):
                assert sum(map(abs,axis))-sum(abs(F[j+y,x]) for y in Z)>=56
    for d,m in [(4,384),(6,448)]:
        need=268+(1<<(d//2))*(268+m-560)
        best=[]; counts=[]
        for a in range(5):
            X=np.array(list(spaces(4,a)))
            top=hits=0
            for Y in spaces(6,d-a):
                C=[i for i in range(64) if all(i^j>i for j in Y[1:])]
                u=abs(F[np.array(C)[:,None]^np.array(Y)]).sum(axis=1)
                v=u.max(axis=0)
                v[0]=u[0,0]-268
                cap=v[X].sum(axis=1)
                top=max(top,int(cap.max()))
                n=int(sum(cap>=need))
                if n:
                    assert d==6 and Z.issubset(Y)
                    if a in (1,3):
                        assert U.intersection(Y)
                    hits+=n
            best.append(top)
            counts.append(hits)
        assert best==([620,604,620,524,580] if d==4 else [1892,1516,1420,1516,1892])
        assert counts==([0]*5 if d==4 else [1,50,0,50,1])
        print("b 268 rank",d,"required",need,"caps",best,"qualifying pairs",counts)

if __name__=='__main__':
    check()
