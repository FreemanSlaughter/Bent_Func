"""Classification of changing radical at weight 544. See vary544.md."""
from check_bal10 import definitions, wh
from check_r10pairs import forms, gram, mul, Q, sq, hr
from itertools import product
import numpy as np

def spaces(n,d,sub=(0,),before=1):
    """Choose the least basis, retaining the complete subspace list."""
    if d==0:
        yield sub
        return
    for i in range(before,1<<n):
        if all((i^a)>i for a in sub[1:]):
            yield from spaces(n,d-1,sub+tuple(i^a for a in sub),i+1)

def projected():
    H=wh(definitions(520)[0]).reshape(16,64)
    assert set(H[1:,0])=={76,20}
    for i in range(1,16):
        assert H[i,0]==(76 if i<4 or i%4==0 else 20)
    for i in range(1,64):
        if i.bit_count() in (2,5):
            assert H[0,i]==44 and max(abs(H[1:,i]))<=12
    assert abs(H[0,1:]).sum()==1540
    for d in (4,6):
        best=[]
        for a in range(d-4,d+1):
            b=d-a
            X=np.array(list(spaces(6,a)))
            m=0
            for Y in spaces(4,b):
                C=[i for i in range(16) if all(i^j>i for j in Y[1:])]
                u=abs(H[np.array(C)[:,None]^np.array(Y)]).sum(axis=1)
                v=u.max(axis=0)
                v[0]=u[0,0]-260
                m=max(m,int(v[X].sum(axis=1).max()))
            best.append(m)
        assert best==([636,596,580,476,500] if d==4 else [1636,1412,1372,1292,1596])
        print("Rank",d,"absolute sum caps by projection",best)

def flats():
    for w in (464,520,528):
        H=wh(1-2*definitions(w)[0])
        count=0
        for i in range(1,1024):
            j=np.arange(i+1,1024)
            j=j[(i^j)>j]
            for a,b in product([1,-1],repeat=2):
                count+=len(j)
                assert not np.any(H[0]+a*H[i]+b*H[j]+a*b*H[i^j]==4*(544-w))
        assert count==697004
        print("B weight",w//2,"flat choices",count,"matching 0")

def example():
    B=definitions(464)[0]; H=wh(B)
    assert [H[(1<<i)-1] for i in range(11)]==[232,-48,48,8,-8,0,0,-8,8,48,-48]
    L=np.array([int((x%16).bit_count() in (0,3,4)) for x in range(1024)])
    assert (L.sum(),(B+0).sum(),(B^L).sum())==(384,232,312)
    assert np.array_equal(wh(1-2*L),np.array([256*(-1)**(i.bit_count()//2) if i<16 else 0 for i in range(1024)]))
    D=wh((1-2*B)*L)
    mags,cnts=np.unique(abs(D),return_counts=True)
    assert list(mags)==[0,16,80] and list(cnts)==[640,336,48]
    print("Model at 544, absolute differences",list(map(int,mags)),list(map(int,cnts)))

if __name__=='__main__':
    h=sq(Q)
    floors=[min(gram(tuple(sorted(mul(h,p)))) for p in forms() if hr(p)==k) for k in range(1,6)]
    assert floors==[32,42,42,40,50]
    print("Product floors",floors)
    flats()
    projected()
    example()
