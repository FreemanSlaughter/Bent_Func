"""Check all residual masks of boundary model 26. See b26_688.md."""
from pathlib import Path
import numpy as np
from check_high640 import par,wh

here=Path(__file__).resolve().parent
x=np.arange(1024)
y=np.arange(512)


def labels(v):
    b=v&-v
    z=x[(x&b)==0]
    z^=-par(z&v)&b
    return z,z^b


def section_floor(T):
    """Lower bound on inactive cost if E has weight 192."""
    bound=192
    for n in range(1,1024):
        for z in labels(n):
            S=int(np.sort(abs(wh(1-2*T[z])))[-16:].sum())
            bound=min(bound,(8*(192-int(T[z].sum()))+2048-S+15)//16)
    return bound


def shifted(T,z):
    """Quadratic parts of possible transverse derivatives on the two label levels."""
    a,b=np.triu_indices(512,1)
    ok=(a>0)&((a^b)>b)
    a,b=a[ok],b[ok]
    assert len(a)==43435
    out={}
    for t in z:
        h=wh(T[t])
        for u in (-1,1):
            for v in (-1,1):
                count=(h[0]+u*h[a]+v*h[b]+u*v*h[a^b])//4
                for k in np.flatnonzero(count>=86):
                    key=int(a[k]),int(b[k])
                    out[key]=min(out.get(key,128),128-int(count[k]))
    return out


def run():
    d,*a=map(int,(here/'boundary688_models.txt').read_text().splitlines()[26].split())
    assert d==10
    T=sum(((x&m)==m).astype(int) for m in a)%2
    assert T.sum()==344
    floor=section_floor(T)
    assert floor>42
    rows=[tuple(map(int,s.split()[1:])) for s in (here/'b688_remaining.txt').read_text().splitlines()
          if s.startswith('26 ')]
    assert len(rows)==15
    monomials=np.array([x>>i&x>>j&1 for i in range(10) for j in range(i)])
    print('weight-192 inactive floor',floor)
    for v in (1,288):
        z=labels(v)
        shifts=shifted(T,z)
        assert len(shifts)==(1 if v==1 else 2)
        subset=[row for row in rows if row[0]>>45==v]
        least=256
        for g,b,e in subset:
            assert b<=42 and e<=626
            q=T^np.bitwise_xor.reduce(monomials[(g>>np.arange(45)&1)>0],axis=0)
            for t in z:
                for r,s in ((0,0),*shifts):
                    p=q[t]^(par(y&r)&par(y&s))
                    delta=256-int(max(abs(wh(1-2*p))))//2
                    least=min(least,delta)
                    assert 3*delta>e
        print('slope',v,'masks',len(subset),'flat cost',min(shifts.values()),'min distance',least)
    assert {g>>45 for g,_,_ in rows}=={1,288}


if __name__=='__main__':
    assert __debug__
    run()
