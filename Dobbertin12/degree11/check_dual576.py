"""Exact two-mask certificates in biasedvar576.md. Requires NumPy 2."""
from itertools import product
import json
from pathlib import Path
import numpy as np
from check_bal10 import wh

x=np.arange(1024)
w=np.bitwise_count(x).astype(int)
q0=((w+1)//2-1)%2
B=1^((w&3)==3)^(w>>2&1)
L=(x&1)*(1^(np.bitwise_count(x&126).astype(int)%2))
Q=q0^L
Y=[B^L*q0^((np.bitwise_count(x&126).astype(int)+1)//2&1)]
assert Q.sum()==496 and B.sum()==232
for y in Y:
    s=y*(1-Q)
    assert s.sum()==66 and max(abs(wh(s)[1:]))==26

# Even-side local inequality, using the exact signs of the first X slice.
def check_local():
    for q,A,M in product(range(2),repeat=3):
        for h,k in product(range(-18,19,2), repeat=2):
            if (h-2*q-4*A)%8 or (k-2*q-4*(A^M))%8: continue
            d=((k-h-4*M)//8)%2
            cost=512+136*q-h*h-k*k
            if M:
                assert cost>=(224*(A^1^d) if q else 112)
            elif q:
                assert cost+4*(1-2*(A^d))*(h+k)>=144-32*d
            else:
                assert cost>=224*(A^d)-32*d

def cells(mask):
    i=x*0
    for part in [1,126,896]:
        for m in [part&mask,part&~mask]:
            i=i*(m.bit_count()+1)+np.bitwise_count(m&x).astype(int)
    return i

def checks():
    for h,i,j0 in product(range(2),range(7),range(4)):
        mask=h+2*((1<<i)-1)+128*((1<<j0)-1)
        s=np.bitwise_count(x&mask).astype(int)&1
        j=next(j for j in range(1024)if np.array_equal(Q[x^j]^Q^Q[j]^Q[0],s))
        R=Q[x^j]
        for y in Y:
            K=y[x^j]^(R*s)
            for q in [q0,1-q0]:
                M=R^q
                g=4*q*(1-M)*(1-2*(K^L))
                base=224*66+112*sum(M*(1-q))+144*sum(q*(1-M))-32*64
                yield cells(mask),g,base-136*sum(q)+2048

def test(item,cert):
    I,g,cost=item
    assert all(type(v)==int and abs(v)<100000 for v in cert)
    h=cert[0]
    assert h>0 and len(cert)==max(I)+2
    f=np.array(cert[1:],dtype=np.int64)[I]
    v=np.full(1024,10**12)
    for p,t in product(range(-17,18,2),repeat=2):
        ok=((p-1+2*q0-4*B)%8==0)&((t-1+2*q0-4*(B^L))%8==0)
        if (p-t)%16:ok&=L==1
        v[ok]=np.minimum(v[ok],h*(510-p*p-t*t)-(p+t)*f[ok])
    assert v.max()<10**12
    return cost*h+v.sum()-np.maximum(abs(wh(g))*h,abs(wh(f))).sum()

if __name__=='__main__':
    check_local()
    certs=json.loads(Path(__file__).with_suffix('.json').read_text())
    scores=[test(item,cert) for item,cert in zip(checks(),certs,strict=True)]
    assert min(scores)>0 and len(scores)==112
    print('Certificates',len(scores),'minimum scaled excess',min(scores))
