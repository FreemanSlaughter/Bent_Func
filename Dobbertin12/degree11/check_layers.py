"""The affine coefficient test for the 0V and VV rows. Pure Python."""
from itertools import combinations,product
from collections import Counter
from functools import reduce
from operator import xor
def extend(X):
    assert not reduce(xor,X)
    return X+tuple(X[0]^b^c for b,c in combinations(X[1:],2))
def affine():
    for X in product(range(4),repeat=5):
        yield extend(X+(reduce(xor,X),))
def reduced(X):
    h=0
    for x in X:
        if x>h+1:return False
        if x==h+1:h=1 if h==0 else 3
    return True

def test(b,k,charge=512):
    # V is 1 on the last 6-k inactive points, b on the first k.
    B=extend((b,)*k+(1,)*(6-k))
    def inside(x,b):
        return x&60==0 or (x^(b<<4))&51==0
    U=[x for x in affine() if reduced(x)]
    assert len(U)==187
    # 16 times an upper bound for the mean absolute character sum.
    cap=[0,16,16,24,32,32,38,40,43,48,48]
    extra=5808-7*(charge+6*48)-32*(8-k if not b else 0)
    total=Counter()
    for y in affine():
        if list(y[:k])!=sorted(y[:k]) or list(y[k:6])!=sorted(y[k:6]):continue
        for u in U:
            # Sorting within equal (B,y) blocks and taking the least
            # GL(2)-representative can be done simultaneously.
            if any(i!=k and y[i]==y[i-1] and u[i]<u[i-1] for i in range(1,6)):continue
            for v in U:
                R=tuple(p+4*q+16*r for p,q,r in zip(u,v,y))
                rem=extra
                for i in range(6):
                    if not B[i] and not R[i]:rem+=112
                    elif not inside(R[i],B[i]):rem-=112
                if rem<0:continue
                total['initial']+=1
                active=[]
                for i in range(6,16):
                    if (B[i] or R[i]) and inside(R[i],B[i]):rem-=112 if B[i] else 80
                    else:active.append(i)
                if rem<0:continue
                total['zero']+=1
                for w in range(64):
                    P=L=D=0
                    for i in active:
                        if inside(w^R[i],B[i]):
                            if B[i]:D+=1
                            elif w==R[i]:P+=1
                            else:L+=1
                    if w:
                        bound=max(cap[t]+cap[P-t+L+D]for t in range(1+P//2))
                    else:
                        assert L+D==0
                        bound=max(2*t+cap[P-t]for t in range(1+P))
                    if 16*(16*P+7*L+9*D-bound)>rem:break
                else:
                    total['left']+=1
    print('V labels',B[:6],'counts',total,flush=True)
    assert not total['left']
if __name__=='__main__':
    test(0,4)
    test(0,2)
    test(2,4)
