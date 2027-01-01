"""Preliminary costs for two internal classes, no pure u term, H=abc."""
from fractions import Fraction
from itertools import product

def cap(k):
    # Signed sums of k characters. Their second moment is k.
    if k==0:return 0
    n=max(i for i in range(k+1) if i%2==k%2 and i*i<=k)
    return 16*(n+Fraction(k-n*n,2*n+2))

def theta(k):
    return max(0,32*(9*k-cap(k)))

def residual(a,b,c,d):
    match_zero=min(96*(b+c+d-i)+theta(i)for i in range(b+1))
    return match_zero,96*(a+b)

def check_weights():
    vals=[]
    for r in range(4):
        q=[9<<i for i in range(r)]
        row=[]
        for U,V,C in product(range(16),range(8),range(2)):
            w=sum((int((x&7)==0)+sum((t&x)==t for t in q)
                  +(x&(V+8*U)).bit_count()+C)%2 for x in range(128))
            row.append(w)
            if r==0:
                assert w==(64 if U else (48 if C else 80)if V else (112 if C else 16))
            if r==1:
                if U==1 and V<=1:assert w==(32 if C==V else 96)
                elif U==0:assert w in (48,80)
                else:assert w==64
            if r==2:
                ok=U<4 and (V>>2)==int(U==0)
                sign=((V&U).bit_count()+(V>>2))%2
                assert w==((48 if C==sign else 80)if ok else 64)
        vals.append(min(row))
    return vals

def run():
    m=check_weights()
    assert m==[16,32,48,56]
    assert min(theta(i)+96*(4-i)for i in range(5))==128
    assert min(theta(i)+96*(6-i)for i in range(7))==320
    assert theta(6)>=512
    low=5808
    good=[]
    for r,t,n in product(range(4),range(4),(2,4)):
        if r>t or r==t==0:continue
        k=[0]*4
        k[r]+=8-n
        k[t]+=2+n
        base=7*(m[r]*n+m[t]*(6-n))+176*k[0]+32*k[1]
        e,f=residual(*k)
        low=min(low,base+min(e,f))
        if t-r>1:continue
        if r==t and n==4:continue
        keep=(r,t,n,2448-base-e,2448-base-f)
        good.append(keep)
    assert low==2016
    assert good==[(0,1,2,16,-816),(0,1,4,336,-304),
                  (1,1,2,80,-176),(1,2,2,-240,-112),
                  (1,2,4,48,368),(2,2,2,-528,432),
                  (2,3,2,-752,208),(2,3,4,-640,320),
                  (3,3,2,-864,96)]
    print('Single-triple, two-class pure-zero checks passed.')

if __name__=='__main__':run()
