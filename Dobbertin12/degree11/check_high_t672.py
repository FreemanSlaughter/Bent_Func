import check_high656hi as H
import check_finish656 as F
import numpy as np, ctypes as ct
from pathlib import Path
import sys, json
from collections import Counter
from itertools import combinations_with_replacement
from functools import cache
H.W=672; H.BASIC=294
F.lib=ct.CDLL('./direct.so');F.lib.setup();F.lib.quick.restype=None
QF=np.zeros((59049,768),dtype=np.int32)
for ix in combinations_with_replacement(range(5),8):
    code=sum(9**i for i in ix)
    QF[code,144:]=H.E.J(code)[:624]
def ptr(a):
    return ct.c_void_p(a.ctypes.data)
def post(n):
 d,A,get,top=H.prepare(n)
 mk=H.masks(n,d)
 X=np.arange(2048)
 _,r,*a=map(int,Path('gen'+n+'.in').read_text().split())
 T=sum(((X&m)==m).astype(int) for m in a[:r])%2
 store=Path(__file__).with_name('t672rows'+n+'.json')
 pi=H.Pool(A,json.loads(store.read_text()) if store.exists() else [])
 rows=[]
 if n=='b21':
    listed=Path(__file__).with_name('b21_masks672.txt').read_text().splitlines()
    pending={int(a.split()[0]) for a in listed}
 tally=Counter()
 @cache
 def slope(g):
    return np.array(H.slopes(d,g<<45,top,mk),dtype=np.int32) if d==10 else np.zeros(len(A),np.int32)
 inc=int(A.sum(0).max())
 K=np.array([(X>>i)&(X>>j)&1 for i in range(11) for j in range(i)],dtype=np.int16)
 for line in Path('left'+n).read_text().splitlines():
    g,hi,lo=map(int,line.split())
    q=(T+((g>>np.arange(55))&1).astype(np.int16)@K)%2
    w=abs(H.wh(1-2*q))
    f=tuple(sorted(Counter(map(int,w[w!=0]//16)).items(),reverse=True))
    u=d<11 and g<(1<<45)
    H.START=295 if u and f==((4,1024),) else 296
    b,e=H.budget((f,u))
    if H.START==296:b=(4*(np.arange(len(b))*2+1))//3
    ok=(e>=lo)&(e<=hi)
    b,e=b[ok],e[ok]
    x=np.ascontiguousarray(get(g),np.int32)
    mu=slope(g>>45)
    b=b.astype(np.int32);e=e.astype(np.int32)
    assert len(e) and 144<=e.min()<=e.max()<768
    Y=np.empty((len(e),len(A)),dtype=np.int32)
    ids=np.empty(len(e),dtype=np.int32)
    m=F.lib.refine(ptr(x),ptr(mu),len(A),ptr(b),ptr(e),len(b),inc,ptr(QF),ptr(Y),ptr(ids))
    if m<=0:
        tally['direct' if m==0 else 'quick']+=1
        continue
    live=[(int(b[i]),int(e[i])) for i in ids[:m] if not pi.certified(int(b[i]),Y[i])]
    if not live:
        tally['dual']+=1
        continue
    if live[0][1]<552:
        # Repeated fourth forms are allowed. Use the two-volume shortcut.
        cap=live[0][1]
        for j in np.argsort(-(H.sj.ranks(x)==3).sum(1),kind='stable'):
            p=np.ascontiguousarray(x[j],np.int32)
            if F.lib.two_vol(ptr(p),cap):
                print('  two volumes',g,'cut',int(j),'cap',cap,flush=True)
                tally['volumes']+=1
                break
        else: raise AssertionError((g,cap))
        continue
    if n in ('4','9','10') or (n=='b21' and g not in pending):
        key=F.compare(g,x,H.sj.ranks(x),d,top,mk,mu,live[0][1])
        tally[key]+=1
        continue
    rows.append((g,live))
 print("model",n,"remaining masks",len(rows),"remaining budgets",sum(len(k) for g,k in rows),
       "other exclusions",dict(sorted(tally.items())),flush=True)
 if n=='b21':
    out=[str(g)+' '+' '.join('%d:%d'%p for p in s) for g,s in rows]
    assert out==listed and len(out)==17 and sum(len(s)for g,s in rows)==219
 else:
    assert not rows, (n, rows[:5])
 expected={
    "b14":(500,27,92,0,0), "b21":(416,213,388,2,12),
    "4":(2870,399,325,2,2), "9":(534,1286,104,57,2), "10":(2587,8619,832,311,0),
    "16":(124,0,9,0,3), "21":(135,0,6,0,0), "22":(342,22,1,0,0), "23":(68,1,0,0,0),
 }
 assert tuple(tally[k] for k in ['direct','quick','dual','stationary','volumes'])==expected[n]
if __name__=='__main__':
 for n in sys.argv[1:]:post(n)
