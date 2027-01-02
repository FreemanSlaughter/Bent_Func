"""Phase exclusions at 672 for core dimensions eight and nine.
Run via bash verify_core672.sh, optionally with model numbers, e.g. t12 b0.
"""
import json
from census672 import high, alternate, word
from check_triples672 import model
import sys,subprocess
import numpy as np, ctypes as ct
from pathlib import Path
import check_high656hi as H
H.W=672
H.BASIC=294
HERE=Path(__file__).resolve().parent
def prep(n):
 f=Path('gen'+n+'.in')
 with f.open() as src,open('c'+n,'w') as dst:
    subprocess.run(['./cuts'],stdin=src,stdout=dst,stderr=subprocess.PIPE,check=True)
 d,A,get,top=H.prepare(n)
 B=get(0)
 M=np.stack([get(1<<i)[:,0]^B[:,0] for i in range(55)],axis=1)
 with open('map'+n,'w') as w:
    print(len(A),A.sum(0).max(),len(H.sj.weights),file=w)
    print(*H.sj.weights,file=w)
    for y in H.E.Y:print(*y,file=w)
    for i in range(len(B)):print(*B[i],*M[i],file=w)
 print(n,d,len(A),int(A.sum(0).max()),H.flag(n),flush=True)

import check_finish656 as F
from collections import Counter
extra=ct.CDLL("./extra.so")
def partners(p):
 a=np.ascontiguousarray(p,np.int32)
 return divmod(extra.partners(ct.c_void_p(a.ctypes.data)),10)
H.countcached=partners
def intersection(n,g,A,b,y):
    if n=='n0' and g==598484387375120:
        assert b<=30 and min(y[[3,4]])>=28
        assert 4*(A[3]@A[4])==32
    else:
        return False
    return True

def highrank(A,x,r,steps):
    assert max(b for b,e in steps)<=46 and max(e for b,e in steps)<=632
    ix=[1,3,4,5]
    for j in ix:
        assert sorted(r[j])==[3]*4+[4]*4
        p=np.ascontiguousarray(x[j],np.int32)
        best=F.lib.minfloor(ct.c_void_p(p.ctypes.data),36)
        assert best>632
    assert min(H.E.Y[4,:H.sj.weights.index(34)+1])>=90
    # No support of size 46 in the 11-bit space can hit these four cuts
    # 36 times each. Each core point occurs four times.
    assert 2*46+4*np.maximum(A[ix].sum(0)-2,0).sum()<4*36

def boundary17(g,d,A,top,mk,x,r,steps):
    assert steps==[(4*(D-295)//3,1920-4*D) for D in range(320,338,2)]
    idx=[2,3,11,12,4,5,8,9,15,16,17,18]
    m=A[idx].sum(0)
    assert m.max()==6 and (m+A[idx[:4]].sum(0)).max()==8
    assert 2*4*24+8*16>8*38 and 12*24>6*46 and 12*28>6*54
    options=F.directions(d,g,top)
    for j,i in enumerate(idx):
        assert sorted(r[i])==[2]*2+[3]*6
        mu,h=max(options[v] for v in mk[i] if v in options)
        assert mu==128 and all((h&row).bit_count()%2==0 for z in x[i] for row in F.rows(int(z)))
        t=np.ascontiguousarray(x[i],np.int32)
        addr=ct.c_void_p(t.ctypes.data)
        assert F.lib.smin(addr,h)==(672 if j<4 else 624)
        assert F.lib.min24(addr,h)==(624 if j<4 else 648)

def post(n):
 d,A,get,top=H.prepare(n)
 inc=A.sum(0).max()
 mk=H.masks(n,d)
 stats=Counter()
 active=[]
 for line in Path('p'+n).read_text().splitlines():
    p,v=line.split(':')
    g,hi,lo,u=map(int,p.split())
    f=tuple(tuple(map(int,t.split('.'))) for t in v.split())
    H.START=295 if u and f==((4,1024),) else 296
    b,e=H.budget((f,u))
    if H.START==296:
        b=(4*(np.arange(len(b))*2+1))//3

    ok=(e>=lo)&(e<=hi if H.START==296 else e<768)
    if not ok.any():stats['pair']+=1;continue
    b,e=b[ok],e[ok]
    x=get(g);r=H.sj.ranks(x)
    mu=H.slopes(d,g,top,mk)
    assert e.max()<768
    Y=H.floors(x,r,e,mu)
    ok=(Y.max(0)<=b) & (Y.sum(0)<=b*inc)
    if not ok.any():stats['direct']+=1;continue
    steps=[(int(b[i]),int(e[i]))for i in np.flatnonzero(ok)]
    best=steps[0][1]
    f=0
    for j in np.argsort(-(r==3).sum(1)):
        if not mu[j]:continue
        p=np.ascontiguousarray(x[j],np.int32)
        w=(ct.c_int*4)()
        F.lib.quick(ct.c_void_p(p.ctypes.data),mu[j],w)
        f=max(f,min(w))
        if f>best:break
    if f>best:stats['quick']+=1;continue
    steps=[(a,c)for a,c in steps if c>=f]
    active.append((g,steps))

 pool=H.Pool(A,certificates.get(n,[]))
 for g,steps in active:
    x=get(g);r=H.sj.ranks(x)
    mu=H.slopes(d,g,top,mk)
    Y=H.floors(x,r,np.array([e for b,e in steps]),mu)
    pending=[e for i,(b,e) in enumerate(steps) if not pool.certified(b,Y[:,i])]
    if not pending:
        stats['dual']+=1
    elif n=='n0' and all(intersection(n,g,A,b,Y[:,i]) for i,(b,e) in enumerate(steps) if e in pending):
        stats['intersection']+=1
    elif n=='n1' and g==598409341839888:
        highrank(A,x,r,[(b,e) for b,e in steps if e in pending])
        stats['intersection']+=1
    elif n=='b17' and g in (9051196899729568,9051201194696864):
        boundary17(g,d,A,top,mk,x,r,[(b,e) for b,e in steps if e in pending])
        stats['intersection']+=1
    else:
        stats[F.compare(g,x,r,d,top,mk,mu,max(pending))]+=1
 return stats

def verify(n,expected):
 if n.startswith('t'):
    t=model(int(n[1:]))
 else:
    t=word(dict(list(high())+list(alternate()))[n])
 H.write_model(n,t)
 prep(n)
 with open('gen'+n+'.in') as f,open('p'+n,'w') as dest:
    run=subprocess.run(['./phase',str(H.flag(n)),'map'+n],stdin=f,stdout=dest,stderr=subprocess.PIPE,text=True,check=True)
 a,b,c=map(int,run.stderr.splitlines()[-1].split()[2:])
 k=len(Path('p'+n).read_text().splitlines())
 stats=post(n)
 assert sum(stats.values())==k
 result=[a,b,c,k,stats['direct'],stats['quick'],stats['dual'],stats['stationary'],stats['volumes'],stats['intersection'],stats['left']]
 print('checked',n,*result,flush=True)
 assert result==expected,(n,result,expected,stats)
if __name__=='__main__':
 assert __debug__
 F.lib=ct.CDLL('./finish.so');F.lib.setup()
 certificates=json.loads((HERE/'core672.json').read_text())
 rows=(HERE/'core672_checks.txt').read_text().splitlines()[1:]
 data={s.split()[0]:list(map(int,s.split()[1:])) for s in rows}
 for n in sys.argv[1:] or data:verify(n,data[n])
