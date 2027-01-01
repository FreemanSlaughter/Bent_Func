import numpy as np
import check_bal10 as earlier
from check_bal10 import wh,verify,decode
import json
from pathlib import Path
from collections import defaultdict

def definitions(model):
 def m(i):
  p=lambda a:(a.bit_count()+1)//2
  if model==1:return p(i&63)-p(i&192)+p(i&768)
  if model==2:return p(i)-1
  return p(i&15)-p(i&48)-p(i&192)+p(i&768)+1
 M=np.array([m(i) for i in range(1024)])
 r=1-2*(M%2)
 B=((M+1)%4<2).astype(int)
 d=2*M-3
 if model==2:
  P=np.array([((i&63).bit_count()&1)&(i>>7)&(1^(i>>6)^(i>>8)) for i in range(1024)])
  B^=P;d-=4*P
 assert np.all((r*(1-4*B)-d)%8==0) and B.sum()==272
 E=((r*(1-4*B)-d)//8)%2
 return B,r,d,E
A=np.arange(1024);P=np.array([((i&63).bit_count()&1)&(i>>7)&(1^(i>>6)^(i>>8)) for i in A])
B,r,d,E=definitions(2);d0=d+4*P
types=defaultdict(list)
for i in A:
 types[(int(B[i]),int(r[i]*d[i]),int(r[i]*d0[i]))].append(i)
def cmp2(rs):
 rows=[];states=[row for row in earlier.even() if row['P']==0]
 for i,(j,R,e) in enumerate(types):states.extend(dict(row,idx=i) for row in earlier.odd(j,R)if row['L']==0)
 y=earlier.arrays(states)
 g=y['Z'];sz=[1024,1024]
 def add(a,b):rows.append((a,int(b)))
 def eq(a,b):add(a,b);add(-a,-b)
 eq(y['es'],1024**2);eq(y['et'],1024**2)
 for s in (-1,1):
   add(s*y['v'],1024)
   add(y['c']+s*y['u'],32768)
   add(s*32*y['u']+y['os'],1024**2)
 add(32*y['c']-y['os'],0)
 for name in ('M','h','H','j'):add(-y[name],-232)
 add(-y['origin'],-1)
 for i,inds in enumerate(types.values()):
  eq(g*(y['idx']==i),len(inds))
 for f in [d,d0]:
  def put(f):
   vals=np.array([f[inds[0]]*r[inds[0]] for inds in types.values()])
   h=wh(f)
   for s in [-1,1]:add(s*y['c']*vals[y['idx']],sum(abs(h)))
  put(f)
 for name,lo,hi in rs:add(y[name],hi);add(-y[name],-lo)
 return rows,y["pi"],g,sz

def models():
 for m in [1,2,3]:
   Bm,rm,dm,Em=definitions(m)
   print("Class",m,"d absolute sum",sum(abs(wh(dm))),"E weight",Em.sum())
   assert sum(abs(wh(dm)))==(8192 if m==2 else 7168)
   for rs in [[("V",0,0)],[("V",96,1024)],[("V",64,64),("off",12,1024)]]:
     if m==2:
       yield cmp2(rs),24
     else:
       yield earlier.comparison(m,rs),30 if len(rs)==1 and rs[0][1]==0 else 12
   candidates={1:[(0,0),(134217728,1216),(134250495,1279),(17592320262144,960)],
               2:[],
               3:[(0,0),(17592320262144,960),(17592186060800,816),(17592186044479,783)]}
   for g,a in candidates[m]:
     D,S=decode(m,g,a)
     print("D candidate",m,g,a,"weight",D.sum(),"pi weight",S.sum())
     yield earlier.comparison(m,[("V",0,0)],D),int(S.sum())
def check():
 old=earlier.definitions
 earlier.definitions=definitions
 try:
   proofs=json.loads(Path(__file__).with_name("fixed544.json").read_text())
   records=list(models())
   assert len(proofs)==len(records)
   for (data,limit),cert in zip(records,proofs):
     u=verify(data,cert)
     print("Upper bound",u//cert[0],"required below",limit)
     assert u<limit*cert[0]
 finally:
   earlier.definitions=old
if __name__=="__main__":
 check()
