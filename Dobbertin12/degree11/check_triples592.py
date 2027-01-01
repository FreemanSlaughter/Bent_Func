"""Three independent triples at 592. Supply the phase generator executable."""
import sys,subprocess
import numpy as np
from itertools import combinations,product
from collections import Counter
import check_nine576j as sj
import check_nine576i as bi
x=np.arange(2048)
T=sum(((x&m)==m).astype(int)for m in [7,56,448])%2
assert T.sum()==592
IX,JX=np.tril_indices(9,-1)
def word(k,g,v):
 Q=T.copy()
 for p,(i,j) in enumerate(zip(IX,JX)):
  if g>>p&1:Q^=x>>i&x>>j&1
 if k:Q^=x>>9&x>>10&1
 for h,w in enumerate(v):Q^=np.bitwise_count(x&w).astype(int)&(x>>(9+h))&1
 return Q
def setup():
 U=[];Z=[];inc=np.zeros(2048,int)
 for n in product(range(1,8),repeat=3):
  u=[];z=[]
  for j,b in zip([0,3,6],n):
   u+=[i<<j for i in range(1,8)if (i&b).bit_count()%2==0][:2]
   z+=[(b&-b)<<j]
  u+=[512,1024]
  yt=sj.span(u);w=sj.span(z);o=511^w[-1]
  assert not any(T[np.array(yt)^o])
  inc[np.array(yt)^o]+=1
  U.append(u);Z.append([h^o for h in w])
 assert max(inc)==64
 U=np.array(U);D=np.array(Z)
 bi.Z0=D[:,:,None]
 bi.Z1=U[:,None,:]^bi.Z0
 bi.Z2=(U[:,None,bi.I]^U[:,None,bi.J])^bi.Z0
def rows(exe):
 g=[(i<<k,j<<k)for i,j,k in product([1,2,4],[1,2,4],[0,3,6])if i!=j]
 src='9 3 7 56 448 '+str(len(g))+' '+' '.join(str(h)for t in g for h in t)+' 0\n'
 for line in subprocess.run([exe],input=src,text=True,stdout=subprocess.PIPE,check=True).stdout.splitlines():
  a,b,_=line.split(':')
  k,g,*v=map(int,a.split())
  f=tuple(tuple(map(int,t.split('.')))for t in b.split())
  yield f,k,g,tuple(v),line
C=bi.C[16:]
assert C[0]==80
def budget(f):
 d=np.arange(260,1000,2)
 S=np.cumsum([16*y for y,n in f for _ in range(n)]+[0]*2048)
 et=S[1023+d//2]//32-4*(32+d)
 assert et[-1]<0 and et[0]<C[-1]*3 and np.all(et[1:]<=et[:-1])
 return ((260+2*(np.searchsorted(-et,-3*C,side='right')-1)-260)*4)//3
def cut(k,g,v):
 p=bi.pols(word(k,g,v))
 h=np.sum(9**sj.ranks(p),axis=1)
 return p,np.maximum(bi.bfloor(h),(bi.bs(h)+63)//64)[16:]
def verified(p,m):
 G=list(map(sj.div,map(int,p)))
 if len(set(G))<8:return False
 if m<112:return True
 X=np.array([[sj.rk(a^b)>4 for b in G]for a in G])
 if 112+8*X.sum(1).min()<=m:return False
 if m<128:return True
 r=(191-m)//8+1
 B=[(i,j)for i,j in combinations(range(8),2)if sj.rk(G[i]^G[j],2)>12 or not sj.simple(G[i]^G[j])]
 return all(any(i in w and j in w for i,j in B)for w in combinations(range(8),r))

def run(exe):
 setup();ct=Counter();peak=0
 for f,k,g,v,_ in rows(exe):
  ct[0]+=1
  b=budget(f)
  if b[0]<0:continue
  ct[1]+=1
  p,m=cut(k,g,v)
  if (b<m).all():continue
  ct[2]+=1
  mx=int(C[b>=m].max())
  peak=max(peak,mx)
  assert any(verified(p[j],mx)for j in np.argsort(-sj.ranks(p).sum(1),kind="stable"))
 assert (ct[0],ct[1],ct[2],peak)==(2697,2618,173,162)
 print('phase, defect, incidence, peak c',ct[0],ct[1],ct[2],peak)
if __name__=='__main__':run(sys.argv[1])
