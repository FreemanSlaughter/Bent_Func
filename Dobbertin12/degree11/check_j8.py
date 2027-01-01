"""Check the seven-flat enumeration and integer certificates of j8balanced.md."""
from j8base import *
from itertools import combinations_with_replacement,permutations
from functools import reduce
import operator
def span(ls):
 u={0}
 for c in ls:u.update([a^c for a in u])
 return u
def enums():
 # y vector span rank 0,1,2; can pick in canonical position with translation.
 for r in range(3):
  yy=[0,1&(2**r-1),2&(2**r-1),3&(2**r-1)]
  perms=[]
  for i,j,k in permutations(range(1,8),3):
   if i^j==k or r>=1 and i>=1<<r or r==2 and j>=4:continue
   for c in set(yy):
    perms.append([c^(i if a&1 else 0)^(j if a&2 else 0)^(k if a&4 else 0) for a in range(8)])
  for xx in combinations_with_replacement(range(8),10):
   if reduce(operator.xor,xx,0):continue
   if len(span([q^xx[0] for q in xx]+yy))<8:continue
   if any(tuple(sorted([p[i] for i in xx]))<xx for p in perms):continue
   z=np.full_like(x,xx[0])
   for j in range(8):z^=(e>>j&1)*(xx[0]^xx[1+j])
   z^=np.array(yy)[y]
   assert (z==0).sum()==128
   yield r,xx,z==0
planes=[m.astype(int)for r,xx,m in enums()]+[0*x]
def cost(m):
 return int(64+sum((1-L[m])*(1-2*B[m]))//2-max(abs(wh(L*(1-2*B)*m)))//2) if m.dtype=='bool' else cost(m!=0)
costs=[cost(m)for m in planes[:-1]]
assert len(costs)==207 and [i for i,w in enumerate(costs) if w<58]==[0,37] and min(costs)==44
def queries():
 for i,m in enumerate(planes):
  cap=304 if i==207 else (272 if costs[i]<58 else 248)
  yield f"{i} {cap} {int(i!=207)} "+''.join(map(str,m^b))+'\n'
def groups(lines):
 result=set(); counts=[0]*3
 pos=0
 for line in lines:
  items=line.split()
  if items[0]=='end':
   assert int(items[1])==pos
   pos+=1
   continue
  idx,wt,bt,j,k,z=map(int,items[:-1])
  assert idx==pos
  r0=planes[idx]
  pl=r0^np.fromiter(map(int,items[-1]),int)[e]^r0[e]
  for i,w0 in enumerate([0,j,k,z]):
   pl^=(y==i)*((np.bitwise_count(x&w0&255).astype(int)+(w0>>8)+((bt&i).bit_count())*L)&1)
  assert pl.sum()==wt and wt%4==0
  if wt==184:continue
  assert wt>=216
  mask=tuple(int(abs(wh((1-2*L)*(i-16*pl))).sum())for i in range(-2,17))
  if idx!=207 and wt==240 and mask[8]==109056:exceptional(pl,r0)
  for case,needed in enumerate([idx==207,not ((j^k^z)&255) and wt<=272,idx!=207 and wt<=244]):
   if needed:
    counts[case]+=1
    result.add((case,wt,mask))
 assert pos==208
 print('P records for V empty, minimum, larger with U minimum',*counts)
 return sorted(result)
def prows(case,wt,mask):
 rr=[(P,wt),(-P,-wt)]
 for i,val in enumerate(mask,-2):
  rr.extend([(j*s*v*(i-16*P),val)for j in [1,-1]])
 return rr+[[(tv,0)],[(-tv,-128),(-t['cost'],-44)],[(-tv,-192),(U,128),(-U,-128)]][case]
def preliminary():
 C=t['cost']
 yield [],tv,250
 yield [(P,184)]+e0,tv,192
 yield [(P,184),(-tv,-128)]+e0,C,44
 yield [(tv,0)],P,306
 yield [(-tv,-128),(-C,-44)],P,272
 yield [(-tv,-128),(-C,-58)],P,248
 yield [(-tv,-192),(-P,-216)],U,192
 yield [(-tv,-192),(U,128),(-U,-128)],P,244
 r=[(-tv,-192),(U,128),(-U,-128),(P,240),(-P,-240)]
 yield r,D,273
 yield r,-D,-252

def exceptional(pl,plane):
 # All eight translates of the plane are possible here.
 done=np.zeros(1024,bool)
 for shift in x:
  if done[shift]:continue
  indices=plane[x^shift]
  done|=plane[x^shift^np.flatnonzero(plane)[0]]!=0
  g=pl^indices
  if not 252<g.sum()<273:continue
  assert g.sum()==268
  assert 1024*int(np.maximum(0,abs(wh((1-2*L)*(1-2*g)))-8).sum())<=12877824

def comparisons(records):
 for r,o,bound in preliminary():
  yield r,o,bound
 for case,wt,mask in records:
  r=prows(case,wt,mask)
  if case==2 and wt==240 and mask[8]==109056:
   r+=[(D,268),(-D,-268),(1024*s*v*(1-2*D)-8*v*v,12877824)]
  yield r,0*P,0

if __name__=='__main__':
 import json,subprocess,sys
 pr=subprocess.run([sys.argv[1]],input=''.join(queries()),capture_output=True,text=True,check=True)
 records=groups(pr.stdout.splitlines())
 certs=json.loads(Path(__file__).with_suffix('.json').read_text())
 for (r,o,bound),(new,c) in zip(comparisons(records),certs,strict=True):
  for ch,m in new:
   assert ch in ('c','l') and len(m)==len(TYPES)+1 and m[-1]>=0 and max(map(abs,m))<=10**7
   r.append(cut(ch,m))
  assert verify((rows+r,o,Z,[1024]*2),c)<bound*c[0]
 print('Verified',len(certs),'integer comparisons on 207 flat types and the empty correction')
