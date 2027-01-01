"""Weight gap and the seven cuts of T at weight 544.
Pass the path to nine544bounds.so as the argument and the output of
check_nine544.cpp on standard input. See nine544.md.
"""
import sys,ctypes as C
from functools import cache
from collections import Counter
from itertools import combinations
import numpy as np
from check_planes448 import Avals, table, bits
from check_r10pairs import sq,rank
lib=C.CDLL(sys.argv[1])

def gap():
 for w in range(520,585,8):
  # variance comparison times N squared
  N=2048
  a=(N-2*w)**2
  assert (a-256*N)*(512*N-a)+N*(N-256)*(N-512)>(2*w-1024)**2*(N*N-a)
  if w!=576:assert (w%32 or w==544)
 rows=set()
 for i in range(1,5):
  m=256-(256>>i)
  for j in range(i,5):
   for h in range(i,5):
    if not abs(h-j)<=i<=h+j: continue
    for a in (-1,0,1):
     for b in (-1,0,1):
      g=256+a*(256>>j);d=256+b*(256>>h)
      if g<=d and 512<m+g+d<=584: rows.add((m,g,d))
 assert rows=={(128,192,224),(128,128,320),(128,192,256),(128,224,224),(192,192,192)}
 print("Weights through 584",sorted(set(map(sum,rows))))


def data():
 for line in sys.stdin:
  a,b,c=line.split(':')
  k,g,*v=map(int,a.split())
  f=tuple(tuple(map(int,word.split('.')))for word in b.split())
  t=tuple(tuple(map(int,l))for l in c.split())
  yield f,t,k,g,tuple(v)
@cache
def bd(f):
 hs=np.cumsum([16*x for x,n in f for i in range(n)]+[0]*2048)
 d=np.arange(240,650,2)
 v=hs[1023+d//2]*4//128-128-4*d
 assert np.all(np.diff(v)<=0) and v[-1]<0 and v[0]<1000
 t=np.arange(190)[:,None]*6+np.arange(81)*4
 return (4*(240+2*(np.searchsorted(-v,-t,side='right')-1)-239))//3
@cache
def filt(f,t):
 L=[table(tuple(sorted(i)))for i in t]
 a=np.maximum(np.maximum.reduce(L),(sum(L)+3)//4)
 x,z=np.where((bd(f)>=a)&(np.arange(190)[:,None]>=24))
 return x*2,z,a[x,z],bd(f)[x,z]
def key(t):
 return tuple(sorted(tuple(sorted(g))for g in t))
def form(g,k,v):
 F={};q=set()
 for i in range(8):
  for j in range(i):
   if g&1:q.add(1<<i|1<<j)
   g>>=1
 if k:q.add(3<<8)
 for a,m in enumerate(v):
  for j in bits(m):q.add(j|(1<<(8+2*k+a)))
 return q
def pols(q,n):
 # x,u fixed coordinates
 m=n&-n
 h=set()
 for e in q:
  if e&8:continue
  if e&m:
   for b in bits(m^n):h^={b|(e^m)}
  else:h^={e}
 # x1x2x3 polar cut δ(x) contributes plane at 0.
 return m,[h^{7^m},h,h^{7^m,48,192},h^{48,192}]
def rk(h,d):
 return [rank([sum(1<<(x|y) for x in h if not x&y)for y in y0])for y0 in (bits(d),[a|b for a,b in combinations(bits(d),2)])]
def need(h,d):
 if not h:return 0
 a,b=rk(h,d)
 # if h decomposable ... (9-4=5, 10)
 return 2*(1+a+b)
def rec(f,t,k,g,v):
 for n in range(1,8):
  m,pp=pols(form(g,k,v),n);G=[sq(p)for p in pp];d=2047^(8|m)
  assert tuple(rank([sum(e^i for e in p if e&i)for i in bits(d)])//2 for p in pp)==t[n-1]
  yield [need(G[i]^G[j],d)for j in range(4)for i in range(j)]
def minc(t,r,m):
 return lib.total((C.c_int*4)(*t),(C.c_int*6)(*r),m)
@cache
def lower(t,r):
 cs=np.array([minc(t,r,a)for a in Avals() if a<=124])
 a0=[a for a in Avals() if a<=124]+[999]
 return np.array([next(a for a,m in zip(a0,list(cs)+[0])if m<=c)for c in range(379)])
def curve(args):
 f,t,k,g,v=args
 c,z,a,b=filt(f,key(t))
 r=list(rec(*args))
 ll=np.array([lower(t[i],tuple(row))[c] for i,row in enumerate(r)])
 ay=np.maximum.reduce([a,ll.max(axis=0),(ll.sum(axis=0)+3)//4])
 if k*2+len(v)<3 and f==((4,1024),):
  b=np.minimum(b,(8408-560-27*c-36*z)//30)
 ok=ay<=b
 return c[ok],z[ok],ay[ok],b[ok],ll[:,ok]

def zero_bound(args,n):
 f,t,k,g,v=args
 m,p=pols(form(g,k,v),n);d=2047^8^m
 def pack(m):return sum(1<<i for i,r in enumerate(bits(d))if m&r)
 buf=[]
 for h in p:
  q=sq(h);buf.extend([len(q),*[pack(i) for i in sorted(q)]])
 return lib.minzero((C.c_int*len(buf))(*buf))

def main():
 gap()
 rows=list(data());assert len(rows)==713
 print("899 records, 713 after initial spectral comparison")
 records=[]
 first=0
 for args in rows:
  f,t,k,g,v=args
  if not len(filt(f,key(t))[0]):continue
  first+=1
  c,z,a,b,ll=curve(args)
  if len(c):records.append((args,c,z,a,b,ll))
 print("Basic comparison",first,"joint comparison",len(records))
 assert first==183 and len(records)==28
 cases=Counter();final=[]
 for args,c,z,a,b,ll in records:
  f,t,k,g,v=args
  cap=max(c[b>=56],default=-1)
  seq=sorted(range(1,8),key=lambda n:sum(t[n-1]),reverse=True)
  assert any(zero_bound(args,n)>cap for n in seq)
  ok=b>=a+8
  if not ok.any():cases["Small allowance"]+=1;continue
  # Narrow cases with b0 at most 57 use the two exact arguments in the note.
  if np.all((c[ok]==256)&(b[ok]<=65)) and np.all(ll[:,ok].sum(axis=0)==224):
   for x in ll[:,ok].T:
    assert sorted(x)==[0]*3+[56]*4
    assert any(np.array_equal(x,[56*((j&n).bit_count()%2) for n in range(1,8)])for j in range(1,8))
   cases["Four masks"]+=1;continue
  if np.all((c[ok]==176)&(b[ok]<=65)) and (ll[:,ok]==32).all():
   assert (k,g,v)==(0,0,(8,16,32)) and t[0]==(3,2,4,3)
   cases["Seven masks"]+=1;continue
  final.append((k,g,v))
  print("Phase",k,g,v,"active c interval",min(c[ok]),max(c[ok]))
 assert cases=={"Small allowance":9,"Four masks":12,"Seven masks":1}
 print("All zero-beta cases excluded.",dict(cases), "Remaining",len(final))
 assert len(final)==6

if __name__=="__main__":
 main()
