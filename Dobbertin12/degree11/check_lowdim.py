"""Profile generation and coupling tests for the low-dimensional cubics.
Run python3 check_lowdim.py path/to/compiled/check_lowdim.
"""
from pathlib import Path
import sys, subprocess, io
from contextlib import redirect_stdout
from collections import defaultdict, Counter
from functools import reduce
from itertools import combinations, combinations_with_replacement, product
from operator import xor

def xsum(xs):
    return reduce(xor,xs,0)

def eliminate(columns):
    pivots={}
    for i,x in enumerate(columns):
        v=1<<i
        while x:
            j=x.bit_length()-1
            if j not in pivots:
                pivots[j]=x,v
                break
            y,z=pivots[j]
            x^=y
            v^=z
        if not x:
            yield v

def free_columns(columns,n):
    seen=set()
    pivots={}
    for x in columns:
        while x:
            j=x.bit_length()-1
            if j not in pivots:
                pivots[j]=x
                break
            x^=pivots[j]
    return [i for i in range(n) if i not in pivots]

units=[1<<i for i in range(9)]
pairs=[p for p in range(512) if p.bit_count()==2]
triples=[p for p in range(512) if p.bit_count()==3]
def contractions(A):
    return [sum(1<<pairs.index(t^v) for t in A if t&v) for v in units]

def matrices(A,D):
    # One fixed syndrome followed by the contributions of all 36 quadratic terms.
    fixed=xsum(1<<(511^(a|b)) for a,b in combinations(A,2)
               if (a|b).bit_count()>=5)
    syn=[fixed]+[xsum(1<<(511^p^t) for t in A if not p&t) for p in pairs]
    C=[sum(1<<i for i in range(9) if (p|(1<<i)) in D) for p in pairs]
    K=list(eliminate(C))
    def project(z):
        H=[sum(((z>>(p|q))&1)<<i for i,q in enumerate(pairs)) for p in pairs]
        for u in K:
            g=xsum(h for i,h in enumerate(H) if (u>>i)&1)
            yield sum(((g&v).bit_count()&1)<<j for j,v in enumerate(K))
    def linear(z):
        for b in [0]+units:
            v=sum(((z>>(b|q))&1)<<i for i,q in enumerate(triples))
            yield v%(1<<64)
            yield v>>64
    return len(K),[list(project(z)) for z in syn],[t for z in syn for t in linear(z)]


use=(9,11,12,47)
def read_forms(use):
    As={}
    for i,row in enumerate(l for l in Path(__file__).with_name("orbits.txt").read_text().splitlines() if l.startswith("9 ")):
        if i in use:
            ts=list(map(int,row.split()[2:]))
            basis=[t for t in units if any(v&t for v in ts)]
            As[i]=[sum(1<<j for j,t in enumerate(basis) if v&t) for v in ts]
    assert set(As)==set(use)
    return As

def span(B):
 t=[0]
 for v in B:t+=[v^x for x in t]
 return t
def subspaces(d,r):
 if r==0:
  yield []
 else:
  for b in subspaces(d,r-1):
   m=span(b);lo=(1<<b[-1].bit_length()) if b else 1
   for x in range(lo,1<<d):
    if all(x^u>=x for u in m):yield b+[x]
def forms(i,A):
 d=max(A).bit_length()
 D=set()
 for a,b in combinations(A,2):
  if not a&b:D^={511^a^b}
 n,g,extra=matrices(A,D)
 print(i,d,n,len(A),*A,*extra,*(y for x in g for y in x))
 count=0
 base=contractions(A)
 for gamma in range((9-d)//2+1):
  U=xsum(1<<pairs.index(3<<(7-2*j)) for j in range(gamma))
  for r in range(min(d,9-d-2*gamma)+1):
   for W in subspaces(d,r):
    cols=base[:];q=U
    for i,w in enumerate(W):
     q^=sum(1<<pairs.index(t|(1<<(d+i)))for t in units if t&w)
     for z in [1<<k for k in range(d)]:
      cols.append(sum(1<<pairs.index(t|z)for t in units if t&w and t!=z))
    C=free_columns(cols,d*(d-1)//2)
    print(gamma,r,*W,q,len(C),*C)
    count+=1<<len(C)
 print(-1,count)
def profiles(use,As,executable):
    data=io.StringIO()
    with redirect_stdout(data):
        for i in use:
            forms(i,As[i])
            for r in range(min(max(As[i]).bit_length(),9-max(As[i]).bit_length())+1):
                d=max(As[i]).bit_length()
                total=1
                for j in range(r):total=total*((1<<(d-j))-1)//((1<<(j+1))-1)
                assert len(list(subspaces(d,r)))==total
    child=subprocess.run([executable], input=data.getvalue(), text=True,
                         check=True,capture_output=True)
    D=defaultdict(lambda:defaultdict(list))
    for l in child.stdout.splitlines():
     i,g,r,key,q,w,p,e,s=map(int,l.split())
     D[i][g,r].append((w,p,e,s,key,q))

    return D

def check(i):
 U=D[i]
 ws={k:min(x[0] for x in s) for k,s in U.items()}
 Es={k:min(x[2] for x in s) for k,s in U.items()}
 good=[]
 def pp(C,x,y):
  a,b=C[x],C[y]
  if a[0]==b[0]==0:return abs(a[1]-b[1]),a[1]+b[1]
  return 0,99
 def ok(A,B):
  for f in [1,2,3]:
   pairs=[pp(C,j,j^f)for C in (A,B)for j in [0,1 if f!=1 else 2]]
   if max(x for x,y in pairs)>min(y for x,y in pairs):return False
  return True
 for J in combinations_with_replacement(U,4):
  ws0=sum(ws[j]for j in J)
  if ws0>784 or [x[0]for x in J].count(0)==3:continue
  for F in product(U,repeat=4):
   s=max(ws0,512)+ws[F[0]]
   ex=106240-112*s-sum(Es[f]for f in F[1:])
   if ex<0 or not ok(J,F):continue
   if [x[0]for x in F].count(0)==3:continue
   if any(x[0] for x in F) and not all(x[0]for x in F) and not any(x[0] for x in J):continue
   if any(x[0] for x in J) and not all(x[0]for x in J) and not any(x[0] for x in F):continue
   good.append((ex,J,F))
 return good
def string(K):return ''.join(str(r+4*g)for g,r in K)

def proj(d,H,key):
 B={}
 cols=contractions(H)
 while key:
  w=key&255;key>>=8
  for z in [1<<k for k in range(d)]:cols.append(sum(1<<pairs.index(t|z)for t in units if t&w and t!=z))
 for y in cols:
  for x in B.values():y=min(y,y^x)
  if y:B[y.bit_length()-1]=y
 def reduce(x):
  for v in B.values():x=min(x,x^v)
  return x
 return reduce
def qcases(i):
 A=As[i];d=max(A).bit_length();mask=(1<<(d*(d-1)//2))-1
 a=D[i];Z={q:w for w,p,e,s,key,q in a[0,0]}
 lm=min(Z.values());km=sorted(Z,key=Z.get)
 for g,r in a:
  if g:continue
  X=a[g,r]
  allowance=(106240-3*min(x[2]for x in X))//112-4*lm-min(x[0]for x in X)
  if allowance<0:continue
  jsets=[];Z1=[q for q in km if Z[q]<=lm+allowance]
  for j in Z1:
   for k in Z1:
    if Z[k]+Z[j]>2*lm+allowance:break
    if j>k:continue
    for l in Z1:
     if Z[j]+Z[k]+Z[l]>3*lm+allowance:break
     m=j^k^l
     if k>l or l>m:continue
     w=sum(Z[q]for q in [j,k,l,m])
     if w<=4*lm+allowance:jsets.append((w,j^k,j^l,j^m))
  print("Class",i,"cross rank",r,"J excess allowance",allowance,"J quadruples",len(jsets))
  s=defaultdict(dict)
  for w,p,e,L,key,q in X:s[key][q&mask]=w,p,e,L
  hits=[]
  for key,f in s.items():
   x=proj(d,A,key)
   assert all(x(t)==t for t in f)
   b0=min(t[2]for t in f.values())
   for w,j,k,l in jsets:
    left=106240-112*w-3*b0
    if left<112*min(t[0]for t in f.values()):continue
    b,c,d1=x(j),x(k),x(l)
    for t,row in f.items():
     if 112*row[0]>left:continue
     ex=106240-(w+row[0])*112-sum(f[t^r][2]for r in (b,c,d1))
     if ex>=0:hits.append((ex,key,t,w,b,c,d1,(row,*(f[t^r]for r in (b,c,d1)))))
  assert not hits
if __name__=="__main__":
    As=read_forms(use)
    D=profiles(use,As,sys.argv[1])
    expected={9:[1],11:[2],12:[0,1],47:[0]}
    for i in use:
        print("Class",i,"profiles",sum(len(a) for a in D[i].values()))
        for k,a in sorted(D[i].items()):
            print("  type",k,"weight",min(x[0] for x in a),"energy",min(x[2] for x in a))
        assert sorted((J,F) for ex,J,F in check(i))==[
            (((0,0),)*4,((0,r),)*4) for r in expected[i]]
        qcases(i)
    print("Low-dimensional comparison complete. Classes 9, 11, 12, 47 excluded.")
