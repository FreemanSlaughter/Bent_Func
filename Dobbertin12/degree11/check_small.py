"""Run python3 check_small.py path/to/check_lowdim path/to/check_small."""
from check_lowdim import (xsum, pairs, units, eliminate, contractions, span, proj,
                          subspaces, profiles, read_forms)
from collections import Counter, defaultdict
from itertools import product, combinations, combinations_with_replacement as cw
from functools import lru_cache
import io
import subprocess
import sys
import numpy as np
from contextlib import redirect_stdout

use=(3,4,5)
As=read_forms(use)
D=profiles(use,As,sys.argv[1])

def minimum_rows(i,weight):
    A=As[i]
    d=max(A).bit_length()
    u=np.arange(1<<d)
    L=np.array([[(int(x)&int(y)).bit_count()%2 for x in u] for y in u])
    for w,p,e,s,key,q in D[i][0,0]:
        if w!=weight:continue
        terms=A+[z for j,z in enumerate(pairs) if q>>j&1]
        signs=L^np.bitwise_xor.reduce([u&t==t for t in terms])
        vals=signs.sum(axis=1)
        target=weight*len(u)//512
        for j in np.where(np.minimum(vals,len(u)-vals)==target)[0]:
            yield q,signs[j]^(vals[j]>len(u)//2)

def flat_group(f,h):
    d=len(f).bit_length()-1
    U=np.arange(len(f))
    groups=[]
    cover=Counter()
    dot=np.array([[(int(x)&int(y)).bit_count()%2 for x in U] for y in U])
    for a,b in subspaces(d,2):
        ind=dot[a]+2*dot[b]
        for x,n in enumerate(np.bincount(ind[f!=0],minlength=4)):
            if n:continue
            L=U[ind==0]
            K=[L[1<<i] for i in range(d-2)]+[1<<i for i in range(d,9)]
            T=[(ind==j).argmax() for j in range(4)]
            groups.append(K+T)
            cover.update(U[ind==x])
    assert max(cover.values())<=h
    return groups

raw={}
@lru_cache(None)
def states(i):
    A=As[i]
    m=112 if i==4 else 128
    rows=list(minimum_rows(i,m))
    assert len(rows)=={3:7,4:1,5:1}[i]
    more=list(minimum_rows(i,144)) if i!=3 else []
    assert len(more)=={3:0,4:49,5:8}[i]
    # In class 4 the 49 rank-one cross terms are equivalent by GL(3) x GL(3).
    if i==4:more=more[:1]
    groups=[flat_group(f,{3:9,4:16,5:7}[i])for _,f in rows]
    groups+=[flat_group(f,{4:7,5:4}[i])for _,f in more]
    print('Class',i,'flat counts',*[len(g)for g in groups],flush=True)
    records=[(g,r,key,q,w,p,e)for (g,r),v in D[i].items()for w,p,e,s,key,q in v]
    f=io.StringIO()
    with redirect_stdout(f):
        print(len(A),*A)
        codes=set(span(contractions(A)))
        print(len(codes),*codes)
        print(len(groups))
        for group in groups:
            print(len(group))
            for line in group:print(*line)
        for rec in records:print(rec[3])
    child=subprocess.run([sys.argv[2]],input=f.getvalue(),text=True,
                         capture_output=True,check=True)
    out=child.stdout.splitlines()
    assert len(out)==len(records)
    K=defaultdict(set)
    raw[i]={}
    for (g,r,key,q,w,p,e),line in zip(records,out):
        z,k,*h=map(int,line.split())
        assert z==q and len(h)==9*len(groups) and p%2==0 and p<=64
        hist=[tuple(h[j:j+9])for j in range(0,len(h),9)]
        for group,a in zip(groups,hist):assert sum(a)==len(group)
        mn=tuple(sorted(set(hist[:len(rows)])))
        mm=tuple(sorted(set(hist[len(rows):])))
        val=w,p,e,mn,mm
        K[g,r,k].add(val)
        assert q not in raw[i]
        raw[i][q]=(g,r,k),key,val
    return K
@lru_cache(None)
def bmin(z,mn,h):
 costs=[]
 for j,m in enumerate(mn):
  if 8*j>z and m:
   v=max(8,((j*8-z)*32+127-z//2)//(128-z//2))
   costs+=[v]*m
 if not costs:return 0
 return max(max(costs),(sum(costs)+h-1)//h)
@lru_cache(None)
def one_boundary(i,v):
 return boundaries(i,None,[v])

def boundaries(i,k,vals):
 c0={3:9,4:16,5:7}[i];c1={3:4,4:7,5:4}[i]
 edges=set()
 for w,p,e,mn,mm in vals:
  for z in range(p,66,2):
   if i==3 and (0<z<16 or 16<z<24 or 24<z<28):continue
   n=max(e+192*(z-p),224*z,6144 if i==3 else 0)
   x=min(bmin(z,t,c0)for t in mn);y=min((bmin(z,t,c1)for t in mm),default=0)
   if i==3:y=0
   xcap={3:999,4:168,5:112}[i]
   ycap={3:0,4:56,5:999}[i]
   edges.add((n,min(3*x,xcap),min(3*y,ycap)))
   if x==y==0:break
 return sorted(edges)
def eff(i,j):
 V=states(i)
 W={k:min(x[0] for x in v)for k,v in V.items()}
 ER={k:boundaries(i,k,v)for k,v in V.items()}
 m={3:128,4:112,5:128}[i];m1={3:160,4:144,5:144}[i]
 ex=106240;res=[]
 @lru_cache(None)
 def delta(a,c):
  l,r=(abs(a[1]-c[1]),a[1]+c[1]) if a[0]==c[0]==0 else (0,99)
  return (l,r,abs(a[2]-c[2]),a[2]+c[2])
 @lru_cache(None)
 def check(C):
  if sum(t[0]==0 for t in C)==3:return None
  L=[]
  for k in range(1,4):
   j=2 if k==1 else 1
   a,c=delta(C[0],C[k]),delta(C[j],C[j^k])
   u,v=max(a[0],c[0]),min(a[1],c[1])
   x,y=max(a[2],c[2]),min(a[3],c[3])
   if u>v or x>y:return None
   L.append((u,v,x,y))
  return L
 @lru_cache(None)
 def best(j0,j1):
  return {k:min(e+64*(j0*x+j1*y)//3 for e,x,y in v)for k,v in ER.items()}
 for J in cw(V,4):
  H=check(J)
  if H is None:continue
  c=112*sum(W[z]for z in J)
  j0=sum(W[z]==m for z in J);j1=sum(W[z]==m1 for z in J)
  if i==3:
   if j>j0:continue
   c+=(j0-j)*112*32
   j0=j
  if i==5:
   if j>j1:continue
   c+=(j1-j)*112*16
   j1=j
  if i==4 and j0==4:
   c=112*544;j0=3
  E=best(j0,j1);e0=min(E.values())
  if c+3*e0+112*m>ex:continue
  for f0 in V:
   if c+112*W[f0]+3*e0>ex:continue
   L=[[v for v in V if E[v]+c+112*W[f0]+2*e0<=ex and
       all(max(x,y)<=min(u,v1)for x,u,y,v1 in zip(h[::2],h[1::2],delta(f0,v)[::2],delta(f0,v)[1::2]))]for h in H]
   for act in product(*L):
    sl=ex-c-112*W[f0]-sum(E[z]for z in act)
    if sl<0:continue
    F=(f0,)+act
    p=check(F)
    if p is None:continue
    if not all(max(x,y)<=min(u,v1)for h1,h2 in zip(H,p)for x,u,y,v1 in zip(h1[::2],h1[1::2],h2[::2],h2[1::2])):continue
    if any(v[0]for v in F) and min(z[0]for z in F)==0 and max(v[0]for v in J)==0:continue
    if any(v[0]for v in J) and min(z[0]for z in J)==0 and max(v[0]for v in F)==0:continue
    res.append((sl,J,F))
 return sorted(res,reverse=True)
def weight_gaps(i):
    # The u-independent minimum rows have no other weight below the indicated
    # threshold except the minimum itself. Nontrivial affine u parts give 256.
    m={3:128,4:112,5:128}[i]
    specs={3:[(128,160)],4:[(112,208),(144,176)],5:[(128,192),(144,160)]}
    for w,nextw in specs[i]:
        for q,f in minimum_rows(i,w):
            v=np.arange(len(f))
            for mask in v:
                z=f^np.array([(int(mask)&int(x)).bit_count()%2 for x in v])
                r=z.sum()*512//len(f)
                assert min(r,512-r)==w or min(r,512-r)>=nextw
    for k,rows in states(i).items():
        if i==3 and k[:2]==(0,0):
            assert all(v[0]==128 or v[0]>=160 for v in rows)
        if i==5 and k==(0,0,1):
            assert all(v[0]==144 or v[0]>=160 for v in rows)
        if i in (3,5) and k[:2]==(0,1):
            assert all(v[0]==160 or v[0]>=176 for v in rows)
    if i!=3:
        assert all(v[0]>=m for _,_,v in raw[i].values())
    if i==5:
        assert all(k==(0,0,0)for k,key,v in raw[i].values()if v[0]==128)
        assert all(k==(0,0,1)for k,key,v in raw[i].values()if v[0]==144)
    if i==4:
        assert all(k==(0,0,0)for k,key,v in raw[i].values()if v[0]==112)
        assert all(k==(0,0,1)for k,key,v in raw[i].values()if v[0]==144)
    if i==3:
        assert all(k[:2]==(0,0)for k,key,v in raw[i].values()if v[0]==128)

def rank(vectors):
    piv={}
    for z in vectors:
        while z:
            j=z.bit_length()-1
            if j not in piv:
                piv[j]=z
                break
            z^=piv[j]
    return len(piv)

def top(terms):
    return xsum(1<<(a|b)for a,b in combinations(terms,2)if (a|b).bit_count()>=4)

def odd_quartic():
    # Solve R=0 off the support for the unique minimum class-5 representative.
    q,f=next(minimum_rows(5,128))
    assert q==0
    U=range(512)
    zero=sum(1<<j for j in U if f[j%len(f)]==0)
    truth=[int(f[j%len(f)]) for j in U]
    for b in units:
        for j in U:
            if j&b:truth[j]^=truth[j^b]
    terms=[j for j in U if truth[j]]
    assert [j for j in terms if j.bit_count()>=2]==As[5]
    M=[j for j in U if j.bit_count()<=4]
    W=[sum(1<<i for i in U if j&i==j)&zero for j in U]
    h=top(terms)
    K=list(eliminate([W[j] for j in M]+[xsum(W[z] for z in U if h>>z&1)]))
    assert K[-1]>>len(M)
    C=[sum(1<<v for i,v in enumerate(M) if v.bit_count()==4 and (z>>i)&1)for z in K]
    H=[xsum(1<<(a|b) for a in As[5] if not a&b)for b in units]
    assert rank(C[:-1]+H+[C[-1]^(1<<51)])==rank(H)==9

def fixed_bound(q):
    U=range(512)
    M=[i for i in U if i.bit_count()<=2]
    T=[i for i in U if i.bit_count()<=3]
    A=As[5]
    P=top(A+[v for k,v in enumerate(pairs)if q>>k&1]) ^ (1<<51)
    def vec(t):
        m=[(t>>(511^v))&1 for v in U]
        for u in units:
            for v in U:
                if v&u:m[v]^=m[v^u]
        return [sum(m[j|k]<<c for c,k in enumerate(T)) for j in M]
    B=vec(P)
    L=[vec(top(A+[u])^top(A))for u in units]
    X=sum(1<<j for j,t in enumerate(T)if t.bit_count()<=2)
    r=rank([x&X for x in B])
    for t in U:
        if t:B=[x^y for x,y in zip(B,L[(t&-t).bit_length()-1])]
        assert 2*rank(B)-r>=64

def ranks(C):return ''.join(str(z[1])for z in C)
def typ(J,F):
    assert all(z[0]==0 for z in J+F)
    return ranks(J), ranks(F[:1])+''.join(sorted(ranks(F[1:])))

def verify3():
    V=states(3)
    W={k:min(x[0] for x in v)for k,v in V.items()}
    Z={q:val for q,(k,key,val)in raw[3].items()if k[:2]==(0,0)}
    codes=[q for q,v in Z.items()if v[0]==128]
    assert len(codes)==7 and all(a^b^c^d for a,b,c,d in combinations(codes,4))
    bent=[q for q,v in Z.items()if min(e for e,x,y in boundaries(3,None,[v]))<15360]
    assert bent==[16598] and Z[bent[0]][:3]==(224,0,4096)
    assert all(v[2]>=6144 or q==16598 for q,(_,_,v)in raw[3].items())
    for j in range(5):
        R=eff(3,j)
        print('Class 3, number of cells of weight 128:',j,'rank patterns',len(R))
        for ex,J,F in R:
            assert ex<=4608
            assert all(t==(0,0,2)for t in F[1:] if t[1]==0)
            a,b=typ(J,F)
            assert (a,b) in [('0000','0000'),('1111','0000'),
                              ('0000','1111'),('0000','2222'),
                              ('1111','0222'),('0011','0011'),('1111','0022')]
            if b=='0000':
                assert W[F[0]]<=160 and ex<112*(224-W[F[0]])
                continue
            if a=='0000':
                assert j==4
                continue
            if b=='0222':continue
            assert ex<=1152 and W[F[0]]==128
            assert all(W[k]==160 for k in J if k[1])
    # A non-bent rank-zero active cell costs at least 15360, whereas
    # the bent profile costs at most 9984 after adding the flat charges.
    for j in range(5):
        assert min(e+64*j*x//3 for e,x,y in boundaries(3,None,[Z[16598]]))<=9984
    # Two equal J corrections among four minima give an active copy of F0.
    for k,v in V.items():
        if k[0] or k[1] not in (1,2):continue
        other=min(e+256*x//3 for t,L in V.items() if t[:2]==k[:2]
                  for e,x,y in boundaries(3,t,L))
        for z in v:
            same=min(e+256*x//3 for e,x,y in boundaries(3,k,[z]))
            assert 112*(512+z[0])+same+2*other>106240
    # Equal rank-one mixed matrices. Test the difference in the projected quotient.
    S=defaultdict(list)
    for q,(k,key,v) in raw[3].items():
        if k[:2]==(0,1) and v[0]==160:S[key].append(q&32767)
    for key,Q in S.items():
        red=proj(6,As[3],key)
        assert all(x^y!=red(q^16598)for x,y,q in product(Q,Q,codes))

def verify4():
    V=states(4)
    R=eff(4,0)
    print('Class 4 rank patterns',len(R))
    for ex,J,F in R:
        a,b=typ(J,F)
        assert a=='1111' and b in ('1333','1223','1233','0222')
        assert all(t==(0,1,1) for t in J)
        assert F[0][2]==1 and all(t[2]==3 for t in F[1:])
        assert max(ranks(F))=='3' or b=='0222'

def verify5():
    V=states(5)
    S={key for _,(k,key,z)in raw[5].items() if k[:2]==(0,1)and z[0]==160}
    assert S=={1,64}
    for j in range(5):
        R=eff(5,j)
        print('Class 5, number of cells of weight 144:',j,'rank patterns',len(R))
        for ex,J,F in R:
            a,b=typ(J,F)
            if all(t==(0,0,0)for t in J):continue
            if a in ('0111','1111'):
                assert ex<=1024 and F[0][2]==1 and all(t[2]==3 for t in F[1:])
                assert all(t==(0,1,1) for t in J if t[1])
                continue
            assert j==4 and a=='0000' and all(t==(0,0,1)for t in J)
            assert min(t[2]for t in F[1:])>F[0][2] and max(t[2]for t in F[1:])>=F[0][2]+2
    codes=[q for q,f in minimum_rows(5,144)]
    assert len(codes)==8
    for a,b,c,d in combinations(codes,4):
        if a^b^c^d==0:assert all(raw[5][a^x][0][2]<=1 for x in (b,c,d))
    keep=[]
    for q,(k,key,v)in raw[5].items():
        if min(112*(512+v[0])+3*e+256*x for e,x,y in one_boundary(5,v))<=106240:
            keep.append(q)
            assert k==(0,2,3)and v[:3]==(224,28,6656)
            assert v[3]==((0,0,0,1,12,0,0,0,0),)
    assert len(keep)==6
    print('Class 5 fixed quartic comparisons',len(keep))
    odd_quartic()
    for q in keep:fixed_bound(q)

for i in use:weight_gaps(i)
verify3()
verify4()
verify5()
print('All small-support checks passed.')
