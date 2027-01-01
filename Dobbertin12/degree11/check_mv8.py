from functools import lru_cache as cache
"""Rank-eight varying matrix comparison. Units are 1/28 of a cell."""
from itertools import product
def prof(n,d,r):
 # Possible inactive and active weights by the two half-ranks.
 m=256>>d
 z=m-2*n
 s=set()
 for i,j in product(range((8-d)//2+1),repeat=2):
  if i+j<r or i+r<j or j+r<i:continue
  for e,f in product((-1,0,1),repeat=2):
   if i+j==r and e*f and e*f*z<=0:continue
   w=m//2-e*(m//(2<<i))
   a=(w+z//2-f*(m//(2<<j)))//2;b=w-a
   if not (0<=a<=m-n and 0<=b<=n):continue
   s.add((i,j,a,b))
 return s

def ts(d,r,h):
 # Counts on the affine layers of the class map.
 N=256>>d
 vals=[]
 for t in [N/2*(1-2**-r),N/2,N/2*(1+2**-r)]:
    n=N/2**(r+1)
    amount=(2**(2*r-8+2*d))
    if t==N/2:m=2**d-amount
    else:m=(amount+(1-2*h)*(1 if t<N/2 else -1)*8/n)/2
    vals.extend([int(t)]*int(m))
 return vals
@cache(None)
def poss(d,r):
 # Seven scalar labels. Each pair is the half-rank before / after adding T.
 n=(8-d)//2
 pairs=[(i,j) for i in range(n+1) for j in range(n+1) if abs(r-i)<=j<=r+i]
 def ok(a,b,c):
   (i,j),(k,l),(m,n)=a,b,c
   return abs(i-k)<=m<=i+k and abs(j-l)<=m<=j+l and abs(i-l)<=n<=i+l and abs(k-j)<=n<=k+j
 rows=[]
 for u,v,w in product(pairs,repeat=3):
   if v<u and d!=1:continue
   if not ok(u,v,w):continue
   for z in pairs:
    if d==3 and z<u:continue
    for a in pairs:
     if not ok(u,z,a):continue
     for b in pairs:
      if not ok(v,z,b):continue
      if not ok(w,a,b):continue
      for c in pairs:
       if not ok(w,z,c) or not ok(v,a,c) or not ok(u,b,c):continue
       row=((0,r),u,v,w,z,a,b,c)
       if d==3:
        if any(x<u for x in row[2:]):continue
        if any(x<v for x in row[3:]):continue
       if d==2:
        if w<v:continue
        if any(x<z for x in row[5:]):continue
       if d==1 and (w<v or a<z):continue
       rows.append(row)
 return rows
def wi(d,i):return (128>>d)-(128>>(d+i))
def wC(d,r):return (0,0,1,8)[r]*(256>>d>>2*r)
@cache(None)
def zeroJ(d,r,row):
 # Zero J matrix. Count all projections with multiplicity.
 m=256>>d
 vals=[wi(d,i) for i,j in row]
 L=7*sum(vals)//2
 if vals.count(0)==4:
  i=max(i for i,j in row)
  if i==1:
   L=min(14*(m//4)+28*wC(d+1,r-1),14*(m//2))
 return max(L,28*wC(d,r))
@cache(None)
def pset(d,r,n,i,j):
 return [(p,q) for ii,jj,p,q in prof(n,d,r) if (i,j)==(ii,jj)]
@cache(None)
def zeroF(d,r,n,row):
 # Zero F matrix. H is the dimension of polars, u that of label functions.
 M=256>>d
 vals= [(i,j) for i,j in row if i]
 options=[]
 den=8//(len(row)-len(vals))
 H=den.bit_length()-1
 for u in range(H,4):
  A=(1<<u)//den
  Y=sum(wi(d,j)-n for i,j in vals)*A//(8//den)+(A-1)*(wi(d,r)-n)
  X1=14*(n+(2*Y//(1<<u)))
  X2=14*max((min(p for p,q in pset(d,r,n,i,j)) for i,j in set(vals)),default=0)
  X3=14*min(p for p,q in pset(d,r,n,0,r) if p+q) if A>1 else 0
  options.append(max(X1,X2,X3))
 return min(options)
@cache(None)
def cost(d,r,n,i,j,k):
 # Nonzero F. k=0,1 fixed parity target, k=2 affine nonconstant.
 a=pset(d,r,n,i,j)
 if not a:return 9999
 if k==2:
  K=[q for p,q in pset(d,r,n,0,r) if p+q==(128>>d)]
 else:K=[k*n]
 return min(7*p+5*(n-q)+6*abs(q-l) for l in K for p,q in a)
def main(d,r,h,joff,foff):
 rows=poss(d,r)
 t=120+16*h; X=256>>d
 B=(68*t+3840-32)//4
 tslist=ts(d,r,h)
 print('d, r, h, J, F:',d,r,h,joff,foff,'assignments',len(rows),'active',tslist,'limit',B)
 if joff:joff=(1<<d)
 if foff:foff=(1<<d) if foff==1 else (2<<d)
 ajs=[k^joff for k in range(1<<d)]
 afs=[k^foff for k in range(1<<d)]
 values=set()
 costs={}
 for row in rows:
  rr=8//row.count((0,r))
  dim=rr.bit_length()-1
  J0=zeroJ(d,r,tuple(sorted(row))) if joff==0 else 0
  J=7*(256-(X if not joff else 0))+J0
  for a in ajs:
   if a==0:continue
   i,j=row[a]
   J+=7*wi(d,i)
   if i==0 and dim<2:J+=14*wC(d,r)
  if J+7*(256-t-(X if not foff else 0))>B:continue
  for n0 in set(tslist) if not foff else [0]:
   L=tslist.copy()
   if not foff:L.remove(n0)
   f0=zeroF(d,r,n0,tuple(sorted(row))) if not foff else 0
   F=f0+7*(256-t-(X-n0 if not foff else 0))
   if J+F>B:continue
   filt=tuple(sorted(row[a] for a in afs if a))
   key=(n0,filt)
   if key not in costs:
    minc=9999
    def orders(U):
     if not U: yield ();return
     for a in set(U):
      V=U.copy();V.remove(a)
      for t0 in orders(V):yield (a,)+t0
    for pp in orders(L):
     z=sum(min(cost(d,r,n,i,j,k) for k in range(2)) for n,(i,j) in zip(pp,filt))
     varying=sum(cost(d,r,n,i,j,2) for n,(i,j) in zip(pp,filt))
     if not foff:
       varying+=6*min(q for p,q in pset(d,r,n0,0,r) if p+q==X//2)
     z=min(z,varying)
     minc=min(minc,z)
    costs[key]=minc
   E=J+F+costs[key]
   if E<=B:values.add((E,dim,J0,f0,n0,filt,tuple(sorted(row[a] for a in ajs if a)),tuple(sorted(row))))
 print('Remaining counts by polar dimension:',[sum(x[1]==i for x in values) for i in range(4)])
 if h==0:
  for E,u,J0,f0,n,F,J,P in sorted(values):
   Q=lambda S:''.join(str(i)+str(j) for i,j in S)
   print(E,u,J0,f0,n,Q(F),Q(J),Q(P))
 return sorted(values)
if __name__=='__main__':
 for d in (3,2,1):
  for r in (4-d,5-d):
   if 2*r>8-d:continue
   for h in [0,1]:
    for a,b in [(0,0),(1,1),(0,1),(1,0),(1,2)]:
     if (a<<d)>=8 or (b<<d)>=8:continue
     main(d,r,h,a,b)
