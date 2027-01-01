"""Balanced rank six, residual pair 02/02. No floating-point rejection."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import isqrt

def span(basis):
    A=[0]
    for b in basis:
        A += [a^b for a in A]
    return A

# Enumerate all six-bit scalar profiles, fixing T to its balanced rank-four form.
mask=(1<<64)-1
x=[sum(1<<j for j in range(64) if j>>i&1) for i in range(6)]
tp=(x[0]&x[1])^(x[2]&x[3])
T=tp^x[5]
lin=span([mask]+x)
options={k:set() for k in 'ZLMHT'}
minimum={'Z':0,'L':16,'M':24,'H':28,'T':24}
for p in span([a&b for a,b in combinations(x,2)]):
    j=min((p^a).bit_count() for a in lin)
    token='T' if p==tp else {0:'Z',16:'L',24:'M',28:'H'}[j]
    for a in lin:
        y=p^a
        if y:
            options[token].add(((y&~T).bit_count(),(y&T).bit_count()))

# Coarse scalar triples (J minimum, F inactive count, F active count).
zero=[(0,12,20),(0,32,32)]
other=[(16,4,12),(16,8,24),(16,20,28),(24,4,20),(24,12,28),(28,10,26),(28,6,22)]
paired=[(24,0,32)]
for key,values in options.items():
    coarse={'Z':zero,'T':paired}.get(key,other)
    for r,s in values:
        assert any(j<=minimum[key] and b<=r and c>=s for j,b,c in coarse), (key,r,s)
print('Scalar profile counts', {key:len(x) for key,x in options.items()})

@lru_cache(None)
def profiles(l,h,t):
    # Sum over nonzero combinations of independent component functions.
    D={(0,0,0)}
    for types,count in [(paired,t<<(l-h)), (zero,(1<<(l-h))-1),
                        (other,((1<<h)-1-t)<<(l-h))]:
        for _ in range(count):
            keep={}
            for (j,r,s),(u,v,w) in product(D,types):
                key=(j+u,r+v)
                keep[key]=max(keep.get(key,0),s+w)
            D={(j,r,s) for (j,r),s in keep.items()}
    div=1<<max(0,l-1)
    aff=[0,12,20,24,28][l-h]
    return {(Q(j,div),max(Q(aff),Q(r,div)),max(Q(0),32-Q(s,div))) for j,r,s in D}

@lru_cache(None)
def coarse_peak(n,m,nonzero=False):
    # n and m here are lower bounds. Select at least their ceilings.
    n,m= -(-n//1),-(-m//1)
    upper=isqrt((n+m)*10**8)+1
    if nonzero:
        return max(0,Q(180000*n+90000*m-64*upper,560000))
    return max(0,Q(170000*n+80000*m-32*upper,560000),
               Q(80,56) if m==32 else 0)

limit=Q(5232,224)-12
survive=set()
for h in range(5):
 for t in range(min(h,1)+1):
  for e in range(max(0,h-2),min(h,2)+1):
   for y in range(t if h==e else 0,min(t,e)+1):
    for l in range(h,5):
     for j,r,n in profiles(l,h,t):
      j=max(j/4,2)
      if j+r/4>limit:continue
      for g in range(e,3):
       for u,v,m in profiles(g,e,y):
        J=max(j+u/8,5 if h==0 else 4)
        if h==1 and e==0:J=max(j+1,J)
        if h==2 and e==0:J=max(J,7)
        base=J+r/4+v/8
        if base>limit:continue
        cost=coarse_peak(n,m)
        if l==1:
            cost=min(coarse_peak(b,m)+coarse_peak(32-b,0,True)
                     for b in range(-(-n//1),33))
        if base+cost<=limit:survive.add((l,h,e,g))
print('Coarse survivors (l,h,e,g)',sorted(survive))
for l,h,e,g in survive:
    assert l==2 and h in (1,2) and e<=1
    if h==2 and e==1:assert g==1

def hist(v):
    a,b,c=v
    if (a+b+c)%2:return (-1,)*4
    n=(a+b+c)//2
    return (32-n,n-b,n-a,n-c)

@lru_cache(None)
def labels(typ):
    result=[]
    for rows in product(*(options[k] for k in typ)):
        r,s=map(hist,zip(*rows))
        if min(r+s)<0:continue
        if typ[2]=='Z' and len(gaps(rows[:2]))>1:continue
        result.append((rows,r,s))
    return result

def gaps(rows):
    return {abs(a-b) for a,b in rows if a!=b}

@lru_cache(None)
def fine_peak(n,m,zero_frequency):
    # Sum of distinct signed characters has parity n+m.
    z=n+m
    k=isqrt(z)
    if (k-z)%2:k-=1
    upper=k+Q(z-k*k,2*k+2)
    if (n,m)==(0,32):upper=Q(11,2)
    if zero_frequency:return max(0,(17*n+8*m-32*upper)/56)
    return max(0,(18*n+9*m-64*upper)/56)

@lru_cache(None)
def combined(s,groups):
    # Use each rank-zero cluster separately, then assign each group of rank-two cells.
    assert sum(map(lambda item:len(item[1]),groups))==len(set(i for m,B in groups for i in B))
    total=sum(fine_peak(n,0,i==0) for i,n in enumerate(s))
    for m,B in groups:
        total+=max(fine_peak(s[i],m,i==0)-fine_peak(s[i],0,i==0) for i in B)
    return total

count=0
def check(base,s,*groups):
    global count
    if base>limit:return
    assert base+combined(s,groups)>limit,(base,s,groups)
    count+=1

# l=2, h=1. The common polar vector is 3 in histogram coordinates.
allfour=(0,1,2,3)
for c in 'LMHT':
    typ=c+c+'Z'
    j=Q(minimum[c],4)
    for rs,r,s in labels(typ):
        base=j+Q(32-r[0],4)
        if base>limit:continue
        # e=0, g=0 or 1
        check(base+1,s,(32,allfour))
        check(base+1,s,(32,(0,3)))
        for b,d in options['Z']:
            check(base+1+Q(b,8),s,(32-d,(0,3)),(d,(1,2)))
        # e=1, g=1
        for b,d in options[c]:
            if len(gaps(rs[:2]+((b,d),)))>1:continue
            B=base+Q(minimum[c]+b,8)
            check(B,s,(32-d,(0,)),(d,(3,)))
            for i in (1,2):check(B,s,(32-d,(0,i)),(d,(3,3^i)))
        # e=1, g=2
        if base+Q(minimum[c]+12,8)>limit:continue
        for uv,w,m in labels(typ):
            if len(gaps(rs[:2]+uv[:2]))>1:continue
            B=base+Q(minimum[c]+32-w[0],8)
            for i in (1,2):check(B,s,(m[0],(0,)),(m[3],(3,)),(m[i],(1,)),(m[i^3],(2,)))

# l=h=2. The three distinct polars have unordered types.
for tokens in combinations_with_replacement('LMHT',3):
    typ=''.join(tokens)
    if typ.count('T')>1:continue
    j=Q(sum(minimum[k] for k in typ),8)
    for rs,r,s in labels(typ):
        base=j+Q(32-r[0],4)
        if base>limit:continue
        # e=0
        check(base+(typ=='LLL'),s,(32,allfour))
        for b,d in options['Z']:
            check(max(j,8)+(typ=='LLL')+Q(32-r[0],4)+Q(b,8),s,(32-d,allfour))
        # e=1, g=1. Project to one scalar.
        for i,c in enumerate(tokens):
            H=tuple(k for k in allfour if (k&(i+1)).bit_count()%2==0)
            K=tuple(k for k in allfour if k not in H)
            for b,d in options[c]:
                if len(gaps((rs[i],(b,d))))>1:continue
                check(base+Q(minimum[c]+b,8),s,(32-d,H),(d,K))
print('Exact simultaneous peak comparisons',count)
