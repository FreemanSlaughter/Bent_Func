"""Final pair 01/01 for rank six at weight 1152. Costs in units of 1/3360."""
from math import isqrt
from functools import lru_cache
from itertools import combinations
from collections import Counter

def span(basis):
    rows=[0]
    for b in basis:rows += [c^b for c in rows]
    return rows
mask=(1<<32)-1
x=[sum(1<<j for j in range(32) if j>>i&1) for i in range(5)]
tp=x[0]&x[1]^x[2]&x[3]
aff=span(x+[mask])
@lru_cache(None)
def info(N):
    T=tp^(x[0]^x[1] if N==12 else x[4])
    vals=set()
    for p in span([a&b for a,b in combinations(x,2)]):
        for y in (p^a for a in aff):
            if y: vals.add((int(p!=0)+(p==tp),(y&~T).bit_count(),(y&T).bit_count()))
    return sorted((c,a,b) for c,a,b in vals if not any(c==d and a>=u and b<=v and (a,b)!=(u,v) for d,u,v in vals))
def bnd(n,R):
    b=isqrt(n)
    b-=(b^n)&1
    assert 120%(2*b+2)==0
    sec=120*b+120*(n-b*b)//(2*b+2)
    return max(0,2160*n//(1<<R)-32*sec)
@lru_cache(None)
def gp(n,l,R):
    if not l:return 1000000 if n else 0
    return min(bnd(i,R)+gp(n-i,l-1,R) for i in range(n+1))
@lru_cache(None)
def Fnew(N,R,h,t,kind):
    A=32-N
    out=set()
    for l in range(h,6-2*R):
        D={0:0}
        for c,count in enumerate([(1<<(l-h))-1,((1<<h)-1-t)<<(l-h),t<<(l-h)]):
            for _ in range(count):
                new={}
                for j,r in D.items():
                    for e,p,q in info(N):
                        if e==c:new[j+p]=max(new.get(j+p,0),r+q)
                D=new
        for j,r in D.items():
            div=1<<max(0,l-1)
            lower=([0,4,6,8,10,11] if N==12 else [0,6,10,12,14,15])[l-h]
            a=max(-(-j//div),lower)
            if N==16:
                a=max(a,(l-t)+1 if l>t else 0)
            b=min(r//div,A)
            for u in range(a,N+1):
                for v in range(b+1):
                    term=gp(v,(1<<l)-1,R)+(A-v)*(1920 if R==0 else 840)
                    if kind==2 and R==1:
                        need= -(-(12*((1<<(l-h))-1)+8*((1<<h)-1-t)*(1<<(l-h)))//div)
                        charge=(A-v)*840+720*v
                        for w in range(min(v,A-need+u)+1):
                            charge=min(charge,(A-v)*840+720*(A-w)+bnd(w,1))
                        term=max(term,charge)
                    value=840*N*R+u*(1680>>R)+term
                    out.add((value,l,u,v))
    return sorted(out)
budget=361*240
rows=Counter()
for h in range(6):
 for t in range(min(h,1)+1):
  for e in range(max(0,h-2),min(h,3)+1):
   for y in range(t if e==h else 0,min(t,e)+1):
    j0=max(2*3360,3360*(8*((1<<h)-1)+t*4)//(1<<h))
    j1=3360*(4*((1<<e)-1)+y*2)//(1<<e)
    j=8*3360+max(5*3360,(7*3360 if h==2 and not e else 0),j0+j1)
    for N in [12,16]:
     for kind in (0,1,2):
        X=Fnew(N,0,h,t,0)
        Y=Fnew(28-N,1,e,y,kind)
        if not X or not Y:continue
        charge=0
        if kind==0:charge=36*360+max(0,32*360-(j-8*3360-j1)*3//14)
        if kind==1:
            charge=(8 if N==12 else 6)*720+max(0,16*720-(j-8*3360-j1)*3//7)
            if N==16 and e>y:charge+=2*720
        for a,l,u,v in X:
            if a+j+charge+Y[0][0]>budget:break
            for b,g,r,s in Y:
                total=a+b+j+charge
                if total>budget:break
                if N==12 and h>=3 and u==1:continue # even scalar inactive weights
                if N==16 and h>=2 and t and u<4:
                    # All polar pairs outside T have a rank-four member.
                    better=3360*(8*((1<<h)-1)+4*(1<<(h-1)))//(1<<h)
                    delta=max(0,better+j1+8*3360-j)
                    total+=delta if kind==2 else delta*4//7
                if N==12 and not u and h>=3 and kind==2:
                    delta=max(0,3360*(8*((1<<h)-1)+4*(1<<(h-2)))//(1<<h)-j0)
                    total+=delta
                if N==12 and h==3 and y and u<4 and kind==2:
                    total+=max(0,gp(v,4,0)-gp(v,(1<<l)-1,0))
                if total>budget:continue
                if h==1:
                    assert t==0 and N==12 and l>=3 and kind==2 and y==0 and g<=2
                    assert budget-total<3360 and u<12
                elif h==2:
                    assert N==16 and kind==1 and l==3 and g>=2 and e==0 and r<12
                    assert budget-total<3360*4//7
                elif h==3 and N==12:
                    assert t==e==y==1 and kind==2 and l==4 and u==4 and g==1 and r==0
                    assert budget-total<3360
                else:
                    assert h==3 and t==e==y==1 and N==16 and kind==2 and l==3 and u==4 and g==1 and r==0
                rows[(h,t,e,y,N,kind)]+=1
print(rows)
