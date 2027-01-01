"""Degree eleven, rank eight at weight 1088, a triple on the radical.
The score uses denominator 16*28. No numerical optimizer is needed.
"""
from collections import Counter
from itertools import product, combinations, combinations_with_replacement, permutations
from functools import lru_cache
from fractions import Fraction as Q
from check_cubic8 import scalar

unit=16*28
cap=unit*278+128
assert Q(cap,unit)==4*((Q(68*136,256)+15-Q(1,8))*Q(16,7)-32)-60

def cell(m):
    # Store 8U,8V,8D and the parity of P. Remove the common sign.
    states={(0,0,0,0)}
    for v in range(8):
        s=(-1)**((v==0)+bool(v&m))
        states={(u+s*h,w+s*h*(-1)**(v&1),d+324-h*h,p^int(h in (10,-6)))
            for u,w,d,p in states for h in (18,10,2,-6,-14)}
    out={}
    for a,b,d,p in states:
        sign=1 if a%16==12 else -1
        u,w=sign*a//4,sign*b//4
        assert 4*u==sign*a and 4*w==sign*b and u%4==w%4==3
        out[u,w,p]=min(out.get((u,w,p),10**9),2*d)
    return [(Q(u,2),Q(w,2),Q(d,16),p) for (u,w,p),d in out.items()]

D=[cell(i) for i in range(3)]
inactive=[Q(4*j-1,2) for j in range(-9,10)]
def dual(lam,b,c,parity,labels):
    d=[min(z+u*u/4-lam*u+b*v+c*v*v-p*parity for u,v,z,p in D[i]) for i in labels]
    ni=min(u*u/4-lam*u for u in inactive)+min(b*v+c*v*v for v in inactive)
    h=120*ni-128*(abs(lam)+abs(b))-256*64*c
    return (*d,h)

def prices():
    lines=[]
    for lam in [Q(i,4) for i in (0,1,3,5,7,-1,-3,-5)]:
        a,b,h=dual(lam,0,0,0,(0,1))
        p=min(z+u*u/4-lam*u-(a,b)[i] for i in [0,1] for u,v,z,j in D[i] if j)
        assert 0<=p<=28
        vals=[16*x for x in (a,b,h,p)]
        assert all(v.denominator==1 for v in vals)
        lines.append(tuple(map(int,vals)))
    assert (427,171,-5080,256) in lines
    return lines

lines=prices()

# Lower bound from the first comparison, for n,u and lower bounds on e,p+e.
@lru_cache(None)
def cost(n,u,e,z):
    return unit*(n+e)+max(a*(136-u)+b*u+h+p*max(10,z-e) for a,b,h,p in lines)

def floor(i,k):
    if min(i,k)==0:return 46
    if min(i,k)==1:return 32 if max(i,k)==3 else 46
    return 30

@lru_cache(None)
def line(u,v,w):
    if u[:2]==v[:2]==w[:2]==(1,3):return False
    for a,b,c in [(u,v,w),(v,w,u),(w,u,v)]:
        if a[0]>b[0]+c[0] or a[0]>b[1]+c[1] or a[1]>b[0]+c[1] or a[1]>b[1]+c[0]:return False
        if a[2]>b[2]+c[2] or a[3]>b[3]+c[3]:return False
    return True

# The 30 assignments of the seven positions to the Fano plane up to GL(3,2).
g=tuple(range(7))
triples=tuple((i,j,k) for i,j,k in combinations(g,3) if (i+1)^(j+1)==k+1)
orders=set(tuple(sorted(tuple(sorted(p[j] for j in row)) for row in triples)) for p in permutations(g))
assert len(orders)==30
def geometry(S,n,u):
    for pat in orders:
        for i,j,k in pat:
            if not line(S[i],S[j],S[k]) or S[i][2]+S[j][2]+S[k][2]>2*n or S[i][3]+S[j][3]+S[k][3]>2*u:break
        else:return True
    return False

def bound3(S):
    ranks=sorted(x[0] for x in S)
    i=max(ranks)
    n1=ranks.count(1)
    high=sum(r>=3 for r in ranks)
    base=[138,150,150,158,166][i]
    if high>=2 and 0 not in ranks:base=max(base,170)
    if ranks.count(4)>=2 and 0 not in ranks:base=max(base,178)
    l=sum(128-(128>>r) for r in ranks)//4
    surcharge=0
    if not ranks.count(0) and n1>=2:
        surcharge=16 if n1==3 and high==4 else 9
    if any(k==0 for i,k,n,u in S):surcharge=max(surcharge,10)
    bound=max(base,l+surcharge)
    return bound+(2-bound)%4

def seven(E,r,j,S=(),a=0,n4=0,u4=0,high=0,P=0,l4=0,N=0):
    m=7-len(S)
    if not m:
        if high<r:return
        n=n4//4;u=u4//4
        if n<N or u<max(x[3] for x in S):return
        e=max(0,10+N-n)
        score=cost(n,u,e,max(0,P-n))
        if max(j*unit,l4*112)+score>cap:return
        if bound3(S)*unit+score>cap:return
        if not geometry(S,n,u):return
        rem.append((S,n,u,bound3(S),Q(score,unit)))
        return
    # From lambda 5/4 any feasible row has j+n+(136-u)/2 <=232.
    limit=4*(232-j)
    for i in range(a,len(E)):
        z=E[i]
        r0,k,n,u=z
        if (2*n-u)*m+2*n4-u4>limit*2-544:break
        if n4+n>limit or n*4>limit or u4+u>544:continue
        seven(E,r,j,S+(z,),i+int(n==0),n4+n,u4+u,max(high,r0),max(P,n+floor(r0,k)),l4+128-(128>>r0),max(n,N))

def few():
    rest=[]
    for dim in range(3):
        for S in combinations_with_replacement(scalar(136),(1<<dim)-1):
            ranks=tuple(y[0] for y in S)
            r=max(ranks or (0,))
            j=[138,150,150,166,174][r]
            if dim==2:
                if not line(*S):continue
                if min(ranks)>0:
                    j=max(j,170)
                    if r>=3:j=max(j,174 if ranks==(1,2,3) else 178)
                    if min(s[1] for s in S)==0:j=max(j,186)
            n,u=[sum(s[t] for s in S)//(2 if dim==2 else 1) for t in (2,3)]
            if n>120 or u>136 or any(s[2]>n or s[3]>u for s in S):continue
            e=max(0,10+max([s[2] for s in S]+[0])-n)
            z=max([0]+[floor(i,k)+x-n for i,k,x,y in S])
            if n==0:e,z=30,66
            if j*unit+cost(n,u,e,z)<=cap:rest.append((S,j,n,u,e,z))
    print('Dimensions 0 to 2',rest)
    assert rest==[(((4,0,0,136),),174,0,136,30,66),
                  (((1,3,28,36),(3,1,28,100),(4,0,0,136)),186,28,136,10,32)]
    for (_,j,n,u,e,z),l,b,c,p,count in zipdata(rest):
        high,low,h=dual(l,b,c,p,(1,2))
        assert 0<=p<=28
        bound=j+n+e+(count*high+(136-count)*low+h+p*(z-e))/28
        print('Shared coefficient',count,'lower bound',bound)
        assert bound*unit>cap

def zipdata(rest):
    yield rest[0],Q(0),Q(77,120),Q(11,120),Q(104,15),136
    yield rest[1],Q(1,4),Q(7,12),Q(1,12),Q(20,3),100

if __name__=='__main__':
    few()
    for r,j in enumerate([138,150,150,158,166]):
        E=sorted([v for v in scalar(136) if v[0]<=r],key=lambda z:2*z[2]-z[3])
        rem=[]
        seven(E,r,j)
        print('Dimension 3, maximum half-rank',r,'survivors',len(rem))
        for t in rem[:3]:print(t)
        assert len(rem)==0
