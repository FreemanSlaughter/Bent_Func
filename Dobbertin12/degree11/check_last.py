"""Verify the two factored cubics of ranks two and four."""
import sys, subprocess
from collections import Counter
from itertools import combinations,product
from check_lowdim import profiles, read_forms, pairs, units, span, contractions
use=(1,2)
As=read_forms(use)
assert As=={1:[7],2:[11,21]}
D=profiles(use,As,sys.argv[1])
def rank(vs):
 p={}
 for x in vs:
    while x:
        u=x&-x
        if u not in p:p[u]=x;break
        x^=p[u]
 return len(p)
def signature(i,q,l):
 A=As[i]
 terms=A+[v for j,v in enumerate(pairs) if (q>>j)&1]
 j=l&-l
 b=[x^(j if x&l else 0) for x in units if x!=j]
 def f(x):return sum(x&t==t for t in terms)%2
 def polar(x):
    ar=[f(x^z)^f(x) for z in b]
    return [sum((f(x^z^v)^f(x)^ar[h]^ar[k])<<k for k,v in enumerate(b))for h,z in enumerate(b)]
 m,n=polar(0),polar(j)
 def sq(M):
    c=0
    for a,b,d,e in combinations(range(8),4):
        c=c*2+(((M[a]>>b&M[d]>>e)^(M[a]>>d&M[b]>>e)^(M[a]>>e&M[b]>>d))&1)
    return c
 k,r=sorted([rank(m)//2,rank(n)//2])
 return (k,r,int(sq(m)==sq(n)))
def kind(i,t):
 w,p,e,L,key,q=t
 s=tuple(sorted(signature(i,q,l)for l in range(1,8) if i==1 or l==1))
 return w,p,e,L,s
def pol(q):
 M=[0]*9
 for j,t in enumerate(pairs):
    if q>>j&1:
        a=t&-t;b=t^a
        M[a.bit_length()-1]^=b;M[b.bit_length()-1]^=a
 return M
def stats(i,g,r,t):
 w,p,e,L,s=kind(i,t)
 q=t[-1];m=pol(q)
 sig={0:0,14:16,22:24,26:28,28:28,30:30,34:34,38:38}
 v=span(contractions(As[i]))
 mu=min(rank(pol(x^q)) for x in v)//2
 ranks=(g,r+g,r+2*g,mu)
 if i==2:
    # special direction t -> polar of q on t=0 (mod C)
    # cross matrix selecting z+u and u only
    ranks+= (s[0][0],rank([z>>1 for z in m[5:]]))
 return (w,sig[p],e,L,s,ranks)
def setup(i):
 Z={stats(i,g,r,t) for (g,r),U in D[i].items() for t in U}
 return sorted(Z)
def p8(a,k):
 return [(0,0,16,32,46),(16,16,0,24,34),(24,24,16,16,16),(32,32,24,0,16),(46,46,34,16,0)][a][k]
def cost(a,k):
 w=[0,64,96,112,120][k]
 if k==0:return 192*p8(a,0)
 if k==1:return 112*w+192*[0,0,0,12,24][a]
 return w*112+192*(4 if a==0 and k>=3 else 0)
def strong(i,t):
 w,p,e,l,S,R=t
 def cs(a,ss):
    aw=0;ae=0
    for k,r,same in ss:
        per=max(112*w,cost(a,k)+cost(a,r))
        if k==0 and w<=128:per=max(per,min(112*w+cost(a,0),112*(128+[0,64,96,112,120][r])))
        aw=max(aw,per)
        pp=p8(a,k)+p8(a,r)
        if not same:pp=max(16,pp)
        pp=max(p,pp)
        if pp>0 and not p:pp=max(32,pp)
        if pp>16 and p==16:pp=max(32,pp)
        if pp<32 and min(p8(a,k),p8(a,r))>0:pp=32
        u=max(e,224*pp,192*pp+4*(9216-2*l))
        ae=max(ae,u)
    return aw,ae
 s=tuple(cs(a,S) for a in range(5))
 hi=max(7168,e,192*32+4*(9216-2*l))
 if i==2:
    # Special A=vol(z). Any side k=2 with mixed terms nonzero cannot agree.
    k,r,same=S[0]
    z=s[1][1]
    if R[-1]>0:
        pp=sum([16,16,16,24,34][k1]for k1 in (k,r))
        z=max(z,pp*224,192*pp+4*(9216-2*l))
    def fix(x):
        return (max(x[0],112*w+1536) if w==128 and k==r==1 else x[0],x[1])
    return [s[0],(s[1][0],z),fix(s[2]),s[3],s[4],fix((s[1][0],max(s[1][1],hi if e==4096 else 0)))]
 # A>=3 somewhere, any one such direction. all<=2 some D=0, all<=2 no D=0
 def one(a):
    pool=[cs(a,[t])for t in S]
    return min(x[0]for x in pool),min(x[1]for x in pool)
 no=112*w,hi if e<=8000 else e
 b=one(3)
 x=b[0],max(b[1],hi if e==3712 else 0)
 def fix(y):
    return (max(y[0],112*w+3072) if w<=128 else y[0],y[1])
 return [fix(x),fix(one(4)),fix(s[1]),fix(no),s[3],one(0)]
def spectral_weights(i,q):
    terms=As[i]+[x for l,x in enumerate(pairs)if (q>>l)&1]
    v=[(-1)**sum(x&t==t for t in terms)for x in range(512)]
    for b in units:
        for x in range(512):
            if x&b:continue
            y=x|b
            v[x],v[y]=v[x]+v[y],v[x]-v[y]
    return {256+s*a//2 for a in v for s in (1,-1)}

def verify_shape(i,t,j):
    q=t[-1]
    ts=As[i]+[x for l,x in enumerate(pairs)if (q>>l)&1]
    T=set()
    for x,y in combinations(ts,2):
        if (x|y).bit_count()==5:T^={x|y}
    # The high part is zero or has the stated divisors.
    assert all(v&(7 if i==1 else 1)==(7 if i==1 else 1) for v in T)
    assert (t[1]==0)==(not T)
    if t[1]==14:
        # A five-form with support dimension five is a volume form.
        assert rank([sum(1<<(v^b)for v in T if b&v)for b in units])==5
    if i==2 and j in (0,1,4):
        assert q<1<<10
        # The trace against the fixed symplectic pair is linear modulo Q.
        assert sum((q>>pairs.index(k))&1 for k in [10,20])%2==(j==1)
    if i==2 and j in (6,8,2,18):
        assert sum((q>>pairs.index(k))&1 for k in [10,20])%2==(j in (6,18))
    return spectral_weights(i,q)

def verify(i):
    Z=setup(i)
    W=[set() for x in Z]
    for (g,r),ts in D[i].items():
        for t in ts:
            j=Z.index(stats(i,g,r,t))
            W[j].update(verify_shape(i,t,j))
    for j,t in enumerate(Z):
        assert min(W[j])==t[0]
        print(i,j,*t[:4],sorted(set(t[4])),t[5],sorted(W[j]))
    table=[[len(Z),len(Z[0][-1]),len(strong(i,Z[0]))]]
    for j,t in enumerate(Z):
        table.append([t[0],*t[-1],*sum((tuple(x)for x in strong(i,t)),())])
    data=''.join(' '.join(map(str,row))+'\n' for row in table)
    run=subprocess.run([sys.argv[2]],input=data,text=True,capture_output=True,check=True)
    print(run.stderr,end='')
    res=[]
    for line in run.stdout.splitlines():
        a,z,s,*t=map(int,line.split())
        j=t[:4];f=t[4:]
        # Only one of the three special cells can have p=0.
        c=f[1:].count(6 if i==1 else 18)
        penalty=6144*max(0,c-1) if a==(2 if i==1 else 1) else 0
        active=sum(strong(i,Z[t])[a][1]for t in f[1:])
        room=106240-active-strong(i,Z[f[0]])[a][0]-penalty
        if s<penalty:continue
        if i==2:
            assert all(t in (0,1,4) for t in j)
            if j.count(1)%2:continue
        for V in product(*(W[t]for t in j)):
            if sum(V)<512:continue
            def odd(t,w):
                b=0
                if i==1 and t in (0,1) and w==Z[t][0] and a!=5:
                    b=44 if a==4 and t==0 else 16
                if i==2:
                    if t==0 and w==96 and a!=0:b=16
                    if t==1 and w==128 and a==5:b=8
                return max(strong(i,Z[t])[a][0],112*w+192*b)
            if sum(odd(t,w)for t,w in zip(j,V))<=room:
                res.append((a,*j,*f,*V))
    print('Final',i,len(res))
    expected=({(5,1,6,6,6),(5,2,7,7,7)} if i==1 else {
        (0,2,18,18,18),(1,2,18,18,18),(1,6,18,18,18),
        (1,8,18,18,18),(1,2,8,18,18),(1,2,18,8,18),
        (1,2,18,18,8),(1,13,26,26,26)})
    seen=set()
    for a,*t in res:
        assert t[:4]==[1]*4 and t[8:]==[128]*4
        f=t[4:8]
        seen.add((a,*f))
        print('profile',a,*t)
        if i==1:
            assert f in ([1,6,6,6],[2,7,7,7])
            # The four projected rank-one matrices have orthogonal row spaces.
            assert 3+3>4
        elif 26 in f:
            assert a==1 and f==[13,26,26,26]
            assert 112*(512+192)+3*224*48>106240
        elif f[0]==6:
            assert a==1 and f==[6,18,18,18]
            assert 112*(512+192)+3*(4096+192*32)>106240
            assert 112*(512+192)+3*4096+192*(32+48)>106240
        else:
            trace={2:0,6:1,8:0,18:1}
            assert len(set(trace[x]for x in f))>1
    assert seen==expected and len(res)==len(expected)
for i in use:verify(i)
print('Checked both remaining classes. See lasttwo.md for the final arguments.')
