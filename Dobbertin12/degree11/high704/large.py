from net import *
from systems import systems
def insert(D,u):
 while u:
    j=u.bit_length()-1
    if j not in D:D[j]=u;return True
    u^=D[j]
 return False
def null(v,n):
 D={}
 for a in v:insert(D,a)
 for i in range(n):
    if i in D:continue
    z=1<<i
    for j in sorted(D):
        if (z&D[j]).bit_count()%2:z|=1<<j
    yield z
def code(z,x):
 return sum(x<<(3*k) for k in range(3) if z>>k&1)
def evaluate(B,z):
 return [reduce(operator.xor,[b>>(3*k)&7 for k in range(3) if z>>k&1],0) for b in B]
def name(P):
 return [sum(1<<b for a,b in P if i==a)+sum(1<<a for a,b in P if i==b) for i in range(5)]
def templates(r,D,tri=False):
    planes=[(0,j+1)for j in range(r)] if not tri else [(0,1),(0,2),(1,2)]
    s=3 if tri else r+int(r>0)
    P=[ [t for i,t in enumerate(planes) if z>>(3-r+i)&1] for z in range(8)]
    B=[list(null(name(p)[:s],s)) for p in P]
    perp=[list(null(v,3)) for v in D]
    C=list(null([code(z,x) for z in range(8) for x in perp[z]],9))
    M=list(null([sum(code(z,x)<<(9*i)for i in range(s) if u>>i&1) for z in range(8) for x in perp[z] for u in B[z]],9*s))
    J=[]
    for j in range(s):
        for x in (1,2,4):
            J.append(sum(code(1<<(3-r+k),x)<<(9*(a^b^j))for k,(a,b) in enumerate(planes)if j in (a,b)))
    for l in range(min(len(C),5-s)+1):
        for H0 in H.spaces(len(C),l):
            K=[reduce(operator.xor,[x for i,x in enumerate(C)if y>>i&1])for y in H0]
            U={}
            for a in J+[x<<(9*i) for x in K for i in range(s)]:insert(U,a)
            R=[a for a in M if insert(U,a)]
            for v in span(R):
                L=[v>>(9*i)&511 for i in range(s)]+K
                for z in range(1,8):
                    W=evaluate(L,z)
                    V=W[s:]+[reduce(operator.xor,[x for i,x in enumerate(W)if u>>i&1],0)for u in B[z]]
                    if set(span(V))!={0,*D[z]}:break
                else:yield P,L
def col(P,L):
    n=3+len(L);X=np.arange(1<<n)
    D={};A=[];base=(X&7==0).astype(int)
    for z in range(8):
        f=base.copy()
        h=evaluate(L,z)
        for a,b in P[z]:f^=(X>>(3+a))&(X>>(3+b))&1
        for i,x in enumerate(h):f^=par(x&X)&(X>>(i+3))
        A.append(f)
    sp=[wh(1-2*f) for f in A]
    for i in range(len(L)):
        C=[]
        for z in range(8):
            v=A[z]^A[z][X^(8<<i)]
            C.append(sum(int(v[1<<j]^v[0])<<j for j in range(n)))
        for a in [0,1,2,4]:
            insert(D,sum(C[z]<<(n*z)for z in range(8) if a==0 or z&a))
    ids=[[]]+[[int(t)for t in np.flatnonzero(abs(sp[z])==1<<(n-2)) if all((int(t)<<(n*z))>>j&1==0 for j in D)] for z in range(1,8)]
    last=set(ids[7])
    for Y in product(*ids[1:7]):
        w=reduce(operator.xor,Y)
        if w not in last:continue
        t=np.concatenate([f^par(i&X)^int(g[i]<0)for f,g,i in zip(A,sp,[0,*Y,w])])
        if max(abs(wh(1-2*t)[1:]))*16<=len(t):yield t
def large():
 for r in range(4):
    for i,D in enumerate(systems(r)):
        for tri in ([False,True] if r==3 else [False]):
            N=0;cnt=0
            for P,L in templates(r,D,tri):
                N+=1
                for v in col(P,L):
                    cnt+=1
                    yield v
            if N:print(r,i,int(tri),N,cnt,flush=True)
if __name__=='__main__':collect('m320',large(),128)
