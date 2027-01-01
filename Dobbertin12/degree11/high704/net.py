from check_high688 import *
from check_high672 import core
from check_high640 import rank,span
def nets():
 a,b,c,d,e,f,g,h=[1<<i for i in range(8)]
 for r,(A,B,t) in enumerate([
   (pair(a,b)^pair(c,d),pair(a,b)^pair(e,f),6),
   (pair(a,c)^pair(b,d),pair(a,e)^pair(b,f),6),
   (pair(a,b)^pair(c,d),pair(a,c)^pair(b,e),5),
   (pair(a,b)^pair(c,d),pair(a,c)^pair(b,d)^pair(c,d),4)]):
    for l in range(3):
        n=t+l
        for S in H.spaces(t,4-l):
            V=S+tuple(1<<j for j in range(t,n))
            for C in forms(V):
                if net_rank(A^C)!=4:continue
                g,h=net_rank(B^C),net_rank(A^B^C)
                if not (g==6 and h==6 or g==4 and h<8):continue
                yield r,n,[0,A,B,A^B,C,C^A,C^B,C^A^B]
def choices(n,Q):
 X=np.arange(1<<n)
 def quad(q):
    w=np.zeros_like(X)
    for i,a in enumerate(rows(q)):
        w^=(X>>i&1)&H.par(X&(a&((1<<i)-1)))
    return w
 A=[None]+[net_choices(q,n) for q in Q[1:]]
 f=[next(iter(a)) for a in A[1:5]]
 k=reduce(operator.xor,f)
 red={}
 for i in range(1,5):
    for u in range(1<<n):
        if any((z&u).bit_count()%2 for z in rows(Q[i])):continue
        def act(q):
            return sum(((z&u).bit_count()%2)<<j for j,z in enumerate(rows(q)))
        t=(act(Q[5]) if i in [2,3,4] else 0)^((act(Q[6])<<n) if i in [1,3,4] else 0)
        while t:
            l=t.bit_length()
            if l not in red:
                red[l]=t
                break
            t^=red[l]
 single=net_rank(Q[6])==4
 xs=[A[i][v][0] for i,v in enumerate(f,1)]
 for i in A[5]:
    for j in A[6]:
        if any((i|(j<<n))>>(p-1)&1 for p in red):continue
        m=k^i^j
        if single:
            if m in A[7]:continue
            t=quad(Q[7])^H.par(m&X)
            Z=[t,t^1]
        else:
            if m not in A[7]:continue
            Z=[A[7][m][0]]
        for z in Z:
            T=np.concatenate([np.zeros_like(X)]+xs+[A[5][i][0],A[6][j][0],z])
            if abs(wh(1-2*T)[1:]).max()<=len(T)//8:
                yield T
def fastnet():
 seen=set();totals=Counter()
 for r,n,Q in nets():
    _,A,B,_,C,*_=Q
    if (r,n,C) in seen:continue
    t=[6,6,5,4][r]
    delta=[C];seen.add((r,n,C))
    for z in delta:
        for g in group(t,A,B):
            y=move(z,g)
            if (r,n,y) not in seen:
                seen.add((r,n,y));delta.append(y)
    totals[r,n]+=1
    yield from choices(n,Q)
 print('orbits',sorted(totals.items()))
def collect(name,words,peak=256):
 seen=set()
 with open(name+'.in','w') as f:
    for t in words:
        if t.tobytes() in seen:continue
        seen.add(t.tobytes())
        assert 2048*int(t.sum())==704*len(t)
        assert max(abs(wh(1-2*t)[1:]))*2048==peak*len(t)
        if rank(list(map(int,np.flatnonzero(wh(1-2*t)))))!=len(t).bit_length()-1:t=core(t)
        print(len(t).bit_length()-1,*anf(t),file=f)
 print(name,'input',len(seen),flush=True)
 with open(name+'.in') as f,open(name+'.models','w') as out:
    subprocess.run(['./equiv'],stdin=f,stdout=out,check=True)
 print(name,'classes',len(Path(name+'.models').read_text().splitlines()),flush=True)
if __name__=='__main__':collect('net',fastnet())
