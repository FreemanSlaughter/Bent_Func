"""Integer and rational checks for the m=36 odd-residue rank-eight exclusion."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement as cwr, product
from pathlib import Path
from math import prod
YS=(1,-3,5,-7,9,-11,13,-15,17)

def row(y):
    u=(1-y)%3-1
    v=(y-2*u)//3
    R=v+6*u
    a=(1-y)//4
    assert y==3*R-16*u and R%4==3
    return u,v,R,(v*v-1)//8,(1+u+a*(a+1)//2)%2

def histograms():
    # Enumerate exceptional values, then solve for the three ordinary counts.
    h=Counter()
    def extend(i,left):
        if i<len(YS):
            y=YS[i]
            cost=row(y)[3]
            for n in range(1+left//cost):
                h[y]=n
                yield from extend(i+1,left-cost*n)
        elif left==0:
            high=sorted((abs(y) for y,n in h.items() for _ in range(min(n,2))),reverse=True)
            if sum(high[:2])>28:return
            ordinary=558-sum(n*row(y)[0]**2 for y,n in h.items())
            difference=-420-sum(n*prod(row(y)[:2]) for y,n in h.items())
            if (ordinary+difference)%2:return
            counts=h.copy()
            counts[-3]=466-sum(n for y,n in h.items() if not row(y)[0])
            counts[1]=(ordinary-difference)//2
            counts[5]=(ordinary+difference)//2
            if min(counts.values())>=0:yield counts
    yield from extend(3,39)

def cases(stats):
    for h in histograms():
        stats['initial']+=1
        mass=sum(y*n for y,n in h.items())
        c=sum(row(y)[2]*n for y,n in h.items())
        assert c<=-1648
        e=sum(row(y)[4]*n for y,n in h.items())
        if mass%64==0 and mass>=-576 and e>=12:
            p=(mass+576)//32
            B=h[-11]+h[-15]+h[17]
            assert p%2==0 and 0<=p<=8 and p+B<=9
            assert e==30-2*p-2*B and c%32==0 and c//8+512==288-4*p-8*B
            stats['rank10 histograms']+=1
            stats[f'rank10 p={p}']+=1
        if mass%32 or (c+2048)%16:continue
        d=(c+2048)//16
        if d not in (0,16,24):continue
        stats['rank8 histograms']+=1
        assert -mass//32>=10 and mass%64==0
        for j in range(-mass//32,25,2):
            if d==0 and j!=-mass//32:continue
            for k in cwr((0,4,6,8,10,12,14,16,18),3):
                if sum(k)+j!=36 or k[0]+k[1]<8:continue
                for r in {0:[-1],16:[0,2,4],24:[-2,-3]}[d]:
                    # r=-2,-3 stand for even and odd parity of Q at d=24.
                    parity=int(r in (4,-3))
                    if k[0]==0 and parity==0:continue
                    stats['systems']+=1
                    yield h,d,j,k,r,parity

def rows():
    for Y in cwr(YS,4):
        R=[row(y)[2] for y in Y]
        Q=sum(R)//4
        H=sum(Y)//2
        V=sorted((abs((R[0]+R[l])//2-Q),abs(Y[0]+Y[l]-H)) for l in (1,2,3))
        yield Y,Q,H,V
ROWS=list(rows())

def system(h,d,j,k,r,p):
    n4=k.count(4) if p==0 else 0
    rhs=[h[y] for y in YS]+[256*j,32*j,1024,4*n4]
    labels,cols=[],[]
    for Y,Q,H,V in ROWS:
        if Q%2!=p or abs(Q+2)>d//4:continue
        if r==0 and Q not in (-2,2):continue
        if r==2 and Q not in (-4,-2,0):continue
        if any(Y.count(y)>h[y] for y in Y):continue
        if abs(H)>j or any(a>b for a,b in zip(sorted(t for _,t in V),k)):continue
        if sum(t==2 for v,t in V)<n4:continue
        if n4:assert all(v<=7 for v,t in V if t==2)
        extra=sum(v>=5 and t==2 for v,t in V)
        cols.append([Y.count(y) for y in YS]+[H*H,Q*H,Q*Q,extra])
        labels.append((Y,Q,H,V))
    # Slack column changes the lower bound into equality.
    cols.append([0]*12+[-1])
    return labels,cols,rhs

def integral_rows(cols,rhs):
    # Eliminate the original equalities, then check the lower bound.
    A=[list(map(Fraction,line)) for line in zip(*cols[:-1],rhs)][:12]
    L=len(cols)-1
    piv=[]
    for j in range(L):
        i=len(piv)
        k=next((k for k in range(i,len(A)) if A[k][j]),None)
        if k is None:continue
        A[i],A[k]=A[k],A[i]
        A[i]=[x/A[i][j] for x in A[i]]
        for u in range(len(A)):
            if u!=i and A[u][j]:
                A[u]=[x-A[u][j]*y for x,y in zip(A[u],A[i])]
        piv.append(j)
    free=[t for t in range(L) if t not in piv]
    assert len(free)<=2
    limits=[min(rhs[j]//cols[t][j] for j in range(9) if cols[t][j]) for t in free]
    for choice in product(*(range(l+1) for l in limits)):
        x=[0]*L
        for t,a in zip(free,choice):x[t]=a
        for i,t in enumerate(piv):x[t]=A[i][-1]-sum(A[i][s]*v for s,v in zip(free,choice))
        if any(v<0 or int(v)!=v for v in x):continue
        x=list(map(int,x))
        y=[sum(c*u for c,u in zip(x,line)) for line in zip(*cols[:-1])]
        if y[:12]==rhs[:12] and y[12]>=rhs[12]:yield x

def energy(group,number):
    """Possible energy on one of the three slices with this many large h entries."""
    if not 0<=number<=len(group):return set()
    dp=[set() for _ in range(number+1)]
    dp[0].add(0)
    for V in group:
        levels={}
        for v,t in V:levels.setdefault(t,set()).add(v*v)
        assert set(levels)=={2,6}
        for j in range(number,-1,-1):
            dp[j]={x+y for x in dp[j] for y in levels[2]} | (
                {x+y for x in dp[j-1] for y in levels[6]} if j>0 else set())
    return dp[number]

def geometry(case,labels,x,stats):
    h,d,j,k,r,p=case
    rows=[(Q,V) for (_,Q,_,V),n in zip(labels,x) for _ in range(n)]
    assert len(rows)==256 and all(t in (2,6) for Q,V in rows for v,t in V)
    groups=[[V for Q,V in rows if sum(t==6 for v,t in V)==n] for n in range(4)]
    a,b,c,e=map(len,groups)
    if k[0]==4:
        assert not e
        if k==(4,6,8):assert c>16
        else:assert k==(4,6,6) and c==7
        stats['size-four obstruction']+=1
        return
    assert k==(6,6,6) and j==18 and all(abs(Q)==2 for Q,V in rows)
    assert all(len(set(V))==1 for V in groups[0]+groups[3])
    base=sum(V[0][0]**2 for V in groups[0]+groups[3])
    if e not in (0,1):return
    for pair in cwr([0,1,2,4,8,16],3):
        if sum(pair)!=c+3*e or min(pair)<e:continue
        if pair[1]*pair[2]>16 or (pair[1]*pair[2]==16 and e==0):continue
        stats['pair counts before energy']+=1
        for z in pair:
            doubles=sum(pair)-z-2*e
            singles=16-doubles-e
            vs=energy(groups[2],doubles)
            if not any(1024-base-q in vs for q in energy(groups[1],singles)):
                break
        else:
            stats['after energy']+=1
            assert d==16 and r==0 and pair==(4,4,4) and e==1
            w=Counter(sum(t==6 for v,t in V) for Q,V in rows if Q==2)
            assert w=={0:3,1:9,2:3,3:1}
            assert [u for u in cwr([0,1,2,4,8,16],3) if sum(u)==18 and min(u)>0]==[(1,1,16),(2,8,8)]

def main():
    stats=Counter()
    separators=Path(__file__).with_name('separators.txt').read_text().splitlines()
    for case,s in zip(cases(stats),separators,strict=True):
        labels,cols,rhs=system(*case)
        if s:
            z=list(map(int,s.split()))
            assert len(z)==13 and sum(a*b for a,b in zip(z,rhs))>0
            assert all(sum(a*b for a,b in zip(z,col))<=0 for col in cols)
            stats['separated']+=1
            continue
        for x in integral_rows(cols,rhs):
            stats['integer tables']+=1
            geometry(case,labels,x,stats)
    for label,n in stats.items():print(label,n)
    assert stats['after energy']==1
    print('One final pattern, excluded by the four-flat argument.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled.')
    main()
