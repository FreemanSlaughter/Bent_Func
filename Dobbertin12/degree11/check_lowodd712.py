"""Run verify_lowodd712.sh for the joint low-section census over 16 weights."""
from pathlib import Path
import subprocess
from check_high640 import anf, wh, par
from check_triples640 import word,p,A
from cubictop704 import group
import check_nine648 as cut
from check_high640 import rank,spaces
from collections import Counter
from itertools import combinations
import numpy as np
pairs=list(combinations(range(6),2))
R=sum(1<<i for i,t in enumerate(pairs) if t in [(0,1),(2,3),(4,5)])
def bits(v):
    while v:
        yield (v&-v).bit_length()-1
        v&=v-1
def matrix(mask):
    z=[0]*6
    for i in bits(mask):
        a,b=pairs[i]
        z[a]|=1<<b;z[b]|=1<<a
    return z
def wedge(a,b):
    return sum(1<<t for t,(i,j) in enumerate(pairs)
               if ((a>>i)&(b>>j) ^ (a>>j)&(b>>i))&1)
def images(v):
    a=[0]
    for x in v:
        a.extend([k^x for k in a])
    return tuple(a)
def action(g,p):
    y=0
    for i in bits(p):
        a,b=pairs[i]
        y^=wedge(g[1<<a],g[1<<b])
    return y
def compose(y,x):return tuple(y[i]for i in x)
def inv(x):
    a=[0]*len(x)
    for i,v in enumerate(x):a[v]=i
    return tuple(a)
def orbits():
    mul=[]
    for v in range(1,64):
        f=(v&21)*2^(v&42)//2
        g=tuple(i^v if (i&f).bit_count()%2 else i for i in range(64))
        assert len(set(g))==64 and action(g,R)==R
        mul.append((g,images([action(g,1<<i)for i in range(15)])))
    zero=tuple(range(64))
    eligible={}
    for p in range(1<<15):
        a,b=rank(matrix(p)),rank(matrix(p^R))
        if (a,b) in [(2,4),(4,4),(6,6)]:
            eligible[p]=(a,b)
    print('eligible',Counter(eligible.values()))
    used=set()
    for p in eligible:
        if p in used:continue
        visit={p:zero};back={p:zero};queue=[p];stab=[]
        closed={zero}
        for a in queue:
            for g,k in mul:
                b=k[a]
                if b not in visit:
                    h=compose(g,visit[a])
                    visit[b]=h
                    back[b]=inv(h)
                    queue.append(b)
                elif len(closed)*len(visit)<1451520:
                    h=compose(back[b],compose(g,visit[a]))
                    if h in closed:continue
                    assert action(h,p)==p and action(h,R)==R
                    stab.append(h)
                    ext=list(closed)
                    for h in ext:
                        for z in stab:
                            w=compose(h,z)
                            if w not in closed:closed.add(w);ext.append(w)
        used.update(queue)
        if eligible[p][0]==6:used.update(x^R for x in queue)
        print('rep',p,eligible[p],len(visit),len(stab),len(closed),flush=True)
        yield p,stab
    assert used==set(eligible)
def mixed():
    for p,gens in orbits():
        for d in range(4):
            seen=set()
            count=Counter()
            for B in spaces(6,d):
                v=tuple(sorted(images(B)))
                if v in seen:continue
                seen.add(v)
                queue=[v]
                for z in queue:
                    for g in gens:
                        y=tuple(sorted(g[a]for a in z))
                        if y not in seen:
                            queue.append(y);seen.add(y)
                u=matrix(p);m=matrix(p^R)
                a=rank(u+list(B))-rank(u)
                b=rank(m+list(B))-rank(m)
                count[a,b]+=1
                yield p,tuple(B)
            print('mixed',p,d,len(seen),sum(count.values()),dict(count),flush=True)

def make():
    with open('mixed','w')as f:
        for i,(p,q) in enumerate(mixed()):
            mon1=[(8<<a)+(8<<b)for j in bits(p)for a,b in [pairs[j]]]+[(1<<j)+(8<<k)for j,v in enumerate(q)for k in bits(v)]
            mon2=[(8<<a)+(8<<b)for j in bits(R)for a,b in [pairs[j]]]
            print(i,len(mon1),len(mon2),*mon1,*mon2,file=f)

def tags(h):
    return [1<<i for i in range(9)if h>>i&1]


def encode(terms):
    return ' '.join(map(str,[11,*sorted(terms)]))


def readplans():
    plans=[]
    for line in Path('mixed').read_text().splitlines():
        i,n,r,*mon=map(int,line.split())
        assert len(mon)==n+r and i==len(plans)
        plans.append([512|v for v in mon[:n]]+[1024|v for v in mon[n:]])
    assert len(plans)==158
    return plans


def equiv(rows):
    result=subprocess.run(['./equiv'],input='\n'.join(rows)+'\n',text=True,capture_output=True,check=True)
    return result.stdout.splitlines()


def stats(s):
    d,*m=map(int,s.split())
    assert d==11 and max(v.bit_count()for v in m)==3
    x=np.arange(2048)
    y=sum(((x&v)==v).astype(int) for v in m)%2
    w=int(y.sum())
    assert w in range(712,953,16)
    return w,(2*w-int(abs(wh(1-2*y)[1:]).max()))//4


def initial():
    for m in range(256,288,8):
        assert all(cut.fails(1024,m,2*m-4*r) or not cut.third_cut(r,2*m-4*r,[],'')
                   for r in range(128,m//2+1,4))
        assert m<288 and (m<272 or not cut.triples_second(712,m,2*m-448,[]))
    assert all((s%32!=0)==(k==3) for s,entries in cut.D9.items() for k,l,z in entries)
    for w in range(712,953,16):
        h=1024-2*(w-224)
        assert cut.T10.get(h,set())==({(2,0,h//4)} if abs(h)<=144 else set())


def triples():
    words=[]
    for r in range(4):
        B=A^par(p & (p>>3) & ((1<<r)-1))
        for i in range(64):
            for bit in range(2):
                y=word(2,(),B^par(p&i)^bit)
                w=int(y.sum())
                if 712<=w<=952 and abs(wh(1-2*y)[1:]).max()==2*w-896:
                    words.append(encode(anf(y)))
    reps=sorted((stats(s),s) for s in equiv(words))
    assert all(m==224 for (w,m),s in reps)
    Path('triples').write_text(''.join(s+'\n' for d,s in reps))
    return Counter(w for (w,m),s in reps)


def census():
    plans=readplans()
    # Put the boundary and pencil models at 712 first to recover those IDs.
    old=Path(__file__).with_name('low712_models.txt').read_text().splitlines()[6:]
    assert len(old)==8
    tops=old+[encode([7]+v+[1536|j for j in tags(z)])for v in plans for z in range(8)]
    Path('source').write_text('\n'.join(tops)+'\n')
    ids=[j for i,j,*cols in group(['source'])]
    assert len(ids)==len(tops) and len(set(ids))==137
    allparts={}
    low={}
    n=Counter()
    for line in Path('histogram').read_text().splitlines():
        w,m,k,c=map(int,line.split())
        j=ids[8+k]
        allparts[j]=min(allparts.get(j,w),w)
        if m<288:
            low[j]=min(low.get(j,w),w)
            n[w]+=c
    print('Cubic parts for all m>=256',len(allparts),sorted(Counter(allparts.values()).items()))
    print('Cubic parts for m<288',len(low),sorted(Counter(low.values()).items()))
    assert len(allparts)==135 and len(low)==49
    assert set(ids[8:])==set(allparts)
    for name,parts in [('alltops',allparts),('tops',low)]:
        key=sorted(parts,key=lambda j:(parts[j],j))
        Path(name).write_text(''.join(tops[j]+'\n' for j in key))
    ix={v:i for i,v in enumerate(key)}
    assert list(ix)[:6]==list(range(6))
    data={}
    rows=[]
    for row in Path('narrow').read_text().splitlines():
        w,m,u,i,a,j,b,k,c=map(int,row.split())
        q=list(range(8))+plans[u]
        q+=[512|v for v in tags(i)+([0] if a<0 else [])]
        q+=[1024|v for v in tags(j)+([0] if b<0 else [])]
        q+=[1536|v for v in tags(i^j^k)+([0] if a*b*c<0 else [])]
        s=encode(q)
        z=ix[ids[8+u*8+((i^j^k)&7)]]
        assert data.setdefault(s,(w,m,z))==(w,m,z)
        rows.append(s)
    print('Inputs through m=272',len(rows))
    assert len(rows)==25487
    reps=sorted((data[s],s)for s in equiv(rows))
    cnt=Counter()
    with open('models','w')as words, open('idx','w')as idx:
        for i,((w,m,z),s) in enumerate(reps):
            assert stats(s)==(w,m)
            cnt[w,m]+=1
            print(s,file=words)
            print(i,w,m,z,file=idx)
    assert len(reps)==2353 and all(m in [256,272]for w,m in cnt)
    tri=triples()
    print('weight triples non-triple-inputs m256 m272')
    for w in range(712,953,16):
        print(w,tri[w],n[w],cnt[w,256],cnt[w,272])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    initial()
    make()
    with open('mixed')as source,open('narrow','w')as narrow:
        subprocess.run(['./generate'],stdin=source,stdout=narrow,check=True)
    census()
