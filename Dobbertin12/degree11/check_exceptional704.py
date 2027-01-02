"""The 19 exceptional nine-coordinate cores. Run verify_exceptional704.sh."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import subprocess as sp
from census704 import models
from check_high640 import np, par, rank
from cubictop704 import group
from check_period704 import audit

def phases(words):
    rows=[' '.join(map(str,[9]+[a for a in mon if a.bit_count()==3]))
          for mon in words.values()]
    Path('special').write_text('\n'.join(rows)+'\n')
    retained=total=0
    for i,j,*cols in group(['special']):
        if i!=j:continue
        tag=list(words)[i]
        row=rows[i]
        data=sp.check_output(['./aut'],input=row+'\n',text=True)
        audit(row,data)
        Path('gen').write_text(data)
        masks=sp.check_output(['./cover','0'],input=data,text=True,stderr=sp.DEVNULL)
        r=sp.run(['./filter','gen'],input=masks,text=True,capture_output=True,check=True)
        assert not r.stdout
        count=list(map(int,r.stderr.split()))
        assert len(count)==8 and count[1]==len(masks.splitlines())
        assert count[-2]>=480 and count[-1]>50
        print(tag,*count,flush=True)
        retained+=count[5]
        total+=count[1]
    print('phase totals',total,retained,3048*retained)

def nullity(X):
    """Cubic evaluation on the indicated points, and distance at least three."""
    D={}
    def reduce(v):
        while v and v.bit_length() in D:v^=D[v.bit_length()]
        return v
    for i in range(512):
        if i.bit_count()>3:continue
        v=reduce(int.from_bytes(np.packbits((X&i)==i,bitorder='little'),'little'))
        if v:D[v.bit_length()]=v
    # Fully reduce each column to a canonical syndrome.
    def canonical(v):
        for j in sorted(D,reverse=True):
            if v>>(j-1)&1:v^=D[j]
        return v
    cols=[canonical(1<<j) for j in range(len(X))]
    assert 0 not in cols and len(set(cols))==len(cols)
    return 130-len(D)

def vanishes(T,a,b):
    k,l=next((k,l) for k,l in combinations(range(9),2)
             if (a>>k&b>>l^a>>l&b>>k)&1)
    def fix(x):
        for z in [x,x^(1<<k),x^(1<<l),x^(1<<k)^(1<<l)]:
            if not ((z&a).bit_count()%2 or (z&b).bit_count()%2):return z
        assert False
    h=[fix(1<<u) for u in range(9) if u not in (k,l)]
    return not any(sum(T[x] for x in (0,i,j,k,i^j,i^k,j^k,i^j^k))%2
                   for i,j,k in combinations(h,3))

def levels(words):
    x=np.arange(512)
    rows=''.join(' '.join(map(str,[tag,9]+mon))+'\n' for tag,mon in words.items())
    data=sp.check_output(['./rk','--levels'],input=rows,text=True)
    counts=Counter()
    for row in data.splitlines():
        tag,*tail=row.split()
        a,b,l,z,r,cap=map(int,tail)
        T=sum(((x&m)==m).astype(int)for m in words[tag])%2
        lab=par(x&a)+2*par(x&b)
        assert z==64 and cap==488 and sum((T==0)&(lab==l))==64
        n=nullity(x[(T==0)&(lab!=l)])
        zero=vanishes(T,a,b)
        if zero:
            S=[x[(T==1)&(lab==i)]for i in range(4) if i!=l]
            assert sorted(map(len,S))==[32,32,48]
            spaces=[{j for j in range(512) if not np.any(par(j&(Y^Y[0])))}
                    for Y in S if len(Y)==32]
            assert all(len(U)==16 for U in spaces)
            assert spaces[0]&spaces[1]=={0,a,b,a^b}
        else:
            assert n<=10
        counts[zero]+=1
        print(row,n,int(zero))
    assert counts=={True:10,False:15}

if __name__=='__main__':
    assert __debug__
    lines=Path(__file__).with_name('rank704_checks.txt').read_text().splitlines()
    ids={row.split()[0] for row in lines if int(row.split()[3])}
    words={tag:A for tag,(d,A) in models() if tag in ids and d==9}
    assert len(words)==19
    levels(words)
    phases(words)
