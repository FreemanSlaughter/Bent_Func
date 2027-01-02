"""The light nine-flat of factor type at residue weight 728."""
from check_high688 import pair, forms, net_rank, group, move, net_choices, rows
from check_high640 import rank,wh,anf,par,spaces
import numpy as np
from collections import Counter
from itertools import product
import subprocess
from pathlib import Path

def families():
    a,b,c,d,e,f,g,h=[1<<i for i in range(8)]
    for r,(P,Q,t) in enumerate([
        (pair(a,b)^pair(c,d),pair(a,b)^pair(e,f),6),
        (pair(a,c)^pair(b,d),pair(a,e)^pair(b,f),6),
        (pair(a,b)^pair(c,d),pair(a,c)^pair(b,e),5),
        (pair(a,b)^pair(c,d),pair(a,e)^pair(f,g),7)]):
        seen=set(); stats=Counter()
        for S in spaces(t,t-4):
            for R in forms(S+tuple(1<<j for j in range(t,8))):
                b5,b6,b7=[net_rank(R^u)for u in (P,Q,P^Q)]
                if r==3:
                    if (b5,b6,b7)!=(6,8,4):continue
                    kind='D'
                elif b5==4 and b6==8 and b7<8: kind='A'
                elif (b5,b6,b7)==(4,6,8):kind='B'
                elif (b5,b6,b7)==(6,6,8):kind='C'
                else:continue
                stats[kind]+=1
                if R in seen:continue
                seen.add(R);delta=[R]
                for u in delta:
                    for v in group(t,P,Q):
                        assert rank(v)==8 and move(P,v)==P and move(Q,v)==Q
                        z=move(u,v)
                        if z not in seen:
                            seen.add(z);delta.append(z)
                stats['reps'+kind]+=1
                yield r,kind,[0,P,Q,P^Q,R,P^R,Q^R,P^Q^R]
        print('pencils',r,sorted(stats.items()),flush=True)

def sample(M,kind):
    u=[rows(q)for q in M]
    opts=[None]+[net_choices(q,8)for q in M[1:]]
    a,b,c,d=(next(iter(v))for v in opts[1:5])
    piv={}
    for i in range(1,5):
        for h in range(1,256):
            if any((z&h).bit_count()%2 for z in u[i]):continue
            def action(q):
                return sum(((z&h).bit_count()%2)<<j for j,z in enumerate(u[q]))
            l=(action(5)if i in [2,3,4]else 0) ^ ((action(6)<<8)if i in [1,3,4]else 0)
            while l:
                if l.bit_length()not in piv:
                    piv[l.bit_length()]=l;break
                l^=piv[l.bit_length()]
    blocked=sum(1<<(i-1) for i in piv)
    X=np.arange(256)
    if kind=='A':
        w=np.zeros_like(X)
        for l,v in enumerate(u[7]):
            w^=(X>>l&1)&par(X&(v&((1<<l)-1)))
    prefix=[np.zeros_like(X)]+[opts[i][j][0]for i,j in enumerate([a,b,c,d],1)]
    for i in opts[5]:
        for j in opts[6]:
            if (i|(j<<8))&blocked:continue
            k=a^b^c^d^i^j
            if kind=='A':
                if k in opts[7]:continue
                Z=[w^par(X&k)^v for v in (0,1)]
            else:
                if k not in opts[7]:continue
                Z=[opts[7][k][0]^int(kind=='B')]
            for z in Z: yield np.concatenate(prefix+[opts[5][i][0],opts[6][j][0],z])

def verify_sums():
    import check_nine648 as cut
    assert [(m,h)for kind,m,h,*_ in cut.survivors(728)[0] if kind=='factor9']==[(288,96),(296,96),(304,96)]
    sums=[0]+[j*(256>>i)for i in range(5)for j in [1,-1]]
    small=[v for v in sums if (256-v)//2>=96]
    for m in [288,296,304]:
        options={tuple(sorted(x,reverse=True))for x in product(small,repeat=3)if sum(x)==768-2*m}
        if m==296:
            assert not options
            continue
        assert options=={(64,64,64 if m==288 else 32)}
        cap=1456-4*m-abs(wh(np.array([256,*next(iter(options))]))[1:])
        other={y for y in product(sums,repeat=4)if sum(y)==1024-2*(728-m) and all(abs(wh(np.array(y))[1:])<=cap)}
        if m==288:
            assert {tuple(sorted(t))for t in other}=={(0,16,64,64),(-16,32,64,64),(16,32,32,64)}
        else:
            assert other=={tuple([64,32,16,64][k^i]for i in range(4))for k in range(4)}
        print(m,'opposite sums',sorted({tuple(sorted(t))for t in other}))

def collect():
    verify_sums()
    cnt=Counter();good=Counter()
    lines=[]
    for r,kind,M in families():
        m=304 if kind=='D' else 288
        for y in sample(M,kind):
            cnt[kind]+=1
            assert y.sum()==728
            peak=abs(wh(1-2*y)[1:]).max()
            if peak>1456-4*m:continue
            assert peak==1456-4*m
            good[kind]+=1
            lines.append(' '.join(map(str,[11,*anf(y)])))
    print('raw',cnt,'retained',good,flush=True)
    result=subprocess.run(['./equiv'],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
    assert result.stdout==Path(__file__).with_name('net728_models.txt').read_text()
    mins=Counter()
    for line in result.stdout.splitlines():
        d,*terms=map(int,line.split())
        assert d==11 and max(i.bit_count()for i in terms)==3
        X=np.arange(2048)
        y=sum(((X&m)==m).astype(int)for m in terms)%2
        assert int(y.sum())==728
        mins[(1456-int(max(abs(wh(1-2*y)[1:]))))//4]+=1
    print('by minimum',sorted(mins.items()))
    print('classes',len(result.stdout.splitlines()),flush=True)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run with assertions enabled')
    collect()
