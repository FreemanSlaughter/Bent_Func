"""Low sections at 712. Run bash verify_low712.sh with assertions enabled."""
import numpy as np
from check_high672 import choices, columns, pair, forms, net_rank
from check_boundary704 import couples
from check_high688 import net_choices, group, move
from check_high640 import wh,anf,rank,par,spaces
from check_triples640 import word,p,A
from itertools import product
from collections import Counter
from pathlib import Path
import subprocess

def triple():
    for r in range(4):
        B=A^par(p & (p>>3) & ((1<<r)-1))
        W=wh(1-2*B)
        for v in np.flatnonzero(abs(W)==12):
            yield word(2,(),B^par(p&v)^int(W[v]<0))

def edge():
    ab,cd,ef,ae,bf=[(0,1)],[(2,3)],[(4,5)],[(0,4)],[(1,5)]
    for p,q,S in [(ab,cd+ef,[128,96,16]),(ab,cd+ef,[128,64,48]),(ab+cd,ae+bf,[96,96,48])]:
        cnt=Counter()
        for a,b in couples(p,q,S):
            cnt['mixed']+=1
            y,z=columns(a,p),columns(b,q)
            X=(np.arange(512)%8==0).astype(int)
            V=[list(choices(X^f,s))for f,s in zip([y,z,y^z],S)]
            for (i,_),(j,_),(k,_) in product(*V):
                cnt['options']+=1
                yield np.concatenate([X,i,j,k])
        print('boundary',S,dict(cnt),flush=True)

def polar():
    a,b,c,d,e,f,g,h=[1<<i for i in range(8)]
    for r,(P,Q) in enumerate([(pair(a,b)^pair(c,d),pair(a,b)^pair(e,f)),(pair(a,c)^pair(b,d),pair(a,e)^pair(b,f))]):
        seen=set(); cnt=Counter()
        for S in spaces(6,2):
            for R in forms(S+(g,h)):
                if net_rank(P^R)!=4 or net_rank(P^Q^R)!=8: continue
                m=net_rank(Q^R)
                if m not in [4,6]: continue
                cnt['raw',m]+=1
                if R in seen:continue
                seen.add(R)
                delta=[R]
                for t in delta:
                    for v in group(6,P,Q):
                        assert rank(v)==8 and move(P,v)==P and move(Q,v)==Q
                        u=move(t,v)
                        if u not in seen:seen.add(u);delta.append(u)
                cnt['reps',m]+=1
                yield [0,P,Q,P^Q,R,P^R,Q^R,P^Q^R],m==4
        print('pencils',r,dict(cnt),flush=True)

def pencil():
    for M,neg in polar():
        opts=[None]+[net_choices(q,8)for q in M[1:]]
        a,b,c,d=(next(iter(v))for v in opts[1:5])
        for i in opts[5]:
            for j in opts[6]:
                k=a^b^c^d^i^j
                yield np.concatenate([np.zeros(256,dtype=int)]+[opts[l][v][0]^int(l==7 and neg)for l,v in enumerate([a,b,c,d,i,j,k],1)])

def initial():
    import check_nine648 as cut
    rows=[x for x in cut.survivors(712)[0] if x[1]<288 or x[0]=='factor9']
    assert rows==[('triples',224,[(2,0,12)]),
                  ('boundary',256,64,[(192,192,264),(192,208,248),(192,224,232),(208,208,232)]),
                  ('boundary',264,64,[(208,208,232)]),('boundary',272,64,[(208,208,232)]),
                  ('factor9',288,96),('factor9',296,96)]
    print('Initial cuts',rows)
    assert all(2*k==6 for s,z in cut.D9.items() if s%32 for k,l,v in z)
    alt=[]
    for t in rows[1][3]:
        assert sum(t)+64==712
        r=[{2*k for k,l,v in cut.D9[512-2*w]} for w in t]
        alt.extend((t,x)for x in product(*r)if 2*max(x)<=sum(x))
    assert alt==[((192,208,248),(2,4,6)),((192,224,232),(2,4,6)),((208,208,232),(4,4,6))]
    print('After rank test',alt)
    s=[0]+[j*(256>>i)for i in range(5)for j in [1,-1]]
    assert all(sum(t)!=296 for t in product([(256-k)//2 for k in s if (256-k)//2>=96],repeat=3))
    patterns=sorted({tuple(sorted(t))for t in product(s,repeat=4)
                      if sum(t)==176 and max(abs(wh(np.array(t))[1:]))<=80})
    assert patterns==[(-16,64,64,64),(16,32,64,64)]
    print('Eight-flat patterns',patterns)

def main():
    initial()
    allrows=[]
    for name,enum in [('t',triple),('b',edge),('n',pencil)]:
        lines=[];raw=0
        for t in enum():
            raw+=1
            assert len(t)==2048 and t.sum()==712
            peak=abs(wh(1-2*t)[1:]).max()
            if peak>1424-4*dict(t=224,b=256,n=288)[name]:continue
            m=anf(t)
            assert max(v.bit_count() for v in m)==3
            assert rank(list(map(int,np.flatnonzero(wh(1-2*t)))))==11
            lines.append(' '.join(map(str,[11]+m)))
        print(name,raw,len(lines),flush=True)
        result=subprocess.run(['./equiv'],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
        print('classes',len(result.stdout.splitlines()),flush=True)
        allrows.extend(result.stdout.splitlines())
    assert allrows==Path(__file__).with_name('low712_models.txt').read_text().splitlines()
    result=subprocess.run(['./equiv'],input='\n'.join(allrows)+'\n',text=True,capture_output=True,check=True)
    assert result.stdout.splitlines()==allrows
    m=[]
    for line in allrows:
        d,*a=map(int,line.split())
        x=np.arange(1<<d)
        t=sum(((x&u)==u).astype(int) for u in a)%2
        assert d==11 and t.sum()==712 and max(u.bit_count()for u in a)==3
        m.append((1424-int(abs(wh(1-2*t)[1:]).max()))//4)
    assert m==[224]*6+[256]*3+[272]*3+[288]*2
    print('Joint classes',len(allrows),'minimum weights',m)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run with assertions enabled')
    main()
