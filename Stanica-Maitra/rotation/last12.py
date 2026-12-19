"""Extension to the magnitude-40 projections.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from families import *

def cases40():
    return [r for r in DictReader(open('remaining.tsv'),delimiter='\t') if r['absolute_sum']=='40']

def spectrum40(k):
    terms=[u for i in E.bits(k) for u in E.orbit(([1]+E.labels)[i]) if u<128]
    f=[sum(x&y==y for y in terms) for x in range(128)]
    assert sum(v%2 for v in f)==64
    w=[sum(1-2*((f[x]+(x&z).bit_count())%2) for x in range(128)) for z in Z]
    assert w[-1]==-40
    assert all((v-8*z.bit_count())%16==0 for z,v in zip(Z,w))
    return w

def encode(w):
    return sum((((v-8*(z.bit_count()%2))//16)&1)<<j for j,(z,v) in enumerate(zip(Z,w)))

def equations40(fixed,origin):
    # Project the cubic weight equations to fixed inner quadratic parts.
    P={k:[0,w] for k,w in E.reduced(fixed).items()}
    # On wt(z) odd, m(z)=8 mod 16. The bit recording (m(z)-8)/16
    # is the bit recording (quotient weight + 2)/4, modulo two.
    for j,z in enumerate(Z):
        mask=sum(1<<t for t in range(128) if not t&(z&-z))
        p=origin[j]&mask
        T=[w[j]&mask for w in E.rows]
        def insert(k,u,r):
            assert u%(1<<r)==0
            if (u>>r)&1:
                assert (k>>25).bit_count()<=1
                if k>>55:assert k.bit_count()==1
                P.setdefault(k,[0,0])[0]|=1<<j
        insert(0,p.bit_count()+2*(z.bit_count()%2),2)
        for a,u in enumerate(T):
            insert(1<<a,u.bit_count()-2*(u&p).bit_count(),2)
            for b in range(a):
                v=u&T[b]
                insert((1<<a)|(1<<b),v.bit_count()-2*(p&v).bit_count(),1)
                if b>=25:assert all((v&T[c]).bit_count()%2==0 for c in range(b))
                else:
                    for c in range(b):
                        if (v&T[c]).bit_count()&1:insert((1<<a)|(1<<b)|(1<<c),1,0)
    H=E.Echelon()
    for j in range(55,60):H.insert(P.get(1<<j,[0,0])[0])
    keep=[j for j in range(19) if j not in H.d and j!=0]
    assert len(keep)<=16
    def proj(u):
        u=H(u)
        return sum((u>>i&1)<<j for j,i in enumerate(keep))
    return {k:[proj(u),w] for k,(u,w) in P.items()},proj

def generate40(row,path):
    q,c,d=[int(row[k]) for k in 'QCD']
    z=q|(c<<3)|(d<<8)
    fixed=sum(1<<i for i in E.chosen if z&E.sig[i])
    f=E.expansion(fixed)
    y=rows(f)
    P,proj=equations40(fixed,y)
    choices={}
    for k in map(int,row['normalized_diagonal_masks'].split(',')):
        for s in (1,-1):
            w=[s*v for v in spectrum40(k)]
            key=w[0],proj(encode(w))
            tr=choices.setdefault(key,[0]*19)
            for j,(t,v) in enumerate(zip(Z,w)):
                if t.bit_count()==3:
                    assert v in (-24,-8,8,24)
                    tr[j]|=1<<((v+24)//16)
    rng=Random(z)
    for _ in range(12):
        x=rng.getrandbits(60)
        t=reduce(xor,(E.cols[i] for i in E.bits(x)),f)
        m=[128-2*u.bit_count() for u in rows(t)]
        assert not any((v-8*z.bit_count())%16 for v,z in zip(m,Z))
        assert proj(encode(m))==reduce(xor,(a for k,(a,b) in P.items() if k&~x==0),0)
    with open(path,'w') as out:
        print(q,c,d,len(choices),file=out)
        for (a,b),t in sorted(choices.items()): print(a,b,*t,file=out)
        for r in [y]+E.rows:
            for v in r: print(v%2**64,v>>64,file=out)
        print(len(P),file=out)
        for k,(u,v) in P.items():print(k,u,v,file=out)
        S=symmetry(row)
        print(len(S),file=out)
        for t in S:print(*t,file=out)
    return P

if __name__=='__main__':main(40)
